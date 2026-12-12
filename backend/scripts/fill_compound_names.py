"""Fill scientific names for compounds in backend/data/dti.db.

For every compound with a SMILES this script:
  1. computes the InChIKey locally with RDKit,
  2. fetches the IUPAC name (and a common title) from PubChem by InChIKey,
  3. fetches the ChEMBL preferred name for compounds that have no name yet.

Existing names are never overwritten. The run is resumable: it only touches rows
whose InChIKey or IUPAC name is still empty, and it commits after every batch.

    python scripts/fill_compound_names.py --limit 200      # try a small batch first
    python scripts/fill_compound_names.py                  # full run
    python scripts/fill_compound_names.py --offline        # InChIKeys only, no network
"""

from __future__ import annotations

import argparse
import json
import re
import sqlite3
import sys
import time
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from app.db import DB_PATH, ensure_compound_columns  # noqa: E402
from chembl_api import ChEMBLApiClient, ChEMBLRequestError  # noqa: E402

PUBCHEM_URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchikey/property/InChIKey,IUPACName,Title/JSON"
USER_AGENT = "DTI-Screening-Platform/1.0"
BATCH_SIZE = 100
_NUMERIC_TITLE = re.compile(r"^\s*(CID\s*)?\d+\s*$", re.IGNORECASE)


def smiles_to_inchikey(smiles: str | None) -> str | None:
    if not smiles:
        return None
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    return Chem.MolToInchiKey(mol) or None


def usable_title(title: str | None) -> str | None:
    if not title or _NUMERIC_TITLE.match(title):
        return None
    return title.strip()


def parse_pubchem(payload: dict) -> dict[str, dict]:
    """Map InChIKey -> {"iupac_name", "title"} keeping the first record per key."""
    results: dict[str, dict] = {}
    for record in payload.get("PropertyTable", {}).get("Properties", []):
        key = record.get("InChIKey")
        if key and key not in results:
            results[key] = {"iupac_name": record.get("IUPACName"), "title": usable_title(record.get("Title"))}
    return results


def fetch_pubchem(inchikeys: list[str], opener=urlopen, sleeper=time.sleep, retries: int = 5) -> dict[str, dict]:
    if not inchikeys:
        return {}
    body = urlencode({"inchikey": ",".join(inchikeys)}).encode()
    request = Request(PUBCHEM_URL, data=body, headers={"User-Agent": USER_AGENT, "Accept": "application/json"})
    for attempt in range(retries):
        try:
            with opener(request, timeout=60) as response:
                return parse_pubchem(json.loads(response.read().decode("utf-8")))
        except HTTPError as error:
            if error.code == 404:  # none of the keys are in PubChem
                return {}
            if error.code not in (429, 503, 504) or attempt + 1 == retries:
                raise
        except (URLError, TimeoutError, OSError):
            if attempt + 1 == retries:
                raise
        sleeper(min(1.0 * (2**attempt), 30))
    return {}


def fetch_chembl_names(client: ChEMBLApiClient, chembl_ids: list[str]) -> dict[str, str]:
    if not chembl_ids:
        return {}
    payload = client.get_json(
        "molecule.json",
        {
            "molecule_chembl_id__in": ",".join(chembl_ids),
            "only": "molecule_chembl_id,pref_name",
            "limit": len(chembl_ids),
        },
    )
    return {
        item["molecule_chembl_id"]: item["pref_name"].strip()
        for item in payload.get("molecules", [])
        if item.get("molecule_chembl_id") and item.get("pref_name")
    }


def apply_batch(conn: sqlite3.Connection, rows, pubchem: dict, chembl_names: dict, inchikeys: dict, dry_run: bool) -> dict:
    counts = {"name": 0, "iupac": 0, "inchikey": 0}
    for row in rows:
        key = inchikeys.get(row["chembl_id"])
        found = pubchem.get(key, {}) if key else {}
        iupac = row["iupac_name"] or found.get("iupac_name")
        name, source = row["name"], row["name_source"]
        if not name:
            if chembl_names.get(row["chembl_id"]):
                name, source = chembl_names[row["chembl_id"]], "chembl"
            elif found.get("title"):
                name, source = found["title"], "pubchem"
        counts["name"] += int(bool(name) and not row["name"])
        counts["iupac"] += int(bool(iupac) and not row["iupac_name"])
        counts["inchikey"] += int(bool(key) and not row["inchikey"])
        if not dry_run:
            conn.execute(
                "UPDATE compounds SET name = ?, name_source = ?, iupac_name = ?, inchikey = ? WHERE id = ?",
                (name, source, iupac, key or row["inchikey"], row["id"]),
            )
    if not dry_run:
        conn.commit()
    return counts


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--db", type=Path, default=DB_PATH)
    parser.add_argument("--limit", type=int, default=None, help="process at most N compounds")
    parser.add_argument("--dry-run", action="store_true", help="fetch and count, but do not write")
    parser.add_argument("--offline", action="store_true", help="only compute InChIKeys, no network calls")
    parser.add_argument("--delay", type=float, default=0.25, help="seconds between requests (PubChem allows 5/s)")
    args = parser.parse_args(argv)

    conn = sqlite3.connect(args.db)
    conn.row_factory = sqlite3.Row
    ensure_compound_columns(conn)
    pending = "inchikey IS NULL" if args.offline else "(inchikey IS NULL OR iupac_name IS NULL)"
    # Rows already looked up online keep a NULL iupac_name when PubChem has none; name_source
    # 'none' marks them so a resumed run skips them.
    where = f"smiles IS NOT NULL AND smiles != '' AND {pending} AND COALESCE(name_source, '') != 'none'"
    total = conn.execute(f"SELECT COUNT(*) FROM compounds WHERE {where}").fetchone()[0]
    if args.limit is not None:
        total = min(total, args.limit)
    client = ChEMBLApiClient(delay_seconds=args.delay)
    done, totals, last_id = 0, {"name": 0, "iupac": 0, "inchikey": 0}, 0

    while done < total:
        size = min(BATCH_SIZE, total - done)
        rows = conn.execute(
            f"SELECT id, chembl_id, name, smiles, iupac_name, inchikey, name_source FROM compounds "
            f"WHERE {where} AND id > ? ORDER BY id LIMIT ?",
            (last_id, size),
        ).fetchall()
        if not rows:
            break
        last_id = rows[-1]["id"]
        inchikeys = {row["chembl_id"]: row["inchikey"] or smiles_to_inchikey(row["smiles"]) for row in rows}
        pubchem, chembl_names = {}, {}
        if not args.offline:
            try:
                pubchem = fetch_pubchem([key for key in inchikeys.values() if key])
                time.sleep(args.delay)
                chembl_names = fetch_chembl_names(client, [row["chembl_id"] for row in rows if not row["name"]])
            except (HTTPError, URLError, OSError, ChEMBLRequestError) as error:
                print(f"\nNetwork error, stopping (re-run to resume): {error}", file=sys.stderr)
                break
        counts = apply_batch(conn, rows, pubchem, chembl_names, inchikeys, args.dry_run)
        if not args.offline and not args.dry_run:
            conn.executemany(
                "UPDATE compounds SET name_source = 'none' WHERE id = ? AND iupac_name IS NULL AND name_source IS NULL",
                [(row["id"],) for row in rows],
            )
            conn.commit()
        for key in totals:
            totals[key] += counts[key]
        done += len(rows)
        print(f"\r{done}/{total} compounds · names +{totals['name']} · IUPAC +{totals['iupac']} · InChIKeys +{totals['inchikey']}", end="", flush=True)
    print()
    conn.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
