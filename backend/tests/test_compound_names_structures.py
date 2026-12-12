import io
import json
import sqlite3
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

from fastapi import HTTPException

from app import main
from app.db import ensure_compound_columns
from app.services.chemistry import RDKIT_AVAILABLE

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import fill_compound_names as fill  # noqa: E402


def make_db():
    connection = sqlite3.connect(":memory:")
    connection.row_factory = sqlite3.Row
    connection.executescript(
        """
        CREATE TABLE compounds (
          id INTEGER PRIMARY KEY, chembl_id TEXT, name TEXT, smiles TEXT,
          molecular_weight REAL, alogp REAL, max_phase TEXT, ro5_violations INTEGER
        );
        CREATE TABLE activities (id INTEGER PRIMARY KEY, compound_id INTEGER);
        INSERT INTO compounds VALUES
          (1, 'CHEMBL545', 'ETHANOL', 'CCO', NULL, NULL, NULL, NULL),
          (2, 'CHEMBL25', NULL, 'CC(=O)Oc1ccccc1C(=O)O', NULL, NULL, NULL, NULL),
          (3, 'CHEMBL_BAD', NULL, 'not-a-smiles', NULL, NULL, NULL, NULL),
          (4, 'CHEMBL_NOSMILES', NULL, NULL, NULL, NULL, NULL, NULL);
        """
    )
    ensure_compound_columns(connection)
    return connection


class EnsureColumnsTests(unittest.TestCase):
    def test_adds_columns_once(self):
        connection = make_db()
        ensure_compound_columns(connection)
        columns = {row[1] for row in connection.execute("PRAGMA table_info(compounds)")}
        self.assertTrue({"iupac_name", "inchikey", "name_source"} <= columns)


@unittest.skipUnless(RDKIT_AVAILABLE, "RDKit is required")
class StructureEndpointTests(unittest.TestCase):
    def setUp(self):
        self.connection = make_db()
        self.patch = patch("app.main.db", return_value=self.connection)
        self.patch.start()
        self.addCleanup(self.patch.stop)

    def test_valid_compound_returns_svg(self):
        response = main.compound_structure("chembl25", w=200, h=150)
        self.assertEqual(response.media_type, "image/svg+xml")
        self.assertIn(b"<svg", response.body)

    def test_unknown_invalid_or_missing_smiles_is_404(self):
        for chembl_id in ("CHEMBL_UNKNOWN", "CHEMBL_BAD", "CHEMBL_NOSMILES"):
            with self.subTest(chembl_id=chembl_id), self.assertRaises(HTTPException) as raised:
                main.compound_structure(chembl_id, w=160, h=120)
            self.assertEqual(raised.exception.status_code, 404)

    def test_search_matches_iupac_name(self):
        self.connection.execute("UPDATE compounds SET iupac_name = '2-acetyloxybenzoic acid' WHERE id = 2")
        page = main.compounds(q="acetyloxybenzoic", limit=25, offset=0)
        self.assertEqual([item["chembl_id"] for item in page["items"]], ["CHEMBL25"])
        self.assertEqual(page["items"][0]["iupac_name"], "2-acetyloxybenzoic acid")


class FakeResponse(io.BytesIO):
    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()


@unittest.skipUnless(RDKIT_AVAILABLE, "RDKit is required")
class FillCompoundNamesTests(unittest.TestCase):
    def test_parse_pubchem_keeps_first_record_and_drops_numeric_titles(self):
        parsed = fill.parse_pubchem({"PropertyTable": {"Properties": [
            {"CID": 1, "InChIKey": "K1", "IUPACName": "first", "Title": "Aspirin"},
            {"CID": 2, "InChIKey": "K1", "IUPACName": "second", "Title": "Other"},
            {"CID": 3, "InChIKey": "K2", "IUPACName": "x", "Title": "12345"},
        ]}})
        self.assertEqual(parsed["K1"], {"iupac_name": "first", "title": "Aspirin"})
        self.assertIsNone(parsed["K2"]["title"])

    def test_apply_batch_never_overwrites_existing_names(self):
        connection = make_db()
        rows = connection.execute("SELECT * FROM compounds WHERE id IN (1, 2) ORDER BY id").fetchall()
        keys = {row["chembl_id"]: fill.smiles_to_inchikey(row["smiles"]) for row in rows}
        pubchem = {
            keys["CHEMBL545"]: {"iupac_name": "ethanol", "title": "Ethyl alcohol"},
            keys["CHEMBL25"]: {"iupac_name": "2-acetyloxybenzoic acid", "title": "Aspirin"},
        }
        counts = fill.apply_batch(connection, rows, pubchem, {"CHEMBL25": "ASPIRIN"}, keys, dry_run=False)
        result = {row["chembl_id"]: dict(row) for row in connection.execute("SELECT * FROM compounds")}
        self.assertEqual(result["CHEMBL545"]["name"], "ETHANOL")
        self.assertIsNone(result["CHEMBL545"]["name_source"])
        self.assertEqual(result["CHEMBL25"]["name"], "ASPIRIN")
        self.assertEqual(result["CHEMBL25"]["name_source"], "chembl")
        self.assertEqual(result["CHEMBL25"]["iupac_name"], "2-acetyloxybenzoic acid")
        self.assertEqual(result["CHEMBL25"]["inchikey"], "BSYNRYMUTXBXSQ-UHFFFAOYSA-N")
        self.assertEqual(counts, {"name": 1, "iupac": 2, "inchikey": 2})

    def test_pubchem_title_used_when_chembl_has_no_name(self):
        connection = make_db()
        rows = connection.execute("SELECT * FROM compounds WHERE id = 2").fetchall()
        keys = {"CHEMBL25": fill.smiles_to_inchikey(rows[0]["smiles"])}
        fill.apply_batch(connection, rows, {keys["CHEMBL25"]: {"iupac_name": "x", "title": "Aspirin"}}, {}, keys, dry_run=False)
        row = connection.execute("SELECT name, name_source FROM compounds WHERE id = 2").fetchone()
        self.assertEqual(tuple(row), ("Aspirin", "pubchem"))

    def test_fetch_pubchem_posts_keys_without_network(self):
        sent = {}

        def opener(request, timeout):
            sent["body"] = request.data.decode()
            return FakeResponse(json.dumps({"PropertyTable": {"Properties": [
                {"InChIKey": "K1", "IUPACName": "name-1", "Title": "One"},
            ]}}).encode())

        self.assertEqual(fill.fetch_pubchem(["K1", "K2"], opener=opener), {"K1": {"iupac_name": "name-1", "title": "One"}})
        self.assertEqual(sent["body"], "inchikey=K1%2CK2")

    def test_invalid_smiles_has_no_inchikey(self):
        self.assertIsNone(fill.smiles_to_inchikey("not-a-smiles"))
        self.assertIsNone(fill.smiles_to_inchikey(None))


if __name__ == "__main__":
    unittest.main()
