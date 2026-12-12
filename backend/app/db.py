import sqlite3
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DB_PATH = ROOT / "data" / "dti.db"
SCHEMA_PATH = ROOT / "schema.sql"


def connect() -> sqlite3.Connection:
    DB_PATH.parent.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(DB_PATH)
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA foreign_keys=ON")
    return conn


def init_db() -> None:
    conn = connect()
    conn.executescript(SCHEMA_PATH.read_text(encoding="utf-8"))
    ensure_compound_columns(conn)
    conn.close()


def ensure_compound_columns(conn: sqlite3.Connection) -> None:
    """Add compound name/identifier columns to databases created before they existed."""
    columns = {row[1] for row in conn.execute("PRAGMA table_info(compounds)")}
    for column in ("iupac_name", "inchikey", "name_source"):
        if column not in columns:
            conn.execute(f"ALTER TABLE compounds ADD COLUMN {column} TEXT")
    conn.commit()
