PRAGMA foreign_keys = ON;

CREATE TABLE IF NOT EXISTS compounds (
  id INTEGER PRIMARY KEY,
  chembl_id TEXT NOT NULL UNIQUE,
  name TEXT,
  smiles TEXT,
  molecular_weight REAL,
  alogp REAL,
  max_phase TEXT,
  ro5_violations INTEGER,
  chembl_properties_checked INTEGER NOT NULL DEFAULT 0,
  iupac_name TEXT,
  inchikey TEXT,
  name_source TEXT
);

CREATE TABLE IF NOT EXISTS proteins (
  id INTEGER PRIMARY KEY,
  chembl_id TEXT NOT NULL UNIQUE,
  name TEXT NOT NULL,
  organism TEXT,
  target_type TEXT,
  uniprot_id TEXT,
  pdb_id TEXT,
  fasta TEXT
);

CREATE TABLE IF NOT EXISTS activities (
  id INTEGER PRIMARY KEY,
  compound_id INTEGER NOT NULL REFERENCES compounds(id),
  protein_id INTEGER NOT NULL REFERENCES proteins(id),
  assay_chembl_id TEXT,
  assay_description TEXT,
  assay_type TEXT,
  assay_organism TEXT,
  variant_mutation TEXT,
  standard_type TEXT,
  standard_relation TEXT,
  standard_value REAL,
  standard_units TEXT,
  pchembl_value REAL,
  document_year INTEGER,
  document_journal TEXT,
  chembl_activity_id INTEGER,
  UNIQUE (
    compound_id, protein_id, assay_chembl_id, standard_type,
    standard_relation, standard_value
  )
);

CREATE TABLE IF NOT EXISTS users (
  id INTEGER PRIMARY KEY,
  email TEXT NOT NULL COLLATE NOCASE UNIQUE,
  password_hash TEXT NOT NULL,
  created_at TEXT NOT NULL
);

CREATE TABLE IF NOT EXISTS sessions (
  id INTEGER PRIMARY KEY,
  user_id INTEGER NOT NULL REFERENCES users(id) ON DELETE CASCADE,
  token_hash TEXT NOT NULL UNIQUE,
  expires_at INTEGER NOT NULL,
  created_at TEXT NOT NULL
);

CREATE INDEX IF NOT EXISTS ix_compounds_name ON compounds(name);
CREATE INDEX IF NOT EXISTS ix_proteins_name ON proteins(name);
CREATE INDEX IF NOT EXISTS ix_proteins_pdb ON proteins(pdb_id);
CREATE INDEX IF NOT EXISTS ix_activities_compound ON activities(compound_id);
CREATE INDEX IF NOT EXISTS ix_activities_protein ON activities(protein_id);
CREATE INDEX IF NOT EXISTS ix_activities_pchembl ON activities(pchembl_value);
CREATE INDEX IF NOT EXISTS ix_activities_protein_pchembl ON activities(protein_id, pchembl_value);
CREATE INDEX IF NOT EXISTS ix_activities_type ON activities(standard_type);
CREATE INDEX IF NOT EXISTS ix_sessions_user_id ON sessions(user_id);
CREATE INDEX IF NOT EXISTS ix_sessions_expires_at ON sessions(expires_at);
