"""The SQLite database that collects everything in one file (``data/mura.db``).

SQLite is a database stored in a single ordinary file. Python can read and
write it with no server or installation, and you can open it with
``sqlite3 data/mura.db`` on the command line or with "DB Browser for SQLite".

Tables
------
species             One row per protein (see mura.models for each column).
prediction_runs     One row per predicted model: e.g. a tetramer job on
                    alphafoldserver.com gives 5 models, so 5 rows.
chain_pair_metrics  For each prediction, AF3's ipTM and minimum PAE for every
                    pair of chains (A-B, A-C, ...). The diagonal (A-A) holds
                    each chain's own pTM, exactly as AF3 reports it.
"""

from __future__ import annotations

import sqlite3
from pathlib import Path

from .models import Species

SCHEMA = """
CREATE TABLE IF NOT EXISTS species (
    mura_id        TEXT PRIMARY KEY,      -- stable ID, never changes
    species        TEXT NOT NULL,
    strain         TEXT,
    accession      TEXT,
    taxid          INTEGER,
    clade          TEXT,
    phylum         TEXT,
    lineage        TEXT,
    isoform        TEXT NOT NULL CHECK (isoform IN ('MurA', 'MurZ', 'unknown')),
    isoform_label  TEXT,
    sequence       TEXT NOT NULL,
    length         INTEGER NOT NULL,
    notes          TEXT,
    updated_at     TEXT DEFAULT (datetime('now'))
);

CREATE TABLE IF NOT EXISTS prediction_runs (
    run_id               INTEGER PRIMARY KEY AUTOINCREMENT,
    mura_id              TEXT REFERENCES species(mura_id),  -- NULL if not matched yet
    job_name             TEXT NOT NULL,
    source               TEXT NOT NULL CHECK (source IN ('af_server', 'local_af3')),
    copies               INTEGER NOT NULL,   -- number of chains: 1 monomer, 2 dimer, 4 tetramer ...
    stoichiometry        TEXT,               -- e.g. 'A4' (room for hetero-complexes later)
    seed                 INTEGER,
    sample               INTEGER,            -- model index within the seed (server: 0-4)
    is_top_ranked        INTEGER DEFAULT 0,  -- 1 for the model AF3 ranked best in the job
    iptm                 REAL,
    ptm                  REAL,
    ranking_score        REAL,
    fraction_disordered  REAL,
    has_clash            INTEGER,            -- 0/1
    mean_plddt           REAL,               -- mean over all atoms
    mean_interchain_pae  REAL,               -- mean PAE (Angstrom) over residue pairs in different chains
    min_interchain_pae   REAL,               -- smallest chain_pair_pae_min between different chains
    output_dir           TEXT,               -- where the files are
    model_path           TEXT,               -- the .cif structure file
    ingested_at          TEXT DEFAULT (datetime('now')),
    UNIQUE (source, job_name, seed, sample)
);

CREATE TABLE IF NOT EXISTS chain_pair_metrics (
    run_id           INTEGER NOT NULL REFERENCES prediction_runs(run_id) ON DELETE CASCADE,
    chain_a          TEXT NOT NULL,
    chain_b          TEXT NOT NULL,
    chain_pair_iptm  REAL,
    chain_pair_pae_min REAL,
    PRIMARY KEY (run_id, chain_a, chain_b)
);

-- A handy summary: the best model of every job, with species info attached.
CREATE VIEW IF NOT EXISTS best_models AS
SELECT s.mura_id, s.species, s.clade, s.isoform, r.copies, r.source,
       r.iptm, r.ptm, r.ranking_score, r.mean_interchain_pae, r.job_name
FROM prediction_runs r
LEFT JOIN species s ON s.mura_id = r.mura_id
WHERE r.is_top_ranked = 1;
"""


def connect(db_path: Path) -> sqlite3.Connection:
    """Open (or create) the database file and make sure the tables exist."""
    db_path.parent.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(db_path)
    conn.row_factory = sqlite3.Row  # rows behave like dicts: row["iptm"]
    conn.execute("PRAGMA foreign_keys = ON")
    conn.executescript(SCHEMA)
    return conn


def upsert_species(conn: sqlite3.Connection, records: list[Species]) -> int:
    """Insert species, or update them if the mura_id already exists."""
    cols = [
        "mura_id", "species", "strain", "accession", "taxid", "clade", "phylum",
        "lineage", "isoform", "isoform_label", "sequence", "length", "notes",
    ]
    placeholders = ", ".join("?" for _ in cols)
    updates = ", ".join(f"{c} = excluded.{c}" for c in cols if c != "mura_id")
    sql = (
        f"INSERT INTO species ({', '.join(cols)}) VALUES ({placeholders}) "
        f"ON CONFLICT(mura_id) DO UPDATE SET {updates}, updated_at = datetime('now')"
    )
    with conn:  # commits at the end, or rolls back everything on error
        for rec in records:
            d = rec.to_dict()
            conn.execute(sql, [d[c] for c in cols])
    return len(records)


def find_species_by_sequence(conn: sqlite3.Connection, sequence: str) -> str | None:
    """Return the mura_id whose sequence matches exactly, or None."""
    row = conn.execute(
        "SELECT mura_id FROM species WHERE sequence = ?", (sequence.upper(),)
    ).fetchone()
    return row["mura_id"] if row else None


def find_species_by_id(conn: sqlite3.Connection, mura_id: str) -> str | None:
    """Case-insensitive ID lookup (alphafoldserver.com lower-cases job names)."""
    row = conn.execute(
        "SELECT mura_id FROM species WHERE lower(mura_id) = lower(?)", (mura_id,)
    ).fetchone()
    return row["mura_id"] if row else None
