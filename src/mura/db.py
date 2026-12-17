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
    accession      TEXT,                  -- UniProt
    locus_tag      TEXT,                  -- tells same-named paralogs apart
    taxid          INTEGER,
    clade          TEXT,                  -- the sheet's section, e.g. 'Non-Firmicute - cocci'
    phylum         TEXT,
    lineage        TEXT,
    is_firmicute   INTEGER,               -- 0/1, NULL if not recorded
    morphology     TEXT,                  -- cell shape
    source_status  TEXT,                  -- 'Original' / 'Additional candidate'
    isoform        TEXT NOT NULL CHECK (isoform IN ('MurA', 'MurZ', 'single', 'unknown')),
    isoform_label  TEXT,                  -- the label as written in the source
    isoform_uncertain INTEGER,            -- 1 where the source wrote e.g. 'MurA?'
    sequence       TEXT NOT NULL,         -- '' while the sequence is still to be found
    length         INTEGER NOT NULL,
    pdb_files      TEXT,
    pdb_tetramer   TEXT,
    pdb_monomer    TEXT,
    notes          TEXT,
    updated_at     TEXT DEFAULT (datetime('now'))
);

CREATE TABLE IF NOT EXISTS prediction_runs (
    run_id               INTEGER PRIMARY KEY AUTOINCREMENT,
    mura_id              TEXT REFERENCES species(mura_id),  -- NULL if not matched yet
    job_name             TEXT NOT NULL,
    -- Where the prediction was run. 'colabfold' and 'chai_server' only ever
    -- appear with metrics_source = 'sheet': we don't parse their output.
    source               TEXT NOT NULL CHECK (
                             source IN ('af_server', 'local_af3', 'colabfold', 'chai_server')),
    -- 'output_files': parsed from AF3's confidence JSON, so every metric is
    -- present. 'sheet': an ipTM typed into the spreadsheet by hand, so ipTM is
    -- all there is. Keep the two apart when comparing.
    metrics_source       TEXT NOT NULL DEFAULT 'output_files'
                             CHECK (metrics_source IN ('output_files', 'sheet')),
    copies               INTEGER NOT NULL,   -- number of chains: 1 monomer, 2 dimer, 4 tetramer ...
    stoichiometry        TEXT,               -- e.g. 'A4' (room for hetero-complexes later)
    -- seed and sample use 0 and -1 rather than NULL where they don't apply,
    -- because SQLite treats NULLs as all different and they would defeat the
    -- UNIQUE constraint below, letting re-imports pile up duplicate rows.
    seed                 INTEGER NOT NULL DEFAULT 0,
    sample               INTEGER NOT NULL DEFAULT -1,  -- model index within the seed (server: 0-4)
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
SELECT s.mura_id, s.species, s.clade, s.phylum, s.isoform, r.copies, r.source,
       r.metrics_source, r.iptm, r.ptm, r.ranking_score, r.mean_interchain_pae,
       r.job_name
FROM prediction_runs r
LEFT JOIN species s ON s.mura_id = r.mura_id
WHERE r.is_top_ranked = 1;

-- ipTM across seeds and samples, which is the point of running three seeds:
-- a borderline score that is reproducible means something different from one
-- that swings by 0.3 between seeds. Only counts predictions we parsed
-- ourselves, since sheet values have no seed behind them.
-- SQLite has no stdev(), so spread is max - min.
CREATE VIEW IF NOT EXISTS iptm_by_job AS
SELECT s.mura_id, s.species, s.clade, s.phylum, s.isoform, r.copies, r.source,
       count(*)                AS n_models,
       count(DISTINCT r.seed)  AS n_seeds,
       round(avg(r.iptm), 3)   AS mean_iptm,
       round(min(r.iptm), 3)   AS min_iptm,
       round(max(r.iptm), 3)   AS max_iptm,
       round(max(r.iptm) - min(r.iptm), 3) AS iptm_spread,
       round(max(r.ranking_score), 3)      AS best_ranking_score
FROM prediction_runs r
LEFT JOIN species s ON s.mura_id = r.mura_id
WHERE r.metrics_source = 'output_files'
GROUP BY r.mura_id, r.copies, r.source;

-- Same again, but one row per seed, for when a job looks unstable and you want
-- to see which seed disagreed.
CREATE VIEW IF NOT EXISTS iptm_by_seed AS
SELECT s.mura_id, s.species, s.isoform, r.copies, r.source, r.seed,
       count(*)              AS n_samples,
       round(avg(r.iptm), 3) AS mean_iptm,
       round(max(r.iptm), 3) AS best_iptm
FROM prediction_runs r
LEFT JOIN species s ON s.mura_id = r.mura_id
WHERE r.metrics_source = 'output_files'
GROUP BY r.mura_id, r.copies, r.source, r.seed;

-- What still needs running: every species/copy-number combination that has no
-- prediction from parsed output files yet. Edit the copies list to taste.
CREATE VIEW IF NOT EXISTS missing_predictions AS
SELECT s.mura_id, s.species, s.isoform, c.copies
FROM species s
CROSS JOIN (SELECT 1 AS copies UNION SELECT 2 UNION SELECT 4) c
WHERE s.sequence <> ''
  AND NOT EXISTS (
      SELECT 1 FROM prediction_runs r
      WHERE r.mura_id = s.mura_id AND r.copies = c.copies
        AND r.metrics_source = 'output_files'
  );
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
        "mura_id", "species", "strain", "accession", "locus_tag", "taxid", "clade",
        "phylum", "lineage", "is_firmicute", "morphology", "source_status",
        "isoform", "isoform_label", "isoform_uncertain", "sequence", "length",
        "pdb_files", "pdb_tetramer", "pdb_monomer", "notes",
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


def store_sheet_iptm(conn: sqlite3.Connection, values) -> int:
    """Store ipTM values that were typed into the spreadsheet.

    These rows carry ipTM and nothing else, and are marked
    ``metrics_source = 'sheet'`` so they are never mistaken for a prediction
    we parsed ourselves. Re-importing the sheet updates them in place.
    """
    with conn:
        for v in values:
            conn.execute(
                """
                INSERT INTO prediction_runs (
                    mura_id, job_name, source, metrics_source, copies,
                    stoichiometry, seed, sample, is_top_ranked, iptm
                ) VALUES (?,?,?,'sheet',?,?,0,-1,1,?)
                ON CONFLICT (source, job_name, seed, sample) DO UPDATE SET
                    iptm = excluded.iptm,
                    mura_id = excluded.mura_id,
                    ingested_at = datetime('now')
                """,
                (v.mura_id, f"{v.mura_id}_x{v.copies}", v.source, v.copies,
                 f"A{v.copies}", v.iptm),
            )
    return len(values)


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
