"""Stage 1 - job generation: turn species records into AF3 input JSON files.

For each protein and each oligomeric state we want to test (monomer, dimer,
trimer, tetramer ...), we write one AF3 input file. A homo-tetramer is simply
one protein entry with four chain IDs: ``"id": ["A", "B", "C", "D"]``.

Job names follow the pattern ``<mura_id>_x<copies>``, e.g. ``SAUR_MurA_x4``.
Results ingestion (mura.ingest) reads this pattern back to link each result
to its species, so please keep it.

Reusing an MSA
--------------
``run_af3.py`` writes ``<job name>_data.json`` beside its results, and that
file has the alignments it found embedded in it. Feeding that file back in as
the input (without ``--run_mmseqs``) therefore skips the MSA search entirely.
``write_jobs(..., reuse_msa_from=...)`` does this: it is how you add more seeds
to a protein, or rerun it with different settings, without paying for the
alignment again.
"""

from __future__ import annotations

import json
import string
from pathlib import Path

from .models import Species

DEFAULT_COPIES = (1, 2, 3, 4)
# Three seeds per prediction (Rick, 2026-12-17). All three go in one input
# file on purpose: run_af3.py builds the MSA once per file and then runs every
# seed in modelSeeds against it, so three seeds here cost one MSA search, while
# three separate files would repeat the search three times. With --run_mmseqs
# that search is the slow part.
DEFAULT_SEEDS = (1, 2, 3)


def job_name(mura_id: str, copies: int) -> str:
    """The standard job name, e.g. job_name('SAUR_MurA', 4) -> 'SAUR_MurA_x4'."""
    return f"{mura_id}_x{copies}"


def parse_job_name(name: str) -> tuple[str, int] | None:
    """Reverse of job_name(): 'SAUR_MurA_x4' -> ('SAUR_MurA', 4).

    Returns None if the name doesn't follow the pattern (e.g. a job you named
    by hand on alphafoldserver.com).
    """
    stem, sep, copies = name.rpartition("_x")
    if not sep or not stem or not copies.isdigit():
        return None
    return stem, int(copies)


def chain_ids(n: int) -> list[str]:
    """First n chain letters: 4 -> ['A', 'B', 'C', 'D']."""
    if not 1 <= n <= 26:
        raise ValueError("copies must be between 1 and 26")
    return list(string.ascii_uppercase[:n])


def build_af3_input(record: Species, copies: int, seeds=DEFAULT_SEEDS) -> dict:
    """Build the AF3 input (as a Python dict) for a homo-oligomer.

    The shape here copies Rick's known-good file exactly: one ``protein`` entry
    per chain with ``"id"`` as a single letter, ``"version": 3``, and an empty
    ``bondedAtomPairs``. AF3 also accepts one entry with a list of chain IDs
    (``"id": ["A", "B"]``), which is more compact, but we match the form his
    local install is known to accept rather than assume.
    """
    return {
        "name": job_name(record.mura_id, copies),
        "modelSeeds": list(seeds),
        "sequences": [
            {"protein": {"id": chain, "sequence": record.sequence}}
            for chain in chain_ids(copies)
        ],
        "bondedAtomPairs": [],
        "dialect": "alphafold3",
        "version": 3,
    }


def find_data_json(job: str, search_root: Path) -> Path | None:
    """Find ``<job>_data.json`` from an earlier run, if there is one.

    That file is what run_af3.py writes beside its results, with the MSAs it
    found embedded in it.
    """
    if not search_root.exists():
        return None
    matches = sorted(search_root.rglob(f"{job}_data.json"))
    return matches[0] if matches else None


def reuse_data_json(data_json: Path, seeds=DEFAULT_SEEDS) -> dict:
    """Load a previous run's ``*_data.json`` and set the seeds we want.

    Everything else -- sequences, alignments, templates -- is kept exactly as
    AF3 left it, so rerunning this input needs no MSA search.
    """
    job = json.loads(data_json.read_text())
    job["modelSeeds"] = list(seeds)
    return job


def write_jobs(records: list[Species], out_dir: Path, copies=DEFAULT_COPIES,
               seeds=DEFAULT_SEEDS, reuse_msa_from: Path | None = None) -> list[Path]:
    """Write one JSON file per (species, copy number). Returns the file paths.

    With ``reuse_msa_from`` pointing at an earlier run's outputs, any job that
    already has a ``*_data.json`` there is written from it, alignments and all,
    instead of as a fresh input. Run those with ``--no-mmseqs``.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    written = []
    for rec in records:
        if not rec.has_sequence:
            continue  # nothing to fold yet; cmd_make_jobs reports these
        for n in copies:
            name = job_name(rec.mura_id, n)
            data_json = find_data_json(name, reuse_msa_from) if reuse_msa_from else None
            if data_json is not None:
                job = reuse_data_json(data_json, seeds)
            else:
                job = build_af3_input(rec, n, seeds)
            path = out_dir / f"{name}.json"
            path.write_text(json.dumps(job, indent=2) + "\n")
            written.append(path)
    return written


def count_reused(records: list[Species], copies, reuse_msa_from: Path | None) -> int:
    """How many of these jobs would reuse an existing MSA (for the CLI message)."""
    if reuse_msa_from is None:
        return 0
    return sum(
        1
        for rec in records if rec.has_sequence
        for n in copies
        if find_data_json(job_name(rec.mura_id, n), reuse_msa_from) is not None
    )
