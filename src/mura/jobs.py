"""Stage 1 - job generation: turn species records into AF3 input JSON files.

For each protein and each oligomeric state we want to test (monomer, dimer,
trimer, tetramer ...), we write one AF3 input file. A homo-tetramer is simply
one protein entry with four chain IDs: ``"id": ["A", "B", "C", "D"]``.

Job names follow the pattern ``<mura_id>_x<copies>``, e.g. ``SAUR_MurA_x4``.
Results ingestion (mura.ingest) reads this pattern back to link each result
to its species, so please keep it.

TODO(Rick / HPC): decide MSA handling on the cluster. With the default
settings below AF3 runs its own MSA search (needs the ~600 GB databases).
If your HPC already has them installed, nothing else is needed. Otherwise we
can precompute MSAs once per sequence and reuse them for every copy number.
"""

from __future__ import annotations

import json
import string
from pathlib import Path

from .models import Species

DEFAULT_COPIES = (1, 2, 3, 4)
DEFAULT_SEEDS = (1,)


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


def write_jobs(records: list[Species], out_dir: Path, copies=DEFAULT_COPIES,
               seeds=DEFAULT_SEEDS) -> list[Path]:
    """Write one JSON file per (species, copy number). Returns the file paths."""
    out_dir.mkdir(parents=True, exist_ok=True)
    written = []
    for rec in records:
        if not rec.has_sequence:
            continue  # nothing to fold yet; cmd_make_jobs reports these
        for n in copies:
            job = build_af3_input(rec, n, seeds)
            path = out_dir / f"{job['name']}.json"
            path.write_text(json.dumps(job, indent=2) + "\n")
            written.append(path)
    return written
