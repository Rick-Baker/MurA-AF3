"""Stage 3 - results ingestion: read AF3 output folders into the database.

Two flavours of output are handled:

1. **alphafoldserver.com** (``source = 'af_server'``). You download a zip per
   job and unzip it. Inside are files like::

       fold_saur_mura_x4_summary_confidences_0.json
       fold_saur_mura_x4_full_data_0.json
       fold_saur_mura_x4_model_0.cif
       fold_saur_mura_x4_job_request.json

   The trailing ``_0`` ... ``_4`` is the model (sample) number; model 0 is the
   top-ranked one.

2. **Local / HPC AF3** (``source = 'local_af3'``). The output directory
   contains sub-directories ``seed-<seed>_sample-<n>/`` each holding
   ``*_summary_confidences.json`` and ``*_model.cif``, plus a copy of the
   top-ranked model at the top level.

Both give the same summary confidence keys, which is what we store:
``ptm``, ``iptm``, ``ranking_score``, ``fraction_disordered``, ``has_clash``,
``chain_pair_iptm`` and ``chain_pair_pae_min`` (square matrices, one row and
column per chain). See the AF3 output documentation:
https://github.com/google-deepmind/alphafold3/blob/main/docs/output.md
"""

from __future__ import annotations

import json
import re
import sqlite3
from dataclasses import dataclass, field
from pathlib import Path

from . import db
from .jobs import chain_ids, parse_job_name

# e.g. "fold_saur_mura_x4_summary_confidences_0.json" -> job "saur_mura_x4", model 0
_SERVER_SUMMARY = re.compile(
    r"^fold_(?P<job>.+?)_summary_confidences_(?P<sample>\d+)\.json$"
)
# e.g. "seed-1234_sample-2"
_LOCAL_DIR = re.compile(r"^seed-(?P<seed>\d+)_sample-(?P<sample>\d+)$")


@dataclass
class PredictionResult:
    """One predicted model, ready to be written to the database."""

    job_name: str
    source: str  # 'af_server' or 'local_af3'
    copies: int
    sample: int | None = None
    seed: int | None = None
    is_top_ranked: bool = False
    iptm: float | None = None
    ptm: float | None = None
    ranking_score: float | None = None
    fraction_disordered: float | None = None
    has_clash: bool | None = None
    mean_interchain_pae: float | None = None
    min_interchain_pae: float | None = None
    output_dir: str = ""
    model_path: str = ""
    # (chain_a, chain_b, chain_pair_iptm, chain_pair_pae_min)
    chain_pairs: list[tuple[str, str, float | None, float | None]] = field(
        default_factory=list
    )

    @property
    def stoichiometry(self) -> str:
        """'A4' for a homo-tetramer."""
        return f"A{self.copies}"


def _interchain_stats(pae_min: list[list[float]] | None, n: int):
    """Mean and minimum of the PAE values between *different* chains."""
    if not pae_min:
        return None, None
    values = [
        pae_min[i][j]
        for i in range(min(n, len(pae_min)))
        for j in range(min(n, len(pae_min[i])))
        if i != j and pae_min[i][j] is not None
    ]
    if not values:
        return None, None
    return sum(values) / len(values), min(values)


def parse_summary_confidences(data: dict, job_name: str, source: str,
                              copies: int | None = None) -> PredictionResult:
    """Turn one summary_confidences JSON (already loaded) into a result record.

    ``copies`` is the number of chains. If not given, it is taken from the
    size of the chain_pair_iptm matrix, falling back to the job name.
    """
    pair_iptm = data.get("chain_pair_iptm")
    if copies is None:
        if pair_iptm:
            copies = len(pair_iptm)
        else:
            parsed = parse_job_name(job_name)
            copies = parsed[1] if parsed else 1

    pae_min = data.get("chain_pair_pae_min")
    mean_pae, min_pae = _interchain_stats(pae_min, copies)

    result = PredictionResult(
        job_name=job_name,
        source=source,
        copies=copies,
        iptm=data.get("iptm"),
        ptm=data.get("ptm"),
        ranking_score=data.get("ranking_score"),
        fraction_disordered=data.get("fraction_disordered"),
        has_clash=bool(data["has_clash"]) if data.get("has_clash") is not None else None,
        mean_interchain_pae=mean_pae,
        min_interchain_pae=min_pae,
    )

    # Store the full chain-pair matrices, using chain letters A, B, C, ...
    # The diagonal (A-A) holds that chain's own pTM, as AF3 reports it.
    letters = chain_ids(max(copies, 1))
    for i, a in enumerate(letters):
        for j, b in enumerate(letters):
            iptm_ij = pair_iptm[i][j] if pair_iptm and i < len(pair_iptm) else None
            pae_ij = pae_min[i][j] if pae_min and i < len(pae_min) else None
            if iptm_ij is None and pae_ij is None:
                continue
            result.chain_pairs.append((a, b, iptm_ij, pae_ij))
    return result


def _load(path: Path) -> dict:
    return json.loads(path.read_text())


def collect_server_results(folder: Path) -> list[PredictionResult]:
    """Read one unzipped alphafoldserver.com job folder."""
    results = []
    for summary in sorted(folder.glob("fold_*_summary_confidences_*.json")):
        m = _SERVER_SUMMARY.match(summary.name)
        if not m:
            continue
        sample = int(m.group("sample"))
        res = parse_summary_confidences(_load(summary), m.group("job"), "af_server")
        res.sample = sample
        res.is_top_ranked = sample == 0  # the server lists its best model first
        res.output_dir = str(folder)
        model = summary.with_name(
            summary.name.replace(f"_summary_confidences_{sample}.json", f"_model_{sample}.cif")
        )
        if model.exists():
            res.model_path = str(model)
        results.append(res)
    return results


def collect_local_results(folder: Path) -> list[PredictionResult]:
    """Read one local/HPC AF3 output folder (``seed-*_sample-*`` subfolders)."""
    results = []
    job = folder.name
    # Which sample AF3 ranked best: the top-level *_summary_confidences.json
    # is a copy of it, so match on ranking_score.
    top_score = None
    top_level = sorted(folder.glob("*_summary_confidences.json"))
    if top_level:
        top_score = _load(top_level[0]).get("ranking_score")

    for sub in sorted(p for p in folder.iterdir() if p.is_dir()):
        m = _LOCAL_DIR.match(sub.name)
        if not m:
            continue
        summaries = sorted(sub.glob("*_summary_confidences.json"))
        if not summaries:
            continue
        res = parse_summary_confidences(_load(summaries[0]), job, "local_af3")
        res.seed = int(m.group("seed"))
        res.sample = int(m.group("sample"))
        res.output_dir = str(sub)
        models = sorted(sub.glob("*_model.cif"))
        if models:
            res.model_path = str(models[0])
        res.is_top_ranked = (
            top_score is not None
            and res.ranking_score is not None
            and abs(res.ranking_score - top_score) < 1e-9
        )
        results.append(res)
    return results


def find_job_folders(root: Path, source: str) -> list[Path]:
    """Find every AF3 job folder at or below ``root``, however deep.

    The nesting varies: an unzipped server download is one folder of files,
    while a Slurm array run is ``outputs/task-0001/<job name>/seed-N_sample-M/``,
    so a job folder can be two or more levels down. Rather than guess the
    depth, look for the files AF3 writes and take their folder.
    """
    if not root.exists():
        raise FileNotFoundError(f"No such folder: {root}")
    folders: set[Path] = set()
    if source == "af_server":
        # The summary files sit directly in the job folder.
        for path in root.rglob("fold_*_summary_confidences_*.json"):
            folders.add(path.parent)
    else:
        # The job folder is the parent of the seed-N_sample-M directories.
        for path in root.rglob("seed-*_sample-*"):
            if path.is_dir() and _LOCAL_DIR.match(path.name):
                folders.add(path.parent)
    return sorted(folders)


def collect_results(root: Path, source: str) -> list[PredictionResult]:
    """Read every AF3 job folder at or below ``root``."""
    collect = collect_server_results if source == "af_server" else collect_local_results
    results = []
    for folder in find_job_folders(root, source):
        results.extend(collect(folder))
    return results


def link_to_species(conn: sqlite3.Connection, result: PredictionResult) -> str | None:
    """Work out which species a result belongs to, from its job name."""
    parsed = parse_job_name(result.job_name)
    candidate = parsed[0] if parsed else result.job_name
    return db.find_species_by_id(conn, candidate)


def store_results(conn: sqlite3.Connection, results: list[PredictionResult]) -> int:
    """Write results into the database. Re-running is safe: rows are replaced."""
    stored = 0
    with conn:
        for res in results:
            mura_id = link_to_species(conn, res)
            cur = conn.execute(
                """
                INSERT INTO prediction_runs (
                    mura_id, job_name, source, copies, stoichiometry, seed, sample,
                    is_top_ranked, iptm, ptm, ranking_score, fraction_disordered,
                    has_clash, mean_interchain_pae, min_interchain_pae,
                    output_dir, model_path
                ) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)
                ON CONFLICT (source, job_name, seed, sample) DO UPDATE SET
                    mura_id = excluded.mura_id,
                    copies = excluded.copies,
                    stoichiometry = excluded.stoichiometry,
                    is_top_ranked = excluded.is_top_ranked,
                    iptm = excluded.iptm,
                    ptm = excluded.ptm,
                    ranking_score = excluded.ranking_score,
                    fraction_disordered = excluded.fraction_disordered,
                    has_clash = excluded.has_clash,
                    mean_interchain_pae = excluded.mean_interchain_pae,
                    min_interchain_pae = excluded.min_interchain_pae,
                    output_dir = excluded.output_dir,
                    model_path = excluded.model_path,
                    ingested_at = datetime('now')
                RETURNING run_id
                """,
                (
                    mura_id, res.job_name, res.source, res.copies, res.stoichiometry,
                    # SQLite treats NULLs as different from each other, so a NULL
                    # seed would defeat the UNIQUE constraint and let re-runs pile
                    # up duplicate rows. The server doesn't report a seed: store 0.
                    0 if res.seed is None else res.seed,
                    res.sample, int(res.is_top_ranked), res.iptm, res.ptm,
                    res.ranking_score, res.fraction_disordered,
                    None if res.has_clash is None else int(res.has_clash),
                    res.mean_interchain_pae, res.min_interchain_pae,
                    res.output_dir, res.model_path,
                ),
            )
            run_id = cur.fetchone()[0]
            conn.execute("DELETE FROM chain_pair_metrics WHERE run_id = ?", (run_id,))
            conn.executemany(
                "INSERT INTO chain_pair_metrics (run_id, chain_a, chain_b, "
                "chain_pair_iptm, chain_pair_pae_min) VALUES (?,?,?,?,?)",
                [(run_id, a, b, i, p) for a, b, i, p in res.chain_pairs],
            )
            stored += 1
    return stored
