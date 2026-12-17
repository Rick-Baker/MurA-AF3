"""Tests for job generation and for parsing AF3 confidence output.

The JSON below is the shape AF3 writes in *_summary_confidences.json, cut down
to the keys we store.
"""

import json

import pytest

from mura import db, ingest, jobs
from mura.models import Species

SEQ = "MDKIVIKGGNKLTGEVKVEGAKNAVLPILTASLL"

# A homo-dimer: 2x2 chain-pair matrices. The diagonal of chain_pair_iptm holds
# each chain's own pTM; the off-diagonal is the interface confidence.
DIMER_SUMMARY = {
    "iptm": 0.83,
    "ptm": 0.88,
    "ranking_score": 0.91,
    "fraction_disordered": 0.05,
    "has_clash": 0,
    "chain_pair_iptm": [[0.87, 0.83], [0.83, 0.86]],
    "chain_pair_pae_min": [[0.6, 2.4], [3.0, 0.7]],
}


def test_job_name_round_trip():
    assert jobs.job_name("SAUR_MurA", 4) == "SAUR_MurA_x4"
    assert jobs.parse_job_name("SAUR_MurA_x4") == ("SAUR_MurA", 4)
    assert jobs.parse_job_name("some_hand_named_job") is None


def test_build_af3_input_matches_the_known_good_shape():
    """One protein entry per chain, as in the file Rick's AF3 install accepts."""
    rec = Species(mura_id="SAUR_MurA", species="Staphylococcus aureus",
                  sequence=SEQ, isoform="MurA")
    job = jobs.build_af3_input(rec, 4)
    assert job["name"] == "SAUR_MurA_x4"
    assert job["dialect"] == "alphafold3"
    assert job["version"] == 3
    assert job["bondedAtomPairs"] == []
    assert job["modelSeeds"] == [1, 2, 3]   # three seeds per prediction
    assert len(job["sequences"]) == 4
    assert [e["protein"]["id"] for e in job["sequences"]] == ["A", "B", "C", "D"]
    assert all(e["protein"]["sequence"] == SEQ for e in job["sequences"])


def test_monomer_input_has_a_single_chain():
    rec = Species(mura_id="SAUR_MurA", species="Staphylococcus aureus",
                  sequence=SEQ, isoform="MurA")
    job = jobs.build_af3_input(rec, 1)
    assert [e["protein"]["id"] for e in job["sequences"]] == ["A"]


def test_parse_summary_confidences_reads_metrics_and_interchain_pae():
    res = ingest.parse_summary_confidences(DIMER_SUMMARY, "SAUR_MurA_x2", "af_server")
    assert res.copies == 2                      # inferred from the 2x2 matrix
    assert res.iptm == 0.83 and res.ptm == 0.88
    assert res.has_clash is False
    # Only the off-diagonal values count as interchain: (2.4 + 3.0) / 2
    assert res.mean_interchain_pae == 2.7
    assert res.min_interchain_pae == 2.4
    # All four chain pairs, diagonal included, are kept.
    assert len(res.chain_pairs) == 4
    assert ("A", "B", 0.83, 2.4) in res.chain_pairs


def test_monomer_has_no_interchain_pae():
    res = ingest.parse_summary_confidences(
        {"iptm": None, "ptm": 0.9, "chain_pair_iptm": [[0.9]],
         "chain_pair_pae_min": [[0.5]]},
        "SAUR_MurA_x1", "af_server",
    )
    assert res.copies == 1
    assert res.mean_interchain_pae is None


def _write_server_job(folder, job, sample, summary):
    folder.mkdir(parents=True, exist_ok=True)
    (folder / f"fold_{job}_summary_confidences_{sample}.json").write_text(
        json.dumps(summary)
    )
    (folder / f"fold_{job}_model_{sample}.cif").write_text("# fake structure\n")


def test_collect_and_store_server_results(tmp_path):
    job_folder = tmp_path / "results" / "fold_saur_mura_x2"
    _write_server_job(job_folder, "saur_mura_x2", 0, DIMER_SUMMARY)
    _write_server_job(job_folder, "saur_mura_x2", 1, {**DIMER_SUMMARY, "iptm": 0.71})

    results = ingest.collect_results(tmp_path / "results", "af_server")
    assert len(results) == 2
    top = [r for r in results if r.is_top_ranked]
    assert len(top) == 1 and top[0].sample == 0
    assert top[0].model_path.endswith("fold_saur_mura_x2_model_0.cif")

    conn = db.connect(tmp_path / "mura.db")
    db.upsert_species(conn, [Species(mura_id="saur_mura", species="Staphylococcus aureus",
                                     sequence=SEQ, isoform="MurA")])
    assert ingest.store_results(conn, results) == 2
    # Ingesting the same folder again updates rather than duplicates.
    ingest.store_results(conn, results)
    assert conn.execute("SELECT count(*) FROM prediction_runs").fetchone()[0] == 2

    row = conn.execute("SELECT * FROM best_models").fetchone()
    assert row["species"] == "Staphylococcus aureus"
    assert row["copies"] == 2
    assert row["iptm"] == 0.83
    conn.close()


# --- three seeds per prediction (Rick's decision, 2026-12-17) ----------------


def test_three_seeds_go_in_one_input_file():
    """One file with three seeds = one MSA search, not three."""
    rec = Species(mura_id="SAUR_MurA", species="Staphylococcus aureus",
                  sequence=SEQ, isoform="MurA")
    assert jobs.DEFAULT_SEEDS == (1, 2, 3)
    job = jobs.build_af3_input(rec, 2)
    assert job["modelSeeds"] == [1, 2, 3]
    assert len(job["sequences"]) == 2   # still one entry per chain


def test_reuse_data_json_keeps_the_alignments_and_swaps_the_seeds(tmp_path):
    """Rerunning from a previous run's *_data.json skips the MSA search."""
    outputs = tmp_path / "outputs" / "task-0001" / "SAUR_MurA_x2"
    outputs.mkdir(parents=True)
    data_json = outputs / "SAUR_MurA_x2_data.json"
    data_json.write_text(json.dumps({
        "name": "SAUR_MurA_x2",
        "modelSeeds": [1, 2, 3],
        "sequences": [
            {"protein": {"id": "A", "sequence": SEQ,
                         "unpairedMsa": ">query\n" + SEQ + "\n>hit1\n" + SEQ + "\n",
                         "pairedMsa": "", "templates": []}},
        ],
        "dialect": "alphafold3", "version": 3,
    }))

    found = jobs.find_data_json("SAUR_MurA_x2", tmp_path / "outputs")
    assert found == data_json
    assert jobs.find_data_json("SOMETHING_ELSE_x2", tmp_path / "outputs") is None

    reused = jobs.reuse_data_json(found, seeds=(4, 5, 6))
    assert reused["modelSeeds"] == [4, 5, 6]            # new seeds
    assert "hit1" in reused["sequences"][0]["protein"]["unpairedMsa"]  # MSA kept


def test_write_jobs_prefers_an_existing_data_json(tmp_path):
    rec = Species(mura_id="SAUR_MurA", species="Staphylococcus aureus",
                  sequence=SEQ, isoform="MurA")
    outputs = tmp_path / "outputs"
    (outputs / "SAUR_MurA_x2").mkdir(parents=True)
    (outputs / "SAUR_MurA_x2" / "SAUR_MurA_x2_data.json").write_text(json.dumps({
        "name": "SAUR_MurA_x2", "modelSeeds": [1],
        "sequences": [{"protein": {"id": "A", "sequence": SEQ,
                                   "unpairedMsa": "cached", "templates": []}}],
        "dialect": "alphafold3", "version": 3,
    }))

    assert jobs.count_reused([rec], (1, 2), outputs) == 1   # only x2 has one
    written = jobs.write_jobs([rec], tmp_path / "jobs", copies=(1, 2),
                              seeds=(7,), reuse_msa_from=outputs)
    by_name = {p.stem: json.loads(p.read_text()) for p in written}
    assert by_name["SAUR_MurA_x2"]["sequences"][0]["protein"]["unpairedMsa"] == "cached"
    assert by_name["SAUR_MurA_x2"]["modelSeeds"] == [7]
    # The monomer had no cached alignment, so it is a fresh input.
    assert "unpairedMsa" not in by_name["SAUR_MurA_x1"]["sequences"][0]["protein"]


def _write_local_model(job_dir, job, seed, sample, iptm):
    d = job_dir / f"seed-{seed}_sample-{sample}"
    d.mkdir(parents=True, exist_ok=True)
    summary = {
        "iptm": iptm, "ptm": 0.85, "ranking_score": round(iptm + 0.02, 3),
        "has_clash": 0,
        "chain_pair_iptm": [[0.86, iptm], [iptm, 0.86]],
        "chain_pair_pae_min": [[0.6, 2.1], [2.3, 0.7]],
    }
    (d / f"{job}_seed-{seed}_sample-{sample}_summary_confidences.json").write_text(
        json.dumps(summary)
    )
    (d / f"{job}_seed-{seed}_sample-{sample}_model.cif").write_text("# fake\n")
    return summary


def test_ingest_finds_job_folders_nested_under_slurm_task_folders(tmp_path):
    """A Slurm run nests results as outputs/task-NNNN/<job>/seed-N_sample-M."""
    job_dir = tmp_path / "outputs" / "task-0001" / "SAUR_MurA_x2"
    best = None
    for seed in (1, 2, 3):
        for sample in (0, 1):
            summary = _write_local_model(job_dir, "SAUR_MurA_x2", seed, sample,
                                         round(0.5 + 0.1 * seed + 0.05 * sample, 3))
            if best is None or summary["ranking_score"] > best["ranking_score"]:
                best = summary
    # run_af3.py also copies the best model's summary to the job folder.
    (job_dir / "SAUR_MurA_x2_summary_confidences.json").write_text(json.dumps(best))

    results = ingest.collect_results(tmp_path / "outputs", "local_af3")
    assert len(results) == 6                       # 3 seeds x 2 samples
    assert {r.seed for r in results} == {1, 2, 3}
    assert sum(r.is_top_ranked for r in results) == 1

    conn = db.connect(tmp_path / "mura.db")
    db.upsert_species(conn, [Species(mura_id="SAUR_MurA", species="Staphylococcus aureus",
                                     sequence=SEQ, isoform="MurA")])
    ingest.store_results(conn, results)

    row = conn.execute("SELECT * FROM iptm_by_job").fetchone()
    assert row["n_models"] == 6 and row["n_seeds"] == 3
    # Three seeds spanning 0.6 to 0.85: the spread is the point of running them.
    assert row["min_iptm"] == 0.6 and row["max_iptm"] == 0.85
    assert row["iptm_spread"] == 0.25
    assert [r["seed"] for r in conn.execute("SELECT seed FROM iptm_by_seed ORDER BY seed")] == [1, 2, 3]
    conn.close()


def test_ingest_on_a_missing_folder_says_so(tmp_path):
    with pytest.raises(FileNotFoundError):
        ingest.collect_results(tmp_path / "not-here", "local_af3")
