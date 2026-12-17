"""Tests for job generation and for parsing AF3 confidence output.

The JSON below is the shape AF3 writes in *_summary_confidences.json, cut down
to the keys we store.
"""

import json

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
    assert job["modelSeeds"] == [1]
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
