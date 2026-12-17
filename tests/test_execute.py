"""Tests for building the Slurm array run directory.

Nothing here talks to Slurm: the tests check the files and the script text.
"""

import csv

import pytest

from mura import execute


def make_jobs(tmp_path, n):
    """n fake AF3 input files."""
    d = tmp_path / "jobs"
    d.mkdir()
    files = []
    for i in range(n):
        p = d / f"JOB{i:03d}_x2.json"
        p.write_text("{}")
        files.append(p)
    return files


def test_tasks_split_one_per_task_when_the_array_fits(tmp_path):
    tasks = execute.tasks_for(make_jobs(tmp_path, 5))
    assert [len(t) for t in tasks] == [1, 1, 1, 1, 1]


def test_tasks_are_grouped_to_stay_under_slurms_array_limit(tmp_path, monkeypatch):
    monkeypatch.setattr(execute, "MAX_ARRAY_TASKS", 10)
    tasks = execute.tasks_for(make_jobs(tmp_path, 25))
    assert len(tasks) <= 10
    assert [len(t) for t in tasks] == [3] * 8 + [1]   # 25 jobs, 3 per task


def test_per_task_can_be_set_by_hand(tmp_path):
    tasks = execute.tasks_for(make_jobs(tmp_path, 7), per_task=4)
    assert [len(t) for t in tasks] == [4, 3]


def test_no_jobs_is_an_error():
    with pytest.raises(ValueError, match="No AF3 input JSON files"):
        execute.tasks_for([])


def test_prepare_run_lays_out_inputs_outputs_and_manifest(tmp_path):
    jobs = make_jobs(tmp_path, 3)
    prepared = execute.prepare_run(jobs, tmp_path / "run", execute.SlurmConfig(),
                                   per_task=2)
    assert prepared.n_tasks == 2 and prepared.n_jobs == 3

    run = prepared.run_dir
    assert sorted(p.name for p in (run / "inputs" / "task-0001").iterdir()) == [
        "JOB000_x2.json", "JOB001_x2.json"
    ]
    assert (run / "inputs" / "task-0002" / "JOB002_x2.json").exists()
    # Output folders exist up front so AF3 has somewhere to write.
    assert (run / "outputs" / "task-0001").is_dir()
    assert (run / "outputs" / "task-0002").is_dir()
    assert (run / "logs").is_dir()

    with open(run / "manifest.csv") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 3
    assert rows[0] == {
        "task": "task-0001", "array_task_id": "1", "job_name": "JOB000_x2",
        "input_file": "inputs/task-0001/JOB000_x2.json",
    }
    # The last prediction is in the second task, which is what tells you where
    # to look when one task fails.
    assert rows[2]["task"] == "task-0002"


def test_script_follows_ricks_working_submission(tmp_path):
    jobs = make_jobs(tmp_path, 40)
    config = execute.SlurmConfig(job_name="mura_test", max_concurrent=5)
    prepared = execute.prepare_run(jobs, tmp_path / "run", config, per_task=2)
    script = prepared.script.read_text()

    assert "#SBATCH -p a100-gpu" in script
    assert "#SBATCH --qos gpu_access" in script
    assert "#SBATCH --gres=gpu:1" in script
    assert "#SBATCH --mem=40g" in script
    assert "#SBATCH -t 02-00:00:00" in script
    assert "module load gcc/12.2.0" in script
    assert "conda activate af3" in script
    assert "/proj/kuhl_lab/alphafold3/run/run_af3.py" in script
    assert "--run_mmseqs" in script
    # 40 jobs at 2 per task = 20 tasks, at most 5 running at once.
    assert "#SBATCH --array=1-20%5" in script
    # No email unless one is asked for, so the script carries no address.
    assert "--mail-user" not in script
    assert prepared.script.stat().st_mode & 0o111  # executable


def test_script_options_can_be_changed(tmp_path):
    config = execute.SlurmConfig(
        partition="l40-gpu", memory="80g", walltime="12:00:00",
        run_mmseqs=False, mail_user="someone@example.edu", max_concurrent=None,
    )
    prepared = execute.prepare_run(make_jobs(tmp_path, 2), tmp_path / "run", config)
    script = prepared.script.read_text()
    assert "#SBATCH -p l40-gpu" in script
    assert "#SBATCH --mem=80g" in script
    assert "--run_mmseqs" not in script
    assert "#SBATCH --mail-user=someone@example.edu" in script
    assert "#SBATCH --array=1-2\n" in script   # no concurrency cap


def test_submit_off_cluster_explains_what_to_do(tmp_path, monkeypatch):
    monkeypatch.setattr(execute.shutil, "which", lambda name: None)
    prepared = execute.prepare_run(make_jobs(tmp_path, 1), tmp_path / "run",
                                   execute.SlurmConfig())
    with pytest.raises(RuntimeError, match="sbatch was not found"):
        execute.submit(prepared)
