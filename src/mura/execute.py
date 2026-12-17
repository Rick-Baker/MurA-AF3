"""Stage 2 - job execution: run AF3 on UNC Longleaf with Slurm.

This builds a self-contained run directory and a Slurm *array* script, modelled
on the submission script that already works for you::

    #SBATCH -p a100-gpu
    #SBATCH --qos gpu_access
    #SBATCH --gres=gpu:1
    conda activate af3
    python /proj/kuhl_lab/alphafold3/run/run_af3.py \\
        --input_dir ./input --output_dir ./output --run_mmseqs

The difference is that an array submits all ~1,100 predictions as one job with
many tasks, instead of you editing and submitting a script per prediction.

How the run directory is laid out
---------------------------------
``mura submit`` (or ``mura submit --dry-run``, which writes everything but does
not call sbatch) creates::

    data/runs/<run name>/
      inputs/task-0001/SAUR_MurA_x1.json    # a few jobs per task
      inputs/task-0001/SAUR_MurA_x2.json
      inputs/task-0002/...
      outputs/task-0001/                    # AF3 writes its results here
      submit.sh                             # the Slurm array script
      manifest.csv                          # which job went in which task

``run_af3.py`` takes a *directory* of input JSONs, so each task folds every
JSON in its own folder, one after another, in a single GPU allocation. That is
deliberate: queuing 1,100 separate one-protein jobs wastes most of its time
waiting for allocations, and Slurm limits how many array tasks a job may have
(``MaxArraySize``, commonly 1,001). ``--per-task`` sets how many predictions
share a task; the default keeps the array within that limit.

After the run finishes::

    uv run mura ingest data/runs/<run name>/outputs --source local_af3

TODO(Rick): two things to check on the first small run.
  * Walltime. The default below is your script's 2 days per task, which with
    several predictions per task may be tight for the large ones. The manifest
    records what went where, so a task that runs out of time can be resubmitted
    on its own.
  * ``--run_mmseqs`` builds MSAs with MMseqs2. See the note in
    ``notes/2026-12-17-project-start.md``: the server's ipTM values and your
    Longleaf ones disagree in a way that may come from the MSA pipeline, so it
    is worth deciding deliberately whether the screen uses it.
"""

from __future__ import annotations

import csv
import math
import shutil
import subprocess
from dataclasses import dataclass, field
from pathlib import Path

# Defaults taken from Rick's working script. Everything here can be overridden
# on the command line; see `uv run mura submit --help`.
AF3_RUN_SCRIPT = "/proj/kuhl_lab/alphafold3/run/run_af3.py"
CONDA_ENV = "af3"
MODULES = ("gcc/12.2.0",)
PARTITION = "a100-gpu"
QOS = "gpu_access"
MEMORY = "40g"
WALLTIME = "02-00:00:00"
# Slurm's MaxArraySize is commonly 1001; staying under it decides the default
# number of predictions per task.
MAX_ARRAY_TASKS = 1000


@dataclass
class SlurmConfig:
    """Everything that goes into the #SBATCH header and the module lines."""

    job_name: str = "mura_af3"
    partition: str = PARTITION
    qos: str = QOS
    memory: str = MEMORY
    walltime: str = WALLTIME
    gres: str = "gpu:1"
    conda_env: str = CONDA_ENV
    modules: tuple[str, ...] = MODULES
    af3_run_script: str = AF3_RUN_SCRIPT
    run_mmseqs: bool = True
    # Leave blank for no email. Slurm emails whoever submits anyway, so this
    # is only needed if you want notifications somewhere else.
    mail_user: str = ""
    mail_type: str = "END,FAIL"
    # How many array tasks may run at once (Slurm's '%' suffix). None = no limit.
    max_concurrent: int | None = 20


@dataclass
class PreparedRun:
    """What was written to disk, ready to submit."""

    run_dir: Path
    script: Path
    tasks: list[list[Path]] = field(default_factory=list)  # job files per task

    @property
    def n_tasks(self) -> int:
        return len(self.tasks)

    @property
    def n_jobs(self) -> int:
        return sum(len(t) for t in self.tasks)


def tasks_for(job_files: list[Path], per_task: int | None = None) -> list[list[Path]]:
    """Split the job files into array tasks.

    With no ``per_task``, use the smallest number that keeps the array within
    Slurm's limit, so a 1,134-prediction run becomes 1,134 tasks of 1 if that
    fits and tasks of 2 if it does not.
    """
    if not job_files:
        raise ValueError("No AF3 input JSON files found. Run 'mura make-jobs' first.")
    if per_task is None:
        per_task = max(1, math.ceil(len(job_files) / MAX_ARRAY_TASKS))
    if per_task < 1:
        raise ValueError("--per-task must be 1 or more")
    return [job_files[i:i + per_task] for i in range(0, len(job_files), per_task)]


def task_name(index: int) -> str:
    """Array task 1 -> 'task-0001'. Zero-padded so folders sort properly."""
    return f"task-{index:04d}"


def build_script(config: SlurmConfig, n_tasks: int) -> str:
    """Write out the Slurm array script as text."""
    array = f"1-{n_tasks}"
    if config.max_concurrent and n_tasks > config.max_concurrent:
        array += f"%{config.max_concurrent}"

    lines = [
        "#!/bin/bash",
        "# Slurm array job for AlphaFold 3, written by `mura submit`.",
        "# One array task folds every JSON in its own inputs/task-NNNN folder.",
        "",
        f"#SBATCH -J {config.job_name}",
        f"#SBATCH -p {config.partition}",
        "#SBATCH -N 1",
        "#SBATCH -n 1",
        f"#SBATCH --mem={config.memory}",
        f"#SBATCH -t {config.walltime}",
        f"#SBATCH --qos {config.qos}",
        f"#SBATCH --gres={config.gres}",
        f"#SBATCH --array={array}",
        # %A is the array job ID, %a the task number, %x the job name.
        "#SBATCH --output=logs/slurm-%A_%a-%x.out",
        "#SBATCH --error=logs/slurm-%A_%a-%x.out",
    ]
    if config.mail_user:
        lines += [
            f"#SBATCH --mail-type={config.mail_type}",
            f"#SBATCH --mail-user={config.mail_user}",
        ]
    lines += [
        "",
        "# Stop the task if any command fails, rather than carrying on quietly.",
        "set -euo pipefail",
        "",
        "source ~/.bashrc",
    ]
    for module in config.modules:
        lines.append(f"module load {module}")
    lines += [
        f"conda activate {config.conda_env}",
        "",
        '# Which slice of the run this task is: task-0001, task-0002, ...',
        'TASK=$(printf "task-%04d" "${SLURM_ARRAY_TASK_ID}")',
        'RUN_DIR="${SLURM_SUBMIT_DIR}"',
        'echo "Task ${TASK}: $(ls -1 "${RUN_DIR}/inputs/${TASK}" | wc -l) prediction(s)"',
        "",
        f'python {config.af3_run_script} \\',
        '    --input_dir "${RUN_DIR}/inputs/${TASK}" \\',
        '    --output_dir "${RUN_DIR}/outputs/${TASK}"'
        + (" \\" if config.run_mmseqs else ""),
    ]
    if config.run_mmseqs:
        lines.append("    --run_mmseqs")
    lines += [
        "",
        'echo "Task ${TASK} finished with status $?"',
        "",
    ]
    return "\n".join(lines)


def prepare_run(job_files: list[Path], run_dir: Path, config: SlurmConfig,
                per_task: int | None = None) -> PreparedRun:
    """Build the run directory: input folders, output folders, script, manifest."""
    tasks = tasks_for(sorted(job_files), per_task)

    run_dir.mkdir(parents=True, exist_ok=True)
    (run_dir / "logs").mkdir(exist_ok=True)
    for i, task_jobs in enumerate(tasks, start=1):
        name = task_name(i)
        in_dir = run_dir / "inputs" / name
        in_dir.mkdir(parents=True, exist_ok=True)
        (run_dir / "outputs" / name).mkdir(parents=True, exist_ok=True)
        for job in task_jobs:
            shutil.copy2(job, in_dir / job.name)

    script = run_dir / "submit.sh"
    script.write_text(build_script(config, len(tasks)))
    script.chmod(0o755)

    # The manifest is what lets you find the task a prediction ran in, which
    # matters when one task fails and needs resubmitting on its own.
    with open(run_dir / "manifest.csv", "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["task", "array_task_id", "job_name", "input_file"])
        for i, task_jobs in enumerate(tasks, start=1):
            for job in task_jobs:
                writer.writerow([task_name(i), i, job.stem, f"inputs/{task_name(i)}/{job.name}"])

    return PreparedRun(run_dir=run_dir, script=script, tasks=tasks)


def submit(prepared: PreparedRun) -> str:
    """Call sbatch. Only works on the cluster; raises elsewhere."""
    if shutil.which("sbatch") is None:
        raise RuntimeError(
            "sbatch was not found, so this is not the cluster. The run directory "
            f"is ready at {prepared.run_dir}; copy it to Longleaf and submit with:\n"
            f"    cd {prepared.run_dir.name} && sbatch submit.sh"
        )
    result = subprocess.run(
        ["sbatch", "submit.sh"],
        cwd=prepared.run_dir, capture_output=True, text=True, check=False,
    )
    if result.returncode != 0:
        raise RuntimeError(f"sbatch refused the job:\n{result.stderr.strip()}")
    return result.stdout.strip()  # e.g. 'Submitted batch job 12345678'
