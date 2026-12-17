"""Stage 2 - job execution: run AF3 on the HPC.

NOT BUILT YET. This file only marks where the code will go.

TODO(Rick): we need to know before writing this:
  * Which job scheduler your university HPC uses (SLURM, PBS/Torque, SGE, LSF ...).
  * How AF3 is installed there (module, Singularity/Apptainer container, conda?).
  * Where the AF3 model weights and databases live.
  * GPU partition/queue name, time limits, and how many jobs you may queue.

The plan: ``mura submit data/jobs/`` will write one batch script per job (or
one array job for all of them), submit it, and record the job IDs so that
``mura status`` can tell you which predictions are finished.
"""

from __future__ import annotations

from pathlib import Path


def submit_jobs(job_files: list[Path], output_dir: Path) -> None:
    """Submit AF3 jobs to the cluster scheduler (not implemented yet)."""
    raise NotImplementedError(
        "Job submission isn't written yet: we still need your HPC scheduler details. "
        "See the TODO at the top of src/mura/execute.py."
    )
