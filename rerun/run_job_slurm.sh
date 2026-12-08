#!/bin/bash
# SLURM template (for example the Ohio Supercomputer Center). Adjust account, partition and module lines for your site; not tested on a cluster.
# Usage: sbatch rerun/run_job_slurm.sh NAME
#SBATCH --job-name=cu_dft
#SBATCH --time=12:00:00
#SBATCH --ntasks=16
#SBATCH --account=YOUR_PROJECT
NAME="$1"
HERE="$(cd "$(dirname "$0")/.." && pwd)"
WORK="$HERE/rerun/work_$NAME"; mkdir -p "$WORK"
cp "$HERE/data/job_definitions/jobs.py" "$HERE/data/job_definitions/build_and_run.py" "$HERE/data/bulk_a.json" "$WORK/"
cd "$WORK"
# module load python gpaw     # site specific
srun gpaw python jobs.py "$NAME" > "$NAME.out" 2>&1
