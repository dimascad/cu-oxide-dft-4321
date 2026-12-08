#!/bin/sh
# Rerun one calculation from scratch on a laptop or workstation (one core, same settings as the Mac runs).
# Usage: sh rerun/run_job.sh NAME     e.g. sh rerun/run_job.sh hemslab_bulkFe   (about 6 hours)
# Needs: python with ase and gpaw (pip install ase gpaw). Names and Mac wall times: see the table in the notebook, section 8.
set -e
NAME="$1"; [ -z "$NAME" ] && { echo "usage: sh rerun/run_job.sh NAME"; exit 1; }
HERE="$(cd "$(dirname "$0")/.." && pwd)"
WORK="$HERE/rerun/work_$NAME"; mkdir -p "$WORK"
cp "$HERE/data/job_definitions/jobs.py" "$HERE/data/job_definitions/build_and_run.py" "$HERE/data/bulk_a.json" "$WORK/"
cd "$WORK"
export OMP_NUM_THREADS=1
python -I jobs.py "$NAME" > "$NAME.out" 2>&1
echo "finished: $WORK/res_$NAME.json (compare E with $HERE/data/res_$NAME.json)"
