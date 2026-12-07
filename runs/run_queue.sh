#!/bin/sh
# Runs queued DFT jobs 5 at a time (one core each), skipping any whose res_<name>.json exists.
cd "$(dirname "$0")"
caffeinate -dimsu -w $$ &
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
PY=$HOME/venvs/gpaw/bin/python
for j in ${@:-bulk_Fe Fe_on_MgO vac_clean bulk_Cu atom_Fe vac_Cu O2 O_on_MgO}; do
  [ -f res_$j.json ] || echo $j
done | xargs -P ${P:-5} -I{} sh -c "nice -n 10 $PY -I jobs.py {} > q_{}.log 2>&1"
echo QUEUE_DONE > queue_done_${Q:-main}.flag
