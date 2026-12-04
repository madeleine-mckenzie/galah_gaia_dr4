#!/bin/bash
# Step 3b, full scan inside one small allocation: N parallel slices of the mirror regions.
# Each region takes ~0.3-1 s, so the whole table is ~10-30 min; a big array is not needed.
# Run from the repo root, e.g.:
#   srun -p dev -c 4 --mem=16G -t 01:00:00 -J xm_regions bash slurm/xmatch_regions_dev.sh 4
set -euo pipefail
N=${1:-4}
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source env/load_env.sh
python -c "import sys, pyarrow, numpy; print(sys.version.split()[0], 'pyarrow', pyarrow.__version__, 'numpy', numpy.__version__)"
pids=()
for ((i=0; i<N; i++)); do
  python scripts/xmatch_regions.py --task "$i" --n-tasks "$N" > "logs/xm_regions-${SLURM_JOB_ID:-local}_$i.out" 2>&1 &
  pids+=($!)
done
rc=0
for p in "${pids[@]}"; do wait "$p" || rc=1; done
echo "all slices done, rc=$rc"
exit $rc
