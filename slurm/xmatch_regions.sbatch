#!/bin/bash
# Step 3b: scan Dr3Neighbourhood + fetch DR4 candidates, one array task per slice of mirror regions.
# Submit from the repo root:  sbatch --array=0-59%30 slurm/xmatch_regions.sbatch
# Test:                       sbatch --array=0 --export=ALL,MAX_REGIONS=5 slurm/xmatch_regions.sbatch
#SBATCH -p kipac
#SBATCH -J xm_regions
#SBATCH -c 2
#SBATCH --mem=12G
#SBATCH -t 02:00:00
#SBATCH -o logs/%x-%A_%a.out

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source env/load_env.sh
python -c "import sys, pyarrow, numpy; print(sys.version.split()[0], 'pyarrow', pyarrow.__version__, 'numpy', numpy.__version__)"
python scripts/xmatch_regions.py --task "$SLURM_ARRAY_TASK_ID" ${MAX_REGIONS:+--max-regions $MAX_REGIONS}
