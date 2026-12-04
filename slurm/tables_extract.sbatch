#!/bin/bash
# Step 4a: extract rows of all Gaia DR4 tables for matched GALAH stars, one array task per region slice.
# Submit from the repo root:  sbatch --array=0-59%30 slurm/tables_extract.sbatch
# Tested 2026-12-03: ~25 s per dense region for all tables -> ~10-15 min per task with 60 tasks.
#SBATCH -p kipac,hns          # either partition, whichever starts first (KIPAC_PARTITION.md)
#SBATCH -J tb_extract
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH -t 01:30:00
#SBATCH -o logs/%x-%A_%a.out

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source env/load_env.sh
python -c "import sys, pyarrow, numpy; print(sys.version.split()[0], 'pyarrow', pyarrow.__version__, 'numpy', numpy.__version__)"
python -u scripts/tables_extract.py --run full --task "$SLURM_ARRAY_TASK_ID" --n-tasks 60
