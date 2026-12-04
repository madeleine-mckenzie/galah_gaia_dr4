#!/bin/bash
# Step 4b: one Parquet file per table + reports/tables/summary.md. Submit with a dependency on the array:
#   sbatch --dependency=afterok:<array_job_id> slurm/tables_assemble.sbatch
#SBATCH -p kipac,hns          # either partition, whichever starts first (KIPAC_PARTITION.md)
#SBATCH -J tb_assemble
#SBATCH -c 2
#SBATCH --mem=48G
#SBATCH -t 02:00:00
#SBATCH -o logs/%x-%j.out

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source env/load_env.sh
python -u scripts/tables_assemble.py --run full
