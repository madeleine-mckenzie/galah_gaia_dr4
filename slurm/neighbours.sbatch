#!/bin/bash
# Step 5: DR4 neighbours of the matched GALAH stars (blend flag), one array task per slice of regions.
#   sbatch --array=0-19 slurm/neighbours.sbatch     (n_tasks in config/xmatch.yaml, neighbours.n_tasks)
#SBATCH -p kipac,hns          # either partition, whichever starts first (KIPAC_PARTITION.md)
#SBATCH -J nb_search
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -t 01:00:00
#SBATCH -o logs/%x-%A_%a.out

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source env/load_env.sh
python -u scripts/neighbours.py --task "$SLURM_ARRAY_TASK_ID"
