#!/bin/bash
# Crossmatch report: reports/xmatch/README.md + figs (reads the match table, candidates, 40 DR3 mirror files).
#   sbatch slurm/xmatch_report.sbatch
# Small (2 CPU, <16 GB, a few minutes), so dev also works (dev takes srun, not sbatch):
#   srun -p dev -c 2 --mem=16G -t 00:45:00 -J xm_report bash slurm/xmatch_report.sbatch
#SBATCH -p kipac,hns          # either partition, whichever starts first (KIPAC_PARTITION.md)
#SBATCH -J xm_report
#SBATCH -c 2
#SBATCH --mem=32G
#SBATCH -t 00:45:00
#SBATCH -o logs/%x-%j.out

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source env/load_env.sh
python -u scripts/xmatch_report.py
