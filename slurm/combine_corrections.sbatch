#!/bin/bash
# Steps 3a, 3c, 3d: input checks, combine the region scans into match_combined.parquet, apply the corrections and
# write the published match table (+ FITS, corrections table, match_status / match_note).
#   sbatch slurm/combine_corrections.sbatch
#SBATCH -p kipac,hns          # either partition, whichever starts first (KIPAC_PARTITION.md)
#SBATCH -J xm_combine
#SBATCH -c 2
#SBATCH --mem=48G          # corrections peaked at 33.5 GB RSS (2026-12-05)
#SBATCH -t 01:00:00
#SBATCH -o logs/%x-%j.out
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source env/load_env.sh
python -u scripts/xmatch_prep.py
python -u scripts/xmatch_combine.py
python -u scripts/xmatch_corrections.py
