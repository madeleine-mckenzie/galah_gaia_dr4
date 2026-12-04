#!/bin/bash
# After assembly and the neighbour search: row flags + counts, neighbours/blends, then reports.
#   sbatch --dependency=afterok:<assemble_job_id>:<neighbours_array_id> slurm/finalize.sbatch
#SBATCH -p kipac,hns          # either partition, whichever starts first (KIPAC_PARTITION.md)
#SBATCH -J finalize
#SBATCH -c 2
#SBATCH --mem=32G
#SBATCH -t 01:00:00
#SBATCH -o logs/%x-%j.out

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source env/load_env.sh
python -u scripts/tables_flags.py
python -u scripts/gaia_source_fill.py
python -u scripts/neighbours_assemble.py
python -u scripts/dynamics_binarity.py
python -u scripts/investigate_no_candidate.py
python -u scripts/xmatch_report.py
python -u scripts/diagnose_unmatched.py
