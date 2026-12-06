#!/bin/bash
# GALAH-based validation of the products (needs data/raw/galah allstar/allspec, compacted by galah_catalogues.py):
# per-star validation table (published), figures and reports; then the publication catalogue.
#   sbatch --dependency=afterok:<finalize_job_id> slurm/validate.sbatch
#SBATCH -p kipac,hns          # either partition, whichever starts first (KIPAC_PARTITION.md)
#SBATCH -J validate
#SBATCH -c 2
#SBATCH --mem=48G          # the publication catalogue's FITS copy needs ~24 GB
#SBATCH -t 02:00:00
#SBATCH -o logs/%x-%j.out
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source env/load_env.sh
python -u scripts/validate_galah.py --products data/output --tag after --publish
python -u scripts/validation_plots.py --tag after
python -u scripts/binary_agreement.py --products data/output --validation after
python -u scripts/fixes_report.py
python -u scripts/validation_report.py
python -u scripts/publication_catalogue.py   # galah_dr4_allstar_gaiadr4 (+ its FITS copy in output_fits/), from the dynamics table
