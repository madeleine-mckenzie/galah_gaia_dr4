#!/bin/bash
# Final consistency checks; only if all pass, copy data/output/ to $HOME/galah_gaia_dr4_output/
# (not purged; download from there or from $SCRATCH). Never deletes anything at the destination.
#   sbatch --dependency=afterok:<finalize_job_id> slurm/deliver.sbatch
#SBATCH -p kipac,hns          # either partition, whichever starts first (KIPAC_PARTITION.md)
#SBATCH -J deliver
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -t 01:00:00
#SBATCH -o logs/%x-%j.out

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source env/load_env.sh
python -u scripts/final_checks.py
dest="$HOME/galah_gaia_dr4_output"
mkdir -p "$dest"
rsync -a "$(readlink -f data)/output/" "$dest/"
cp -p README.md "$dest/README.md"
mkdir -p "$dest/reports" "$dest/docs" && rsync -a reports/ "$dest/reports/" && rsync -a --exclude mirror_inventory.json docs/ "$dest/docs/"
( cd "$dest" && find . -type f ! -name SHA256SUMS -print0 | sort -z | xargs -0 sha256sum > SHA256SUMS )
du -sh "$dest"
