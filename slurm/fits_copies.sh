#!/bin/bash
# Repair the embedded VOTable header of the table files (TOPCAT), then write FITS copies of every product
# to data/output_fits/ (kept out of data/output/ so deliver.sbatch does not copy them to $HOME, which has
# no room). Small enough for dev:
#   srun -p dev -c 4 --mem=16G -t 01:30:00 bash slurm/fits_copies.sh
set -euo pipefail
cd "$(dirname "$0")/.."
source env/load_env.sh
out="$(readlink -f data)/output"
fits="$(readlink -f data)/output_fits"
python -u scripts/fix_table_metadata.py "$out/tables"
python -u scripts/tables_to_fits.py "$out/tables" "$fits/tables" --procs 3
python -u scripts/tables_to_fits.py "$out" "$fits" --procs 3 \
  --only galah_dr4_gaia_dr4_neighbours galah_dr4_gaia_dr4_blends galah_dr4_gaia_dr4_table_counts \
     galah_dr4_gaia_dr4_match_corrections galah_dr4_gaia_dr4_dynamics_binarity galah_dr4_gaia_dr4_galah_validation
cp -p "$out/galah_dr4_gaia_dr4_match.fits" "$out/galah_dr4_gaia_dr4_match.fits.json" "$fits/"
( cd "$fits" && find . -type f ! -name SHA256SUMS -print0 | sort -z | xargs -0 sha256sum > SHA256SUMS )
du -sh "$fits"
