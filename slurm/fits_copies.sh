#!/bin/bash
# Repair the embedded VOTable header of the table files (TOPCAT), then write FITS copies of every product
# to data/output_fits/ (kept out of data/output/ so deliver.sbatch does not copy them to $HOME, which has
# no room). Needs > 16 GB (the validation table hit 16 GB on 2026-12-05):
#   sbatch -p kipac,hns -c 4 --mem=48G -t 03:00:00 -o logs/%x-%j.out --wrap "bash slurm/fits_copies.sh"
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
# the publication catalogue writes its own FITS copy (GALAH's column formats; scripts/publication_catalogue.py). It must hold the DR4 values, not GALAH's DR3 ones (a writer bug once did that)
python -u -c "import sys; sys.path.insert(0, 'scripts'); import final_checks as f; from galah_dr4x.common import load_config, path; c = load_config(); o = path(c['output_dir']); f.check_publication(c, o / 'galah_dr4_allstar_gaiadr4.parquet', o / 'galah_dr4_gaia_dr4_dynamics_binarity.parquet', '$fits/galah_dr4_allstar_gaiadr4.fits'); sys.exit(0 if all(f.results) else 1)"
cp -p "$out/galah_dr4_gaia_dr4_match.fits" "$out/galah_dr4_gaia_dr4_match.fits.json" "$fits/"
( cd "$fits" && find . -type f ! -name SHA256SUMS -print0 | sort -z | xargs -0 sha256sum > SHA256SUMS )
du -sh "$fits"
