#!/bin/bash
# Repair the embedded VOTable header of the table files (TOPCAT), then write FITS copies of every product
# to data/output_fits/ (kept out of data/output/ so deliver.sbatch does not copy them to $HOME, which has
# no room). Needs > 16 GB (the validation table hit 16 GB on 2026-12-05):
#   sbatch -p kipac,hns -c 4 --mem=48G -t 03:00:00 -o logs/%x-%j.out --wrap "bash slurm/fits_copies.sh"
set -euo pipefail
cd "$(dirname "$0")/.."
source env/load_env.sh
# output and FITS dirs from the active config (XMATCH_CONFIG; GALAH DR3: data/output_dr3 -> data/output_fits_dr3)
read -r out pfx < <(python -c "from galah_dr4x.common import load_config, path; c = load_config(); print(path(c['output_dir']).resolve(), c['product_prefix'])")
fits="$(dirname "$out")/$(basename "$out" | sed 's/^output/output_fits/')"
python -u scripts/fix_table_metadata.py "$out/tables"
python -u scripts/tables_to_fits.py "$out/tables" "$fits/tables" --procs 3
python -u scripts/tables_to_fits.py "$out" "$fits" --procs 3 \
  --only ${pfx}_neighbours ${pfx}_blends ${pfx}_table_counts ${pfx}_match_corrections ${pfx}_dynamics_binarity \
     ${pfx}_galah_validation
# the publication catalogue writes its own FITS copy (GALAH's column formats; scripts/publication_catalogue.py). It must hold the DR4 values, not GALAH's DR3 ones (a writer bug once did that)
if test -f "$out/galah_dr4_allstar_gaiadr4.parquet"; then python -u -c "import sys; sys.path.insert(0, 'scripts'); import final_checks as f; from galah_dr4x.common import load_config, path; c = load_config(); o = path(c['output_dir']); f.check_publication(c, o / 'galah_dr4_allstar_gaiadr4.parquet', o / 'galah_dr4_gaia_dr4_dynamics_binarity.parquet', '$fits/galah_dr4_allstar_gaiadr4.fits'); sys.exit(0 if all(f.results) else 1)"; fi
cp -p "$out/${pfx}_match.fits" "$out/${pfx}_match.fits.json" "$fits/"
( cd "$fits" && find . -type f ! -name SHA256SUMS -print0 | sort -z | xargs -0 sha256sum > SHA256SUMS )
du -sh "$fits"
