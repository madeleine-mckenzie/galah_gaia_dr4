#!/bin/bash
# Dynamics + binarity summary, its FITS copy, then final checks + copy to $HOME. Fits on dev:
#   srun -p dev -c 4 --mem=16G -t 00:45:00 bash slurm/dynamics.sh
set -euo pipefail
cd "$(dirname "$0")/.."
export SLURM_SUBMIT_DIR="$PWD"
source env/load_env.sh
out="$(readlink -f data)/output"; fits="$(readlink -f data)/output_fits"
python -u scripts/dynamics_binarity.py
python -u scripts/tables_to_fits.py "$out" "$fits" --only galah_dr4_gaia_dr4_dynamics_binarity
bash slurm/deliver.sbatch
cp -p README.md "$fits/README.md"
( cd "$fits" && find . -type f ! -name SHA256SUMS -print0 | sort -z | xargs -0 sha256sum > SHA256SUMS )
