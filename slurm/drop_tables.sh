#!/bin/bash
# Rebuild the shipped tables without the ones in config tables.dropped, document them, refresh the counts
# table, remove them from the delivered copies, then final checks + copy to $HOME. Fits on dev:
#   srun -p dev -c 4 --mem=16G -t 01:00:00 bash slurm/drop_tables.sh
set -euo pipefail
cd "$(dirname "$0")/.."
export SLURM_SUBMIT_DIR="$PWD"
source env/load_env.sh
python -u scripts/tables_assemble.py --run full
python -u scripts/tables_flags.py
python -u scripts/drop_tables.py
fits="$(readlink -f data)/output_fits"
cp -p README.md "$fits/README.md"
( cd "$fits" && find . -type f ! -name SHA256SUMS -print0 | sort -z | xargs -0 sha256sum > SHA256SUMS )
bash slurm/deliver.sbatch
