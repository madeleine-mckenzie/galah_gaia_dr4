#!/bin/bash
# GALAH DR3 -> Gaia DR4: the same pipeline as slurm/production.sh, driven by config/xmatch_dr3.yaml
# (products galah_dr3_gaia_dr4_* in data/output_dr3, FITS copies in data/output_fits_dr3, reports in reports/dr3).
# Needs inputs/galah_dr3_allstar_ID_ONLY.fits (scripts/galah_dr3_input.py). Only submits jobs, chained with afterok:
#   input -> prep -> region scans (array) -> combine+corrections -> tables extract (array) -> assemble ┐
#                                                       -> neighbours (array) ──────────────┴-> finalize -> checks -> FITS
# No GALAH-based validation and no publication catalogue (GALAH DR4 only). Products are not copied to $HOME (no room).
# Run from the repo root on a login node:  bash slurm/production_dr3.sh
set -euo pipefail
cd "$(dirname "$0")/.."
test -z "$(git status --porcelain --untracked-files=no)" || { echo "commit first: sidecars record the git state"; exit 1; }
export XMATCH_CONFIG=config/xmatch_dr3.yaml
sub() { sbatch --parsable --kill-on-invalid-dep=yes --export=ALL "$@"; }
i=$(sub -p kipac,hns -c 8 --mem=32G -t 00:40:00 -J xm3_input -o logs/%x-%j.out --wrap "source env/load_env.sh && python -u scripts/galah_dr3_input.py --procs 8")
p=$(sub --dependency=afterok:$i -p kipac,hns -c 1 --mem=8G -t 00:20:00 -J xm3_prep -o logs/%x-%j.out --wrap "source env/load_env.sh && python -u scripts/xmatch_prep.py")
r=$(sub --dependency=afterok:$p --array=0-59%30 slurm/xmatch_regions.sbatch)
c=$(sub --dependency=afterok:$r slurm/combine_corrections.sbatch)
x=$(sub --dependency=afterok:$c --array=0-59%30 slurm/tables_extract.sbatch)
a=$(sub --dependency=afterok:$x slurm/tables_assemble.sbatch)
n=$(sub --dependency=afterok:$c --array=0-19 slurm/neighbours.sbatch)
f=$(sub --dependency=afterok:$a:$n slurm/finalize.sbatch)
k=$(sub --dependency=afterok:$f -p kipac,hns -c 2 --mem=32G -t 01:00:00 -J xm3_checks -o logs/%x-%j.out --wrap "source env/load_env.sh && python -u scripts/final_checks.py")
t=$(sub --dependency=afterok:$k -p kipac,hns -c 4 --mem=48G -t 03:00:00 -J xm3_fits -o logs/%x-%j.out --wrap "bash slurm/fits_copies.sh")
echo "input $i prep $p regions $r combine $c extract $x assemble $a neighbours $n finalize $f checks $k fits $t"
