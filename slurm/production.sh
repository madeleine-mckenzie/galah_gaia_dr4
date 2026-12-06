#!/bin/bash
# Full production run from the region scans onward (the scans depend only on the GALAH DR3 ids; rerun them with
# slurm/xmatch_regions.sbatch if the input changes). Only submits jobs, chained with afterok dependencies:
#   combine+corrections -> tables extract (array) -> assemble ┐
#                       -> neighbours (array) ───────────────┴-> finalize -> validate (+ publication catalogue) -> deliver -> FITS copies
# Run from the repo root on a login node:  bash slurm/production.sh
set -euo pipefail
cd "$(dirname "$0")/.."
test -z "$(git status --porcelain --untracked-files=no)" || { echo "commit first: sidecars record the git state"; exit 1; }
sub() { sbatch --parsable --kill-on-invalid-dep=yes "$@"; }
c=$(sub slurm/combine_corrections.sbatch)
x=$(sub --dependency=afterok:$c --array=0-59%30 slurm/tables_extract.sbatch)
a=$(sub --dependency=afterok:$x slurm/tables_assemble.sbatch)
n=$(sub --dependency=afterok:$c --array=0-19 slurm/neighbours.sbatch)
f=$(sub --dependency=afterok:$a:$n slurm/finalize.sbatch)
v=$(sub --dependency=afterok:$f slurm/validate.sbatch)
d=$(sub --dependency=afterok:$v slurm/deliver.sbatch)
k=$(sub --dependency=afterok:$d -p kipac,hns -c 4 --mem=48G -t 03:00:00 -J fits -o logs/%x-%j.out --wrap "bash slurm/fits_copies.sh")
echo "combine $c extract $x assemble $a neighbours $n finalize $f validate $v deliver $d fits $k"
echo "$k"
