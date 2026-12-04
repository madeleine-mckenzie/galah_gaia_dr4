# galah_gaia_dr4
Crossmatch of GALAH with Gaia DR4.

## Layout
- `CLAUDE.md`: working instructions for Claude Code sessions on this repo
- `docs/`: notes and decisions
- `inputs/`: small input tables (with provenance below)
- `src/`, `slurm/`, `notebooks/`, `env/`: code, job scripts, notebooks, environment
- `data/` (not in git): symlink to $SCRATCH/galah_gaia_dr4 for downloads and outputs

## Where data goes
- `inputs/galah_dr4_allstar_ID_ONLY.fits`: GALAH input star list (in $HOME, so backed up and
  not purged; `*.fits` is gitignored, so it is never committed). Provenance below.
- `data/raw/`: copies of what was read from the Gaia DR4 mirror, one folder per table, each with a
  JSON sidecar.
- `data/interim/`: DR3->DR4 mapping and the per-table pieces before the final join.
- `data/output/`: the wide table as it is built. Final copies go to Oak project space (folder
  to be decided). $SCRATCH is purged after 90 days, so it never holds the only copy.
- `docs/mirror_inventory.json`: tables present in the mirror, with columns and dtypes
  (`scripts/inspect_mirror.py`).

## Input provenance
- galah_dr4_allstar_ID_ONLY.fits: uploaded 2026-12-03 (sha256 7586a8ae…); checks in docs/galah_input_checks.md. Upstream origin: TODO (user)

Status: set up 2026-12-03; no code yet.
