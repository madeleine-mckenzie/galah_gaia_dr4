# galah_gaia_dr4: GALAH x Gaia DR4 crossmatch

## Goals
TODO (user): what the crossmatch is for (science goal, which GALAH release, which Gaia DR4
tables/columns are needed, what the output product is and whether it will be public).

## Where things live (Sherlock)
- Code, configs, small inputs: this git repo, $HOME/projects/galah_gaia_dr4
- Large data: `data/` is a symlink to $SCRATCH/galah_gaia_dr4 (raw/, interim/, logs/).
  $SCRATCH is purged after 90 days without modification: never keep the only copy of final
  products there; copy finished products to $HOME (small) or project space on Oak.
- Gaia DR4: KIPAC mirror on Oak, $OAK/data/gaia/dr4 (group oak_p-c4u; read in place, never write
  there; layout notes in $OAK/data/gaia/KIPAC_PARTITION.md). Parquet tables partitioned by
  data/region=<HEALPix quadtree cell>/sector_*/; the cell follows from source_id. A reader exists in
  the sister project: ~/projects/gcs_gaia_dr4/src/vb21dr4/dr4_mirror.py (copy it here, don't import
  across repos).
- GALAH data: TODO (release, location, provenance).

## Rules for working on Sherlock
- Read /etc/agents/AGENTS.md first (site rules for agents).
- Login nodes are for editing, git and submitting jobs only. Run anything heavier than a quick
  check through Slurm. Use `-p kipac` (the user is in sh_o-kipac): `normal` is blocked by
  MaxCpuPerAccount for the risahw group; `dev` allows only 4 CPU / 16 GB per user and no sbatch.
- Python env: `source env/load_env.sh` (Sherlock modules + the gcs_gaia_dr4 venv for now).
- Gaia archive credentials live in ~/.gaia_credentials (chmod 600). Never print, commit or put
  them in a script.
- Do not delete anything under data/raw/: raw downloads are the provenance record.
- Never commit data, journal PDFs or credentials (see .gitignore).

## Conventions
- Every download writes a JSON sidecar next to its file: exact query/selection, table names,
  date, git commit.
- Tunable choices (match radius, epochs, quality cuts) go in a config file, not hard-coded.
- Gaia source_ids (~6e18) exceed float64's exact range: keep id columns int64 / nullable Int64
  through every merge, and assert row counts after joins.
- Crossmatching: GALAH may carry Gaia DR3 (or EDR3) source_ids. DR4 ids mostly carry over but not
  all: match by id, then by position at a common epoch (DR4 ref_epoch J2017.5), or use the DR4
  Dr3Neighbourhood table. Record the rules and per-method counts in the output metadata.
- Cite the source (paper + section) for every cut taken from a paper. When DR4 behaviour is
  uncertain, check the DR4 documentation instead of assuming DR3 behaviour.
