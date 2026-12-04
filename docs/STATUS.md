# Status (2026-12-04, early morning)

Read `/etc/agents/AGENTS.md` (and the topic files it names) at the start of every session on Sherlock,
including after resuming from a summary.

## State: products complete and validated
- Products in `data/output/` ($SCRATCH) and a copy in **`~/galah_gaia_dr4_output/`** (4.7 GB, not purged,
  with README, docs, reports and `SHA256SUMS`, all checksums verified 2026-12-04).
  Download: `rsync -avP mm104@dtn.sherlock.stanford.edu:/home/users/mm104/galah_gaia_dr4_output/ ./galah_gaia_dr4_output/`
- Dynamics + binarity table `galah_dr4_gaia_dr4_dynamics_binarity` (Parquet + FITS), 2026-12-04.
- `tables/gaia_source` filled to one row per GALAH spectrum (`scripts/gaia_source_fill.py`, `row_origin`); dynamics
  table flags `dr4_duplicate_pair`. Pipeline readers use ESA rows via `common.read_gaia_source_pd`.
- `scripts/final_checks.py`: **72/72 checks passed** (logs/fill-*.out) (2026-12-04, logs/drop_tables-*.out; fewer checks than before
  because there are 5 fewer tables).
- FITS copies of every product: `$SCRATCH/galah_gaia_dr4/output_fits/` (6.9 GB, 41 tables, own SHA256SUMS; not in $HOME,
  which has no room). Download: `rsync -avP mm104@dtn.sherlock.stanford.edu:/scratch/users/mm104/galah_gaia_dr4/output_fits/ ./galah_gaia_dr4_fits/`
- 2026-12-04: TOPCAT failed on `tables/*.parquet` (ArrayIndexOutOfBoundsException): the embedded VOTable header
  from the mirror did not list our added columns. Fixed in place (`scripts/fix_table_metadata.py`, data checked
  unchanged) and in tables_assemble/tables_flags; final_checks now tests it.
- Match: 917,583 of 917,588 (917,179 Dr3Neighbourhood, 403 position, 1 manual), 5 unmatched
  (`docs/unmatched_stars.md`).
- 41 DR4 tables in `tables/` (5 more built but not shipped: config `tables.dropped`, `docs/dropped_tables.md`);
  flags `adopted_in_gaia_source`, `is_primary`; counts table.
- Neighbours / blends: 31,523 `possible_blend` stars; 620,124 star-neighbour pairs within 5".
- Reports: `reports/xmatch/`, `reports/tables/`, `reports/multiplicity/`. Guides: README TL;DR,
  `docs/dr4_tables.md`. All pushed to GitHub (user approved pushes after validation, 2026-12-03).

## Pipeline (order; all job scripts in slurm/)
1. `xmatch_prep.py` → `xmatch_regions.sbatch` (Dr3Neighbourhood scan) → `xmatch_combine.py` (dev, ~5 min)
2. `tables_extract.sbatch` (array 0-59, ~13 min each) → `tables_assemble.sbatch`
3. `neighbours.sbatch` (array 0-19, < 3 min each; needs only the match table)
4. `finalize.sbatch` (flags, neighbours/blends, reports) → `deliver.sbatch` (final checks, copy to ~)
5. `multiplicity_report.py` (dev, ~2 min)
If only a few stars change, rerun only the extraction tasks whose regions hold them (see the region→task
mapping in tables_extract.py: task = index of region in the sorted union of labels, mod n_tasks).

## Possible next steps (none requested yet)
- Long-term home: products are in $HOME (not purged) and $SCRATCH; an Oak project folder would be better
  for sharing ($OAK/data/gaia is a read-only mirror; ask the user for a path).
- `data/interim/` (5.9 GB on $SCRATCH) holds intermediate files and backups of earlier match tables
  (`data/interim/xmatch/prev_match_bb4f1d4/`); can be deleted once the user is happy, or left to purge.
- Not extracted but in the mirror: epoch photometry, RVS/XP spectra (docs/dr4_tables.md, "Not included").
- Blend thresholds (config `neighbours`) are our choice; the user may want to tune them for the
  disentangling work.
- CLAUDE.md "Goals" section is still a TODO for the user.

## Done (history)
1. Mirror inventory: 50 DR4 tables used (`docs/mirror_inventory.json`); the external best-neighbour tables
   and the `nss_*_supp` tables are not in the mirror.
2. GALAH input checks (`docs/galah_input_checks.md`). Input: `galah_dr4_allstar_240705.fits` from the GALAH
   website, columns selected by the user in TOPCAT. ra/dec are 2MASS positions (epoch ~2000); 25 April-2021
   fields have wrong positions (ids fine).
3. Crossmatch (Dr3Neighbourhood, then position fallback; DR4 duplicate losers skipped). 390 DR3 ids without
   a neighbourhood candidate are DR3 binaries/close pairs that DR4 lists only as duplicate pairs in all_source.
4. Step 4 extraction (46 tables with GALAH rows, 3 empty). 190 counterparts exist only in
   gaia_source_environment / crowded_field_source (not a bug: separate DR4 source lists).
5. Step 4c flags. nss_two_body_orbit adopted solution derived from the data (exact equality of astrometry);
   9,855 stars hit the DR4 known issue (no gaia_source parallax/pm for OrbitalPoorlyConstrained /
   AstroSpectroSB2).
6. Unmatched stars investigated: 4 April-2021 stars recovered at their DR3 position (`pos_centre = dr3`);
   06450285+0039450 identified by its G and BP-RP (user's idea) → manual match 3125604523445696896
   (probably blended with a 2.45" companion); Aldebaran/Arcturus only in bright_source_astrometry
   (position only); α Cen not in DR4; Vesta = solar spectrum.
7. Neighbour search and blends: spurious DR4 sources excluded (in_gaia_source = false and
   spurious_class > 0, DR4 Content and Properties App. B.2); duplication losers excluded; SEA components
   that coincide with an all_source neighbour dropped.

## Gotchas learned
- pandas turns a list of ints with None (or a concat with an all-None frame) into float64: Gaia ids get rounded.
  Build id columns from Python ints (object dtype) or Arrow directly; gaia_source_fill.py asserts this.
- The mirror's Parquet files carry an `IVOA.VOTable-Parquet.content` header that TOPCAT indexes by column
  position: any added column needs a FIELD (`common.fix_votable_meta`). pandas/pyarrow ignore it, so only a
  header check catches this. The mirror's nss_acceleration_astro header is invalid XML (`<Fg>`).
- On the DTN a relative rsync path starts in $SCRATCH, not $HOME: give absolute paths.
- Astropy masks NaN when reading FITS (use `mask_invalid=False` to compare); Arrow `equals()` treats NaN != NaN.
- `pyarrow .to_pandas()` turns int64 columns that contain nulls into float64, which rounds Gaia ids.
  Use `galah_dr4x.common.read_parquet_pd` or `types_mapper`. Building a DataFrame from dicts that have
  gaps does the same. The combine step asserts that ids are intact.
- Sherlock's git is 1.8.3, which has no `git -C`.
- Slurm MaxRSS sits at about 16.76 GB on `dev` jobs whatever they do; it seems to count file cache.
- Dr3Neighbourhood.angular_distance is in mas.
- A DataFrame column named `eq` (or any DataFrame method name) is shadowed by the method under attribute
  access: use `df["col"]`.
- Sidecars record `git dirty`: don't edit tracked files while a job that writes outputs is running;
  commit first. Untracked new files don't count.
- `tables_assemble.py` rewrites `reports/tables/summary.md`; `tables_flags.py` appends its own section, so
  don't hand-edit that file.
- Small jobs (combine, reports, diagnostics) fit on `dev` via `srun` (no sbatch on dev); arrays go to
  kipac,hns.
- Node.js for the dataviz palette validator: `module load devel nodejs/24.13.0`.
