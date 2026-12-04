# Status (2026-12-03, late)

## Done
1. Mirror inventory: 50 Gaia DR4 tables used (`docs/mirror_inventory.json`). The 7 external
   best-neighbour tables are not in the mirror; dropped by the user.
2. GALAH input checks (`docs/galah_input_checks.md`). The input ra/dec are 2MASS positions (epoch ~2000),
   not Gaia DR3; the user has confirmed this. 25 April-2021 fields have wrong positions (their ids are fine).
3. DR3 -> DR4 crossmatch, run on `dev`:
   - `scripts/xmatch_prep.py` -> `data/interim/xmatch/galah_input.parquet`
   - `slurm/xmatch_regions_dev.sh` (4 slices, 5 min) -> `data/interim/xmatch/regions/part_*.parquet`
   - `scripts/xmatch_combine.py` -> `data/output/galah_dr4_gaia_dr4_match.{parquet,fits}`
   - Result: 917,578 of 917,588 matched (917,179 by Dr3Neighbourhood, 399 by position), 10 unmatched.
   - The 390 stars with a valid DR3 id but no neighbourhood candidate are DR3 binaries or close pairs
     (98.5% have RUWE > 1.4). In DR4 each is a duplicate pair in all_source (preferred entry plus a
     quality_flag-bit-3 loser), and neither entry is in gaia_source. The match points to the preferred
     entry; the loser is in `dr4_duplicate_loser_*`.
4. Report: `scripts/investigate_no_candidate.py`, `scripts/xmatch_report.py` -> `reports/xmatch/`.
5. Step 4 extraction + assembly finished 2026-12-03 (array 54612315, 60/60 COMPLETED; assembly 54612316
   COMPLETED): 46 Parquet files in data/output/tables/ (3.7 GB), 3 tables with no GALAH rows
   (bright_source_astrometry, vari_microlensing, vari_agn); summary in reports/tables/summary.md
   (39 one-to-one, 7 one-to-many). dr3_neighbourhood is the 50th inventory table (used by the match itself).
   Checks done on the output:
   - gaia_source: 917,191 stars = 917,578 matched - 387 not in gaia_source.
   - all_source_*: 917,388 stars. The missing 190 have astrometry_origin gaia_source_environment (189) or
     crowded_field_source (1), and their ids are in those tables, not in all_source. Per DR4 docs these
     tables are separate source lists (SEAPipe / crowded-field); a subset appears in gaia_source, and
     all_source_match links ids across them. Not a bug. Another 18,690 stars have astrometry_origin
     gaia_source_environment but keep an all_source id.
   - DR4 known issue (21,584 environment sources with parallax/pm wrongly set to 0,
     https://www.cosmos.esa.int/web/gaia/dr4-known-issues): no GALAH gaia_source or environment rows affected.
6. Report review: Fig 3 colour bar was drawn over the data (one bar shared by two panels with different
   scales); now one bar per panel. Report rerun on dev 2026-12-03 (srun job 54637811, logs/xm_report-dev3.out; fixed figure checked); slurm/xmatch_report.sbatch is the batch version.

7. Combine rerun from a clean commit (c57e223, sidecar dirty=false); identical to the previous match table up
   to float rounding (<1e-13 arcsec in separation columns). Previous copy: data/interim/xmatch/prev_match_bb4f1d4/.
8. Step 4c (`scripts/tables_flags.py`, rules in config tables.flags; run on dev, logs/tb_flags-dev2.out):
   vari_classifier_result.is_primary (Ovr row), nss_two_body_orbit.adopted_in_gaia_source (85,881 stars, every
   star with astrometry_origin nss_two_body_orbit gets exactly one row), and
   data/output/galah_dr4_gaia_dr4_table_counts.parquet (n_<table> per star). Other one-to-many tables: no flag.
   Science note: 9,855 GALAH stars have null parallax/pm in gaia_source (DR4 known issue for
   OrbitalPoorlyConstrained/AstroSpectroSB2); use the adopted nss_two_body_orbit row for them.

## Next
- Show the report and figures to the user (reviewed by Claude 2026-12-03; see item 6).
- Push to GitHub (public repo madeleine-mckenzie/galah_gaia_dr4) only after the user explicitly approves.
- Back up final products off $SCRATCH (match table, counts, tables/, ~4.2 GB): ask the user for an Oak
  project path ($OAK/data/gaia is a read-only mirror). Download (from a laptop):
  `rsync -avP mm104@dtn.sherlock.stanford.edu:/scratch/users/mm104/galah_gaia_dr4/output/ ~/galah_gaia_dr4/`
- README: describe the output products (match table, tables/, counts, flags).
- Still owed by the user: where the GALAH input file came from (for the README); CLAUDE.md Goals.

## Gotchas learned
- `pyarrow .to_pandas()` turns int64 columns that contain nulls into float64, which rounds Gaia ids.
  Use `galah_dr4x.common.read_parquet_pd` or `types_mapper`. Building a DataFrame from dicts that have
  gaps does the same. The combine step asserts that ids are intact.
- Sherlock's git is 1.8.3, which has no `git -C`.
- Slurm MaxRSS sits at about 16.76 GB on `dev` jobs whatever they do; it seems to count file cache.
- Dr3Neighbourhood.angular_distance is in mas.
- A DataFrame column named `eq` (or any DataFrame method name) is shadowed by the method under attribute access: use `df["col"]`.
