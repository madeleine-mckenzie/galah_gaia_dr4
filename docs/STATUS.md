# Status (2026-12-03, end of day)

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

## Running (submitted 2026-12-03 ~17:20 PST)
- Step 4a extraction: array job 54612315 (60 tasks, kipac) -> data/interim/xmatch/tables/full/
- Step 4b assembly: job 54612316 (starts only if every array task succeeds, afterok)
  -> data/output/tables/<table>.parquet + reports/tables/summary.md
- Check: `squeue --me`; `sacct -j 54612315 -o JobID,State,Elapsed,MaxRSS`; logs/tb_extract-*.out,
  logs/tb_assemble-*.out. If any task fails, the assembly never starts: find the cause in that task's
  log, rerun only that task (`sbatch --array=<i> slurm/tables_extract.sbatch`), then submit the assembly.
- data/output/tables/ and reports/tables/ currently hold a 2-region TEST (8 tables). The assembly
  overwrites them.
- Download when done (from a laptop):
  `rsync -avP mm104@dtn.sherlock.stanford.edu:/scratch/users/mm104/galah_gaia_dr4/output/ ~/galah_gaia_dr4/`

## Next
- Check the final report and figures, then show them to the user (they had not been reviewed at the time
  of writing).
- Push to GitHub (public repo madeleine-mckenzie/galah_gaia_dr4) only after the user explicitly approves.
- Step 4 (running, see above): one Parquet file per DR4 table, no stacked wide table (user decision).
  Pair tables (nss_resolved_pair, optical_pair) also keep rows where the GALAH star is the secondary
  (galah_role). After the run: review reports/tables/summary.md (one-to-one vs one-to-many), propose
  primary-row rules for the one-to-many tables and get the user's approval, then add is_primary and
  in_<table>/n_<table> columns to the match table. Back up the final products (they are on $SCRATCH).
  The size estimate from the test is ~4-5 GB.
- Still owed by the user: where the GALAH input file came from (for the README).

## Gotchas learned
- `pyarrow .to_pandas()` turns int64 columns that contain nulls into float64, which rounds Gaia ids.
  Use `galah_dr4x.common.read_parquet_pd` or `types_mapper`. Building a DataFrame from dicts that have
  gaps does the same. The combine step asserts that ids are intact.
- Sherlock's git is 1.8.3, which has no `git -C`.
- Slurm MaxRSS sits at about 16.76 GB on `dev` jobs whatever they do; it seems to count file cache.
- Dr3Neighbourhood.angular_distance is in mas.
