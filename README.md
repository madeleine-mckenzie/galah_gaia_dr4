# galah_gaia_dr4
Crossmatch of GALAH DR4 (allstar, 917,588 spectra) with Gaia DR4, and extraction of every Gaia DR4
table row for the matched stars. Runs on Sherlock against the KIPAC Gaia DR4 mirror on Oak.

## Input
`inputs/galah_dr4_allstar_ID_ONLY.fits` (not in git; `*.fits` is ignored): 917,588 rows, columns
`sobject_id, tmass_id, gaiadr3_source_id, ra, dec, phot_g_mean_mag, bp_rp`, sha256 `7586a8ae9e97e465…bb35dbf`.
Made by the user in TOPCAT from `galah_dr4_allstar_240705.fits` (GALAH DR4 allstar catalogue, GALAH
website download), keeping only the columns needed for the crossmatch.
The `ra`/`dec` are 2MASS positions (epoch ~2000), not Gaia DR3; 25 April-2021 fields have wrong positions
(their DR3 ids are fine). Checks: `docs/galah_input_checks.md`.

## Output products (`data/output/`, on $SCRATCH)
| file | content |
|---|---|
| `galah_dr4_gaia_dr4_match.{parquet,fits}` | one row per GALAH spectrum: `gaiadr4_source_id`, `match_method`, quality flags, key DR4 values |
| `tables/<table>.parquet` | for each of 46 Gaia DR4 tables, every row for the matched stars: `sobject_id`, `gaiadr4_source_id`, `galah_role`, then the table's columns unchanged |
| `galah_dr4_gaia_dr4_table_counts.parquet` | rows per star in each table (`n_<table>`) |
| `galah_dr4_gaia_dr4_neighbours.parquet` | per star: DR4 neighbours within 2/3/5", flux ratios, nearest/brightest neighbour, `possible_blend` |
| `galah_dr4_gaia_dr4_blends.parquet` | one row per (GALAH star, DR4 neighbour within 5"): both stars' G, BP-RP, parallax, pm; separation, PA, flux ratio; DR4 pair-table membership. For spectral disentangling |

Every file has a `.json` sidecar (selection, rules, counts, git commit, Slurm job).
Table summary: `reports/tables/summary.md`. Crossmatch report and figures: `reports/xmatch/README.md`.

Download (from your own computer):
`rsync -avP <sunetid>@dtn.sherlock.stanford.edu:/scratch/users/mm104/galah_gaia_dr4/output/ ./galah_gaia_dr4/`

## Method (rules and thresholds in `config/xmatch.yaml`)
1. `scripts/xmatch_prep.py`: input checks (ids far from their position, fields with bad positions).
2. `scripts/xmatch_regions.py` (Slurm, 4 slices): full scan of DR4 `Dr3Neighbourhood` for the GALAH DR3 ids.
3. `scripts/xmatch_combine.py`: best candidate per star (probable_match, then angular distance, then
   magnitude difference); position fallback (nearest `all_source_astrometry` source within 2", DR4 positions
   moved to the GALAH epoch; DR3 position at J2016.0 for stars with a wrong GALAH position); DR4 duplicate
   losers (quality_flag bit 3) skipped and recorded; shared counterparts flagged, never dropped.
4. `scripts/tables_extract.py` (Slurm array) and `scripts/tables_assemble.py`: per-table extraction.
5. `scripts/tables_flags.py`: row-selection flags for one-to-many tables (below) and the counts table.
   `scripts/neighbours.py` (Slurm array) and `scripts/neighbours_assemble.py`: DR4 neighbours of every matched
   star (all_source, without spurious sources and duplication losers, plus unmatched source-environment
   components) and the blend flag.
6. Reports: `scripts/xmatch_report.py`, `scripts/investigate_no_candidate.py`, `scripts/diagnose_unmatched.py`.
`slurm/` holds the job scripts; `docs/STATUS.md` the run log.

## Things to know when using the products
- **Blends.** `possible_blend` = DR4 neighbours within 3" add at least 10% of the star's G flux (thresholds in
  `config/xmatch.yaml`, chosen from the ~2" fibre and typical seeing, not from a paper). Spurious DR4 sources
  (`in_gaia_source = false` and `spurious_class > 0`, DR4 Content and Properties, App. B.2) are excluded.
  A few neighbours < 0.3" with the target's G and no astrometry may be unflagged duplicates of the target:
  check `nb_astrometric_params` / `nb_in_gaia_source` in the blends table.
- **One-to-many tables** keep all rows. Flags: `vari_classifier_result.is_primary` (the `Ovr` classifier row)
  and `nss_two_body_orbit.adopted_in_gaia_source` (the solution whose astrometry gaia_source uses).
- **Missing gaia_source astrometry (DR4 known issue):** for `OrbitalPoorlyConstrained` and `AstroSpectroSB2`
  solutions gaia_source has no parallax / proper motion (9,855 GALAH stars); take them from the
  `adopted_in_gaia_source` row of `nss_two_body_orbit`. https://www.cosmos.esa.int/web/gaia/dr4-known-issues
- **RUWE** is null in gaia_source when the astrometry comes from a non-single-star or source-environment
  solution (~155k matched stars): do not use `ruwe` alone as a quality cut.
- **Not every counterpart is in gaia_source or all_source.** ~390 are DR4 duplicate pairs present only in
  all_source; 190 are source-environment / crowded-field sources present only in those tables
  (`dr4_astrometry_origin`). `tables/gaia_source.parquet` therefore has fewer stars than are matched.
- **Ids:** Gaia source_ids exceed float64 precision. Read Parquet with nullable Int64 (pandas
  `types_mapper`, or `galah_dr4x.common.read_parquet_pd`); `pyarrow.to_pandas()` on an id column with
  nulls silently rounds ids.
- **Unmatched and hand-matched stars** (Vesta, Aldebaran, Arcturus, α Cen, a blended pair, ...): `docs/unmatched_stars.md`; evidence in
  `reports/xmatch/unmatched_neighbours.md`, `reports/xmatch/unmatched_colour_check.md` and the
  crossmatch report.

## Layout
- `config/`, `scripts/`, `src/galah_dr4x/` (mirror readers, helpers), `slurm/`, `env/`, `docs/`, `reports/`
- `data/` (not in git): symlink to $SCRATCH/galah_gaia_dr4 (`raw/`, `interim/`, `output/`). $SCRATCH is
  purged after 90 days without modification: it must never hold the only copy of the final products.
