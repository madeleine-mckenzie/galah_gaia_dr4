# galah_gaia_dr4
Crossmatch of GALAH DR4 (allstar, 917,588 spectra) with Gaia DR4, and extraction of every Gaia DR4
table row for the matched stars. Runs on Sherlock against the KIPAC Gaia DR4 mirror on Oak.

## TL;DR

**What was done**
- Every GALAH DR4 spectrum was matched to Gaia DR4: **917,583 of 917,588** (99.9995%).
  - 917,179 through their Gaia DR3 id and DR4's own DR3→DR4 table (`Dr3Neighbourhood`); 96% keep the same id.
  - 403 by position: mostly DR3 binaries that DR4 lists only as duplicate pairs, plus stars without a usable DR3 id.
  - 1 by hand, identified from its G and BP-RP (a blended pair).
  - 5 have no counterpart: the Vesta solar spectrum, Aldebaran, Arcturus, α Cen, and one spectrum with no
    source at its position ([docs/unmatched_stars.md](docs/unmatched_stars.md)).
- For every matched star, every row of **41 Gaia DR4 tables** was extracted (3.4 GB of Parquet): astrometry,
  photometry, RVs, astrophysical parameters and abundances, binaries, variability.
  [docs/dr4_tables.md](docs/dr4_tables.md) explains each table, what it is useful for and where to read more.
  Five more were extracted but not shipped (`gaia_source_with_rv`, a copy of part of `gaia_source`, and four with
  ≤ 57 GALAH rows); every row of the small ones is listed in [docs/dropped_tables.md](docs/dropped_tables.md).
- A **blend search**: every DR4 source within 5" of each star, with a `possible_blend` flag (31,523 stars,
  3.4%) and a blends table with both stars' photometry and astrometry, for spectral disentangling later.

**Start here**
| file (`data/output/`) | one row per |
|---|---|
| `galah_dr4_gaia_dr4_match.parquet` (or `.fits`) | GALAH spectrum: `sobject_id` → `gaiadr4_source_id`, how it was matched, quality flags |
| `tables/<table>.parquet` | row of that Gaia table; join on `sobject_id` |
| `galah_dr4_gaia_dr4_neighbours.parquet` | GALAH spectrum: neighbour counts, `possible_blend` |
| `galah_dr4_gaia_dr4_blends.parquet` | (GALAH star, DR4 neighbour within 5") pair |
| `galah_dr4_gaia_dr4_table_counts.parquet` | GALAH spectrum: rows in each table |
| `galah_dr4_gaia_dr4_dynamics_binarity.parquet` | GALAH spectrum: 6D phase-space inputs + binarity indicators (below) |

**Dynamics + binarity table** (`scripts/dynamics_binarity.py`; 917,588 rows x 107 columns, every GALAH spectrum;
units and descriptions shown in TOPCAT):
- Astrometry (ra, dec, parallax, pm, errors, all 10 correlations; epoch J2017.5) and RV, plus `ruwe`, IPD and
  RV-variability statistics (`rv_chisq_pvalue`, `rv_amplitude_robust`, `rv_uwe`, `fraction_double_lined`, ...).
  Gaps filled: 9,855 known-issue stars take parallax/pm from their adopted orbit, 391 counterparts outside
  `gaia_source` from `all_source_astrometry`; 19,289 RVs from `all_source_rvs`. `astrometry_source` / `rv_source` say which.
- Binarity: one-row summary of the NSS orbit (period, e, K1, K2, gamma; choice rule in `config/xmatch.yaml`
  `dynamics`), acceleration / non-linear RV / RVS-orbit / eclipsing membership, `nss_m1`/`nss_m2`, resolved and
  optical pairs, blend flag, and `binary_evidence` (which Gaia binary products flag the star; 217,036 stars have
  at least one). No thresholds are applied to raw values such as RUWE: choose your own.

**`tables/gaia_source` has one row per GALAH spectrum (917,588)**, so a join on `sobject_id` matches every star.
`row_origin` says where a row comes from: `gaia_source` (ESA's row, 917,192); `all_source: DR4 duplicate pair`
(391 counterparts that ESA's gaia_source does not contain, mostly DR3 binaries / close pairs: astrometry, RUWE and
IPD diagnostics from the preferred entry, photometry and RV from the duplicate entry, other columns blank;
`dr4_duplicate_source_id`, `photometry_source_id`); `no DR4 counterpart` (5 blank rows). Other tables keep only
stars that have rows in them: join those with "All from 1".

**Be aware of**
1. **9,855 stars have no parallax or proper motion in `gaia_source`** (DR4 known issue for two binary
   solution types). Take them from `tables/nss_two_body_orbit.parquet`, row with `adopted_in_gaia_source`.
2. **RUWE is null for ~155k stars** whose astrometry comes from a binary or source-environment solution.
   Don't use `ruwe` alone as a quality cut.
3. **391 counterparts are not in ESA's `gaia_source`** (DR4 duplicate pairs, likely binaries): our `gaia_source`
   file fills them from `all_source` (`row_origin`), and they are flagged `dr4_duplicate_pair` in the dynamics table.
   190 more counterparts come from the source-environment lists. `match_method`, `dr4_in_gaia_source` and
   `dr4_astrometry_origin` in the match table say which.
4. **Some tables have several rows per star** (binary solutions, classifiers, pairs). Flags pick one where
   that makes sense (`adopted_in_gaia_source`, `is_primary`); see [docs/dr4_tables.md](docs/dr4_tables.md#rows-per-star).
5. **Blends.** `possible_blend` uses thresholds we chose (≥10% of the star's flux within 3"), not a paper's.
   Spurious DR4 sources are excluded. A few very close "neighbours" may be undetected duplicates of the star
   itself ([reports/multiplicity/README.md](reports/multiplicity/README.md)).
6. **Gaia ids exceed float64 precision.** Read Parquet keeping int64 (pandas `types_mapper`, or
   `galah_dr4x.common.read_parquet_pd`); a plain `to_pandas()` on an id column with nulls silently rounds ids.
7. Read the [DR4 known issues](https://www.cosmos.esa.int/web/gaia/dr4-known-issues) before using any table.

**Reports**: crossmatch validation [reports/xmatch/README.md](reports/xmatch/README.md); table summary
[reports/tables/summary.md](reports/tables/summary.md); multiple stars [reports/multiplicity/README.md](reports/multiplicity/README.md);
run log [docs/STATUS.md](docs/STATUS.md).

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
| `tables/<table>.parquet` | for each of 41 Gaia DR4 tables, every row for the matched stars: `sobject_id`, `gaiadr4_source_id`, `galah_role`, then the table's columns unchanged |
| `galah_dr4_gaia_dr4_table_counts.parquet` | rows per star in each table (`n_<table>`) |
| `galah_dr4_gaia_dr4_neighbours.parquet` | per star: DR4 neighbours within 2/3/5", flux ratios, nearest/brightest neighbour, `possible_blend` |
| `galah_dr4_gaia_dr4_blends.parquet` | one row per (GALAH star, DR4 neighbour within 5"): both stars' G, BP-RP, parallax, pm; separation, PA, flux ratio; DR4 pair-table membership. For spectral disentangling |

Every file has a `.json` sidecar (selection, rules, counts, git commit, Slurm job).
Table summary: `reports/tables/summary.md`. Crossmatch report and figures: `reports/xmatch/README.md`.

**FITS copies** of every product (for TOPCAT etc.; 6.9 GB) are in `$SCRATCH/galah_gaia_dr4/output_fits/`
(`scripts/tables_to_fits.py`; each file read back and compared column by column with the Parquet). They carry
the Gaia units (`TUNIT`) and descriptions (`TCOMM`); integer nulls are `TNULL` (dtype minimum), float nulls NaN,
booleans with nulls become int16 0/1 with null -1, variable-length lists become FITS variable-length arrays,
and `nss_two_body_orbit.original_solution_types` (a list of strings) is joined with `;`. The FITS copies live
only on $SCRATCH (purged after 90 days unused) and can be rebuilt with `slurm/fits_copies.sh`.

**TOPCAT** opens both the Parquet and the FITS files. The Parquet tables carry the Gaia VOTable header (units,
UCDs, descriptions), extended with our added columns; the mirror's header for `nss_acceleration_astro` was
invalid XML (`<Fg>` in a description) and is escaped in our copy.

Download (from your own computer):
`rsync -avP <sunetid>@dtn.sherlock.stanford.edu:/home/users/mm104/galah_gaia_dr4_output/ ./galah_gaia_dr4_output/` (Parquet, not purged)
`rsync -avP <sunetid>@dtn.sherlock.stanford.edu:/scratch/users/mm104/galah_gaia_dr4/output_fits/ ./galah_gaia_dr4_fits/` (FITS)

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
  (`dr4_astrometry_origin`). `tables/gaia_source.parquet` adds rows for the duplicate pairs (filled from
  all_source) and blank rows for unmatched spectra; `row_origin` marks them (`scripts/gaia_source_fill.py`).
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
