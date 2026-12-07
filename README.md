# galah_gaia_dr4
Crossmatch of GALAH DR4 (allstar, 917,588 spectra) with Gaia DR4, and extraction of every Gaia DR4
table row for the matched stars. Runs on Sherlock against the KIPAC Gaia DR4 mirror on Oak.

## TL;DR

**Short version: [reports/TLDR.md](reports/TLDR.md).** **Status: under review**; open items in
[docs/REVIEW_TODO.md](docs/REVIEW_TODO.md).

**Naming.** Columns we add carry `gaiadr4` so they cannot be confused with GALAH DR4: ids and flags take a
`gaiadr4_` prefix (`gaiadr4_source_id`, `gaiadr4_duplicate_source_id`), measured quantities a `_gaia_dr4` /
`_gaia_dr3` suffix (`g_gaia_dr4`, `phot_g_mean_mag_gaia_dr3`). ESA's own tables in `tables/` keep ESA's names and values.

**What was done**
- Every GALAH DR4 spectrum is matched to Gaia DR4 or has a vetted reason why not: **917,585 of 917,588** matched.
  `match_status` (915,784 `matched`, 1,801 `matched_with_caveat`, 3 `unmatched`) and `match_note` codes on every row.
  - 916,706 through their Gaia DR3 id and DR4's own DR3→DR4 table (`Dr3Neighbourhood`); 884,072 of all matches keep the DR3 id.
  - 401 by position: mostly DR3 binaries that DR4 lists only as duplicate pairs, plus stars without a usable DR3 id.
  - 202 rematched to the DR4 duplicate pair at the DR3 position (they had been matched to a faint neighbour).
  - 273 close pairs (two DR4 sources < 0.4" apart that DR3 saw as one) relinked to the component that gives most of
    the light (`close_pair_brighter`); 28 pairs whose components differ by ≤ 0.1 mag keep the DR3 id's match.
  - 2 bright stars (Aldebaran, Arcturus) to DR4 `bright_source_astrometry`; 1 by hand from its G and BP-RP.
  - 3 have no counterpart: the Vesta solar spectrum, α Cen (not in DR4), and one fibre with no source at its
    position ([docs/unmatched_stars.md](docs/unmatched_stars.md)).
- **One best G, BP-RP and RV per star:** `g_gaia_dr4`, `bp_rp_gaia_dr4` (match and dynamics tables) and
  `radial_velocity_gaia_dr4` (dynamics). For 977 stars DR4 published the star twice and put the light on the other
  ("duplicate") entry; the best value takes it from there (`photometry_source_gaia_dr4`, `rv_source_gaia_dr4`).
  ESA's values are kept alongside (`raw_*` in the dynamics table, unchanged `tables/`).
- **Validated against GALAH's own data** (RVs per exposure, parallax, logg, magnitudes; [reports/validation/README.md](reports/validation/README.md)):
  median |ΔRV| GALAH − DR4 = 0.77 km/s for 890,228 stars; the 53 stars where GALAH and a match warning both point at
  a problem were each checked in the DR4 mirror and are explained (DR3 astrometry, close pairs, large-amplitude variables).
- For every matched star, every row of **42 Gaia DR4 tables** was extracted (3.4 GB of Parquet): astrometry,
  photometry, RVs, astrophysical parameters and abundances, binaries, variability.
  [docs/dr4_tables.md](docs/dr4_tables.md) explains each table, what it is useful for and where to read more.
  Five more were extracted but not shipped (`gaia_source_with_rv`, a copy of part of `gaia_source`, and four with
  ≤ 57 GALAH rows); every row of the small ones is listed in [docs/dropped_tables.md](docs/dropped_tables.md).
- A **blend search**: every DR4 source within 5" of each star, with a `possible_blend` flag (31,522 stars,
  3.4%) and a blends table with both stars' photometry and astrometry, for spectral disentangling later.

**Start here**
| file (`data/output/`) | one row per |
|---|---|
| `galah_dr4_gaia_dr4_match.parquet` (or `.fits`) | GALAH spectrum: `sobject_id` → `gaiadr4_source_id`, how it was matched (`match_status`, `match_note`, `match_flags`, `star_note`), best G and BP-RP |
| `tables/<table>.parquet` | row of that Gaia table; join on `sobject_id` |
| `galah_dr4_gaia_dr4_neighbours.parquet` | GALAH spectrum: neighbour counts, `possible_blend` |
| `galah_dr4_gaia_dr4_blends.parquet` | (GALAH star, DR4 neighbour within 5") pair |
| `galah_dr4_gaia_dr4_table_counts.parquet` | GALAH spectrum: rows in each table |
| `galah_dr4_gaia_dr4_dynamics_binarity.parquet` | GALAH spectrum: 6D phase-space inputs + binarity indicators (below) |
| `galah_dr4_gaia_dr4_match_corrections.parquet` | id match examined for a faint counterpart (1,331): category, old and new counterpart, evidence |
| `galah_dr4_gaia_dr4_galah_validation.parquet` | GALAH spectrum: GALAH-vs-Gaia checks (RV, parallax, logg vs M_G, magnitude) |
| `galah_dr4_allstar_gaiadr4.parquet` (or `.fits`) | GALAH allstar row: GALAH's catalogue unchanged, with its Gaia DR3 G, BP-RP, RUWE, parallax and RV swapped for the DR4 best values, plus the DR4 astrometry and binarity block (`scripts/publication_catalogue.py`) |

**Dynamics + binarity table** (`scripts/dynamics_binarity.py`; 917,588 rows x 115 columns, every GALAH spectrum;
units and descriptions shown in TOPCAT):
- Astrometry (ra, dec, parallax, pm, errors, all 10 correlations; epoch J2017.5) and RV, plus `ruwe`, IPD and
  RV-variability statistics (`rv_chisq_pvalue`, `rv_amplitude_robust`, `rv_uwe`, `fraction_double_lined`, ...).
  Gaps filled: 59,095 known-issue stars take parallax/pm from their NSS solution (9,855 from the adopted
  `nss_two_body_orbit` row, 49,240 from their JerkColour `nss_acceleration_astro` row), 595 counterparts outside
  `gaia_source` from `all_source_astrometry`; 893 RVs from the duplicate entry's valid `radial_velocity_single` (invalid values are never used). `astrometry_source` / `rv_source_gaia_dr4` say which.
  G, BP-RP and RV are the best values (`g_gaia_dr4`, `bp_rp_gaia_dr4`, `radial_velocity_gaia_dr4`; rules in the
  script docstring); `raw_phot_g_mean_mag`, `raw_bp_rp`, `raw_radial_velocity(_error)` are ESA's gaia_source values.
- Binarity: one-row summary of the NSS orbit (period, e, K1, K2, gamma; choice rule in `config/xmatch.yaml`
  `dynamics`), acceleration / non-linear RV / RVS-orbit / eclipsing membership, `nss_m1`/`nss_m2`, resolved and
  optical pairs, blend flag, and `binary_evidence` (which Gaia binary products flag the star; 217,872 stars have
  at least one). No thresholds are applied to raw values such as RUWE: choose your own.

**`tables/gaia_source` has one row per GALAH spectrum (917,588)**, so a join on `sobject_id` matches every star.
`row_origin` says where a row comes from: `gaia_source` (ESA's row, 916,988); `all_source: DR4 duplicate pair`
(595 counterparts that ESA's gaia_source does not contain, mostly DR3 binaries / close pairs: astrometry, RUWE and
IPD diagnostics from the preferred entry, photometry and RV from the duplicate entry, other columns blank;
`gaiadr4_duplicate_source_id`); `bright_source_astrometry` (Aldebaran, Arcturus: position only);
`no DR4 counterpart` (3 blank rows). Other tables keep only
stars that have rows in them: join those with "All from 1".

**Use `parallax_corrected` for distances.** Gaia DR4 parallaxes are biased by about −0.06 mas for GALAH stars
(ESA's `tentative_parallax_bias`, Lindegren et al. 2026; measured minus true, so subtract it). The dynamics table
has ESA's raw `parallax`, `tentative_parallax_bias` and `parallax_corrected = parallax − tentative_parallax_bias`;
the bias applies to NSS parallaxes too, and for SEAPipe solutions it is taken from `all_source_astrometry`
(6 crowded-field / SEAPipe stars have none). With it, DR4 − DR3 (both corrected) is −0.008 mas (median), flat within
±0.01 mas over G 9–17, BP−RP 0–3 and declination. ESA calls it tentative: less reliable for very red stars.

**Be aware of**
1. **59,095 stars have no parallax or proper motion in `gaia_source`** (DR4 known issue for binary solutions):
   9,855 two-body orbits (take the `tables/nss_two_body_orbit.parquet` row with `adopted_in_gaia_source`) and 49,240
   JerkColour accelerations (take the star's own `tables/nss_acceleration_astro.parquet` row). The dynamics table and
   the publication catalogue already do this (`astrometry_source`).
2. **RUWE is null for ~155k stars** whose astrometry comes from a binary or source-environment solution.
   Don't use `ruwe` alone as a quality cut.
3. **595 counterparts are not in ESA's `gaia_source`** (DR4 duplicate pairs, likely binaries): our `gaia_source`
   file fills them from `all_source` (`row_origin`); `gaiadr4_in_gaia_source` in the match table marks them.
   190 more counterparts come from the source-environment lists. `match_method` says how each was found.
4. **Some tables have several rows per star** (binary solutions, classifiers, pairs). Flags pick one where
   that makes sense (`adopted_in_gaia_source`, `is_primary`); see [docs/dr4_tables.md](docs/dr4_tables.md#rows-per-star).
5. **Blends.** `possible_blend` uses thresholds we chose (≥10% of the star's flux within 3"), not a paper's.
   Spurious DR4 sources are excluded. A few very close "neighbours" may be undetected duplicates of the star
   itself ([reports/multiplicity/README.md](reports/multiplicity/README.md)).
6. **Gaia ids exceed float64 precision.** Read Parquet keeping int64 (pandas `types_mapper`, or
   `galah_dr4x.common.read_parquet_pd`); a plain `to_pandas()` on an id column with nulls silently rounds ids.
7. **`match_note`.** `matched_with_caveat` rows are our best identification with a stated doubt (codes in
   [docs/schema.md](docs/schema.md) and the match table sidecar `match_note_codes`). `close_pair`: a second DR4
   source within ~0.4" that DR3 and GALAH's fibre do not resolve; the spectrum is the light of both.
8. **BP-RP does not validate close pairs** (both components fall in one BP/RP window), and **DR3 RUWE of a blend
   is not evidence of a binary**: a resolved neighbour inflates it too ([reports/xmatch/corrections.md](reports/xmatch/corrections.md)).
9. **DR4 duplicate entries (977 stars, `gaiadr4_duplicate_source_id`).** DR4 published these stars twice. ESA keeps
   the astrometry on the "preferred" entry but the light (G, BP/RP transits, often the RV) on the other one, so the
   preferred entry's own G is up to ~3 mag too faint or missing. `g_gaia_dr4` / `bp_rp_gaia_dr4` take the brighter
   of the two entries (an entry can lose flux to its twin but not gain it; for all 385 stars where both have G, the
   brighter agrees with GALAH's G). Compare against `raw_phot_g_mean_mag` to see ESA's value. 161 of these stars have
   DR4 astrometry that disagrees with DR3 beyond 3σ; 157 of them have DR3 RUWE > 1.4 (median 8), so DR3 is the
   likely poor one. They are listed in `reports/xmatch/dup384_astrometry_disagree_dr3.csv`.
10. **Close pairs (`close_pair_brighter`, `close_pair_equal` in `match_note`).** 301 GALAH stars are two DR4 sources
   < 0.4" apart that DR3 measured as one. Both are in GALAH's fibre. We link the star to the component that
   gives most of the light. If the two differ by ≤ 0.1 mag (28 stars) we keep the DR3 id's match. The other
   component is `gaiadr4_close_companion_source_id`.
11. **`possible_blend` vs close pairs.** `possible_blend` (neighbours.parquet, dynamics) is the general flag:
   any neighbour within 3" adding ≥ 10% of the star's light (31,522 stars). The close pairs are a small subset
   (299 of the 301 are `possible_blend`) where DR3 did not resolve the pair and the match itself had to choose.
12. **Never use GALAH `ra`/`dec` where `position_bad` is set.** 7,414 spectra have wrong GALAH positions: the 25
   April-2021 fields, offset by 7′–13′ by what looks like a precession to equinox J1984.0
   ([docs/galah_position_issue.md](docs/galah_position_issue.md)), plus 7 single stars. Use `ra_gaia_dr4` /
   `dec_gaia_dr4` (match table) or `ra` / `dec` in the dynamics table. `star_note` says what is wrong for each.
13. **GALAH allstar's `parallax` is zero-point corrected.** It is raw Gaia DR3 + a median 0.034 mas (5–95%: 0.009–0.044),
   consistent with the Lindegren et al. (2021) correction; GALAH's G, BP-RP and RUWE are raw DR3. The publication
   catalogue's `parallax` is therefore the corrected DR4 value (`parallax_corrected`), with ESA's raw value in
   `parallax_raw_gaia_dr4` and the bias in `tentative_parallax_bias`; the validation table compares corrected with corrected.
   Raw DR4 − raw DR3 parallax is −0.038 mas (median; G +0.017 mag, BP-RP +0.007 mag):
   [reports/validation/README.md](reports/validation/README.md#gaia-dr3-vs-gaia-dr4-g-bp-rp-ruwe-parallax).
14. **GALAH's G, BP-RP and parallax come from Gaia DR3 (parallax corrected, item 13).** Where DR3 and DR4 parallaxes disagree, DR3 is usually the poor one
   (DR3 RUWE > 1.4 for 99%). GALAH does not analyse hot stars (Teff > 8000 K).
15. **`match_flags`** is a bitmask of `match_note`'s codes (bit list in [docs/schema.md](docs/schema.md) and the
   match sidecar `match_flags_bits`), e.g. `(match_flags & 2**2) != 0` selects `close_pair_brighter`. `star_note`
   carries the per-star detail in words (`code: text`, several joined by ` | `).
16. Read the [DR4 known issues](https://www.cosmos.esa.int/web/gaia/dr4-known-issues) before using any table.

**Reports**: TL;DR [reports/TLDR.md](reports/TLDR.md); GALAH validation [reports/validation/README.md](reports/validation/README.md);
corrections [reports/xmatch/corrections.md](reports/xmatch/corrections.md); crossmatch validation [reports/xmatch/README.md](reports/xmatch/README.md); table summary
[reports/tables/summary.md](reports/tables/summary.md); multiple stars [reports/multiplicity/README.md](reports/multiplicity/README.md);
run log [docs/STATUS.md](docs/STATUS.md).

## GALAH DR3 × Gaia DR4

The same pipeline also runs on GALAH DR3 (588,571 spectra; branch `galah-dr3-xmatch`, `XMATCH_CONFIG=config/xmatch_dr3.yaml`).
Products are `galah_dr3_gaia_dr4_*` in `data/output_dr3/`, with columns linking every row to GALAH DR4. See
[docs/galah_dr3.md](docs/galah_dr3.md).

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
| `tables/<table>.parquet` | for each of 42 Gaia DR4 tables, every row for the matched stars: `sobject_id`, `gaiadr4_source_id`, `galah_role`, then the table's columns unchanged |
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
1. `scripts/xmatch_prep.py`: input checks (ids far from their position, fields with bad positions; the position in the
   2MASS designation arbitrates single rows where id and position disagree).
2. `scripts/xmatch_regions.py` (Slurm, 4 slices): full scan of DR4 `Dr3Neighbourhood` for the GALAH DR3 ids.
3. `scripts/xmatch_combine.py`: best candidate per star (probable_match, then angular distance, then
   magnitude difference); position fallback (nearest `all_source_astrometry` source within 2", DR4 positions
   moved to the GALAH epoch; DR3 position at J2016.0 for stars with a wrong GALAH position); DR4 duplicate
   losers (quality_flag bit 3) skipped and recorded; shared counterparts flagged, never dropped; manual and
   bright-source matches from `config/xmatch.yaml`.
   `scripts/xmatch_corrections.py`: id matches with a counterpart > 0.3 mag fainter than GALAH examined in the mirror
   (DR4 duplicate pairs, close pairs: relink to the brighter component), best G/BP-RP, corrections table,
   `match_status` / `match_note` / `match_flags` / `star_note`. The full internal table (all diagnostics) is
   `data/interim/xmatch/match_full.parquet`; the published match table drops the internal columns.
4. `scripts/tables_extract.py` (Slurm array) and `scripts/tables_assemble.py`: per-table extraction.
5. `scripts/tables_flags.py`: row-selection flags for one-to-many tables (below) and the counts table.
   `scripts/neighbours.py` (Slurm array) and `scripts/neighbours_assemble.py`: DR4 neighbours of every matched
   star (all_source, without spurious sources and duplication losers, plus unmatched source-environment
   components) and the blend flag.
6. Reports: `scripts/xmatch_report.py`, `scripts/investigate_no_candidate.py`, `scripts/diagnose_unmatched.py`.
7. GALAH validation (`slurm/validate.sbatch`): `scripts/galah_catalogues.py` (compact allstar/allspec, per-star
   allspec statistics), `scripts/validate_galah.py`, plots and reports; `scripts/final_checks.py` before delivery.

The whole chain from the region scans onward: `bash slurm/production.sh` (submits dependent jobs). `slurm/` holds
the job scripts; `docs/STATUS.md` the run log; `docs/schema.md` every column (`scripts/schema_doc.py`).

## Things to know when using the products
- **Blends.** `possible_blend` = DR4 neighbours within 3" add at least 10% of the star's G flux (thresholds in
  `config/xmatch.yaml`, chosen from the ~2" fibre and typical seeing, not from a paper). Spurious DR4 sources
  (`in_gaia_source = false` and `spurious_class > 0`, DR4 Content and Properties, App. B.2) are excluded.
  A few neighbours < 0.3" with the target's G and no astrometry may be unflagged duplicates of the target:
  check `nb_astrometric_params` / `nb_in_gaia_source` in the blends table.
- **One-to-many tables** keep all rows. Flags: `vari_classifier_result.is_primary` (the `Ovr` classifier row)
  and `nss_two_body_orbit.adopted_in_gaia_source` (the solution whose astrometry gaia_source uses).
- **Missing gaia_source astrometry (DR4 known issue):** for `JerkColour`, `OrbitalPoorlyConstrained` and
  `AstroSpectroSB2` solutions gaia_source has no parallax / proper motion (59,095 GALAH stars); take them from the
  star's JerkColour row of `nss_acceleration_astro` (49,240) or the `adopted_in_gaia_source` row of
  `nss_two_body_orbit` (9,855). https://www.cosmos.esa.int/web/gaia/dr4-known-issues
- **RUWE** is null in gaia_source when the astrometry comes from a non-single-star or source-environment
  solution (~155k matched stars): do not use `ruwe` alone as a quality cut.
- **Not every counterpart is in gaia_source or all_source.** 595 are DR4 duplicate pairs present only in
  all_source; 190 are source-environment / crowded-field sources present only in those tables
  (`astrometry_source` in the dynamics table). `tables/gaia_source.parquet` adds rows for the duplicate pairs (filled from
  all_source) and blank rows for unmatched spectra; `row_origin` marks them (`scripts/gaia_source_fill.py`).
- **Ids:** Gaia source_ids exceed float64 precision. Read Parquet with nullable Int64 (pandas
  `types_mapper`, or `galah_dr4x.common.read_parquet_pd`); `pyarrow.to_pandas()` on an id column with
  nulls silently rounds ids.
- **Unmatched and hand-matched stars** (Vesta, Aldebaran, Arcturus, α Cen, a blended pair, ...): `docs/unmatched_stars.md`; evidence in
  `reports/xmatch/unmatched_neighbours.md`, `reports/xmatch/unmatched_colour_check.md` and the
  crossmatch report.

<!-- schema:start -->
## Table schema

Generated from the files by `scripts/schema_doc.py`; every column of every product is in [docs/schema.md](docs/schema.md).

| product (`data/output/`) | rows | columns | content |
|---|---|---|---|
| [`galah_dr4_gaia_dr4_match`](docs/schema.md#galah_dr4_gaia_dr4_match) | 917,588 | 48 | Match table: one row per GALAH DR4 spectrum (917,588) |
| [`galah_dr4_gaia_dr4_match_corrections`](docs/schema.md#galah_dr4_gaia_dr4_match_corrections) | 1,331 | 31 | Corrections table: one row per id match examined after the DR3-id match (DR4 G fainter than GALAH G by > 0.3 mag) |
| [`galah_dr4_gaia_dr4_galah_validation`](docs/schema.md#galah_dr4_gaia_dr4_galah_validation) | 917,588 | 85 | GALAH validation: one row per GALAH spectrum; independent checks of the match against GALAH DR4 allstar/allspec (scripts/validate_galah.py; thresholds in config/galah_validation.yaml) |
| [`galah_dr4_gaia_dr4_dynamics_binarity`](docs/schema.md#galah_dr4_gaia_dr4_dynamics_binarity) | 917,588 | 115 | GALAH DR4 x Gaia DR4: one row per GALAH spectrum with 6D phase-space inputs and binarity indicators (galah_gaia_dr4 scripts/dynamics_binarity.py). Epoch J2017.5. |
| [`galah_dr4_gaia_dr4_neighbours`](docs/schema.md#galah_dr4_gaia_dr4_neighbours) | 917,588 | 18 | Neighbours summary: one row per GALAH spectrum (null for unmatched or targets not in all_source) |
| [`galah_dr4_gaia_dr4_blends`](docs/schema.md#galah_dr4_gaia_dr4_blends) | 620,243 | 34 | Blends: one row per (GALAH star, DR4 neighbour within 5 arcsec) |
| [`galah_dr4_gaia_dr4_table_counts`](docs/schema.md#galah_dr4_gaia_dr4_table_counts) | 917,588 | 43 | Counts: one row per GALAH spectrum, rows in each extracted Gaia DR4 table |
| [`galah_dr4_allstar_gaiadr4`](docs/schema.md#galah_dr4_allstar_gaiadr4) | 917,588 | 284 | GALAH DR4 allstar (240705) with Gaia DR4: Gaia DR3 values (G, BP-RP, RUWE, parallax, RV) replaced by those of the Gaia DR4 counterpart, plus Gaia DR4 astrometry, RV statistics and non-single-star information. Match details: galah_dr4_gaia_dr4_match. Full Gaia DR4 tables: tables/. |

### `galah_dr4_gaia_dr4_match` (917,588 rows)

| column | type | description |
|---|---|---|
| `sobject_id` | int64 | GALAH DR4 spectrum identifier (allstar); primary key |
| `tmass_id` | string | 2MASS designation from the GALAH allstar file ('VESTA' / 'Checked_No_2MASS' for the two non-2MASS spectra) |
| `gaiadr3_source_id` | int64 | Gaia DR3 source_id from the GALAH allstar file (null if none) |
| `gaiadr4_source_id` | int64 | Gaia DR4 source_id of the counterpart (null if unmatched). bright_source matches point to bright_source_astrometry |
| `match_status` | string | matched / matched_with_caveat (match_note has a caveat code) / unmatched (match_note and star_note give the reason) |
| `match_note` | string | Semicolon-separated codes explaining the match (definitions: README and sidecar match_note_codes); for unmatched stars the reason |
| `match_flags` | int32 | The match_note codes as a bitmask, e.g. (match_flags & 4) != 0 for close_pair_brighter. Fixed bits: 0 low_confidence, 1 gaiadr4_shared, 2 close_pair_brighter, 3 close_pair_equal, 4 fainter_no_alternative, 5 bright_source_position_only, 6 manual, 7 per_star_note, 8 gaiadr4_duplicate_pair, 9 photometry_on_duplicate_entry, 10 not_in_gaia_source, 11 position_match, 12 galah_position_wrong, 13 galah_dr3_id_wrong, 15 unmatched (bits 0-7 are caveats) |
| `star_note` | string | Free text per star, '<code>: <text> (<evidence>)' joined with ' \| ': hand-vetted notes (config/xmatch.yaml star_notes), manual and bright_source evidence, the pipeline reason for unmatched stars, wrong GALAH positions / DR3 ids; null otherwise |
| `match_method` | string | How the counterpart was found: dr3_neighbourhood (DR3 id via ESA's Dr3Neighbourhood), dr4_duplicate_pair (preferred entry of a DR4 duplicate pair at the DR3 position), close_pair_brighter (brighter component of a close pair DR3 did not resolve), position (nearest source within 2 arcsec), manual (by hand), bright_source (bright_source_astrometry), none |
| `correction` | string | Change made after the DR3-id match (null otherwise): dr4_duplicate_pair_rematch, g_from_duplicate_loser, close_pair_brighter; every examined star is in galah_dr4_gaia_dr4_match_corrections |
| `low_confidence` | bool | Match flagged: id match not probable_match with \|dmag\| > 0.3 or distance > 100 mas; position/manual match with \|G_GALAH - G_DR4\| > 0.3; corrected rows: best G off by > 0.3 or > 100 mas from DR3 (close_pair_brighter: G only) |
| `ra` | float64 | GALAH allstar ra [deg]; 2MASS positions (epoch ~2000), not Gaia DR3 J2016.0. Wrong where position_bad: use ra_gaia_dr4 |
| `dec` | float64 | GALAH allstar dec [deg]; 2MASS positions (epoch ~2000). Wrong where position_bad: use dec_gaia_dr4 |
| `phot_g_mean_mag_gaia_dr3` | float64 | Gaia DR3 G from the GALAH allstar file [mag] |
| `bp_rp_gaia_dr3` | float64 | Gaia DR3 BP-RP from the GALAH allstar file [mag] |
| `id_pos_sep_arcmin` | float64 | Distance from GALAH ra/dec to the centre of the DR3 id's level-12 HEALPix cell (source_id >> 35) [arcmin]; > 5 = the id and the position disagree |
| `name_vs_pos_arcsec` | float64 | Position encoded in the 2MASS designation (J2000, truncated) vs GALAH ra/dec [arcsec] |
| `name_vs_id_arcmin` | float64 | Position encoded in the 2MASS designation vs the DR3 id's HEALPix cell centre [arcmin] |
| `position_bad_tmass` | bool | The 2MASS designation shows GALAH's ra/dec is wrong for this single star: the designation sits on the DR3 id (> 60 arcsec from ra/dec), or on the id-matched DR4 star while ra/dec are > 10 arcsec away; id kept |
| `position_bad` | bool | GALAH ra/dec judged wrong (25 fields of 2021-04-20/21 where >= 80% of rows disagree with their ids, or position_bad_tmass); never use ra/dec for these rows (docs/galah_position_issue.md) |
| `id_bad` | bool | GALAH DR3 id judged wrong (far from the GALAH and 2MASS positions, not position_bad); id not used |
| `n_candidates` | int64 | Number of Dr3Neighbourhood rows (DR4 candidates) for the DR3 id |
| `n_probable_candidates` | int64 | Of which flagged probable_match by ESA |
| `best_is_probable_match` | bool | Dr3Neighbourhood probable_match of the chosen candidate (null unless match_method = dr3_neighbourhood) |
| `match_angular_distance_mas` | float32 | Dr3Neighbourhood angular_distance of the chosen candidate [mas] (null unless dr3_neighbourhood) |
| `match_magnitude_difference` | float32 | Dr3Neighbourhood magnitude_difference of the chosen candidate [mag] (null unless dr3_neighbourhood) |
| `match_pm_propagation` | bool | Dr3Neighbourhood proper_motion_propagation of the chosen candidate (null unless dr3_neighbourhood) |
| `best_differs_from_nearest` | bool | The chosen candidate is not the nearest Dr3Neighbourhood candidate (null unless dr3_neighbourhood) |
| `id_candidate_dr4_source_id` | int64 | Best Dr3Neighbourhood candidate of the DR3 id, kept even when not used (id_bad rows, corrected rows) |
| `pos_centre` | string | Position match: centre used, galah (GALAH ra/dec, epoch 2000) or dr3 (DR3 position, J2016.0, for position_bad stars) |
| `pos_n_within_radius` | float64 | Position match: DR4 sources within the radius |
| `pos_nearest_arcsec` | float64 | Position match: separation of the nearest source [arcsec] |
| `pos_second_arcsec` | float64 | Position match: separation of the second-nearest source [arcsec] |
| `pos_n_duplicate_losers` | float64 | Position match: DR4 duplication losers within the radius (skipped in favour of their preferred entry) |
| `ra_gaia_dr4` | float64 | Gaia DR4 ra of the counterpart (J2017.5) [deg]; use this, not ra, where position_bad |
| `dec_gaia_dr4` | float64 | Gaia DR4 dec of the counterpart (J2017.5) [deg] |
| `gaiadr4_in_gaia_source` | bool | Counterpart is in ESA's gaia_source (false: only in all_source / bright_source_astrometry) |
| `match_sep_arcsec` | float64 | GALAH ra/dec vs the counterpart moved to epoch 2000 with DR4 pm [arcsec] (bright_source: without pm, none published) |
| `same_id_as_dr3` | bool | gaiadr4_source_id == gaiadr3_source_id |
| `gaiadr4_duplicate_source_id` | int64 | DR4 published this star twice: the other ('duplicate', quality_flag bit 3) entry, whose astrometric_duplicate_source_id is gaiadr4_source_id |
| `gaiadr4_n_galah` | int64 | Number of GALAH spectra matched to this Gaia DR4 source (> 1: match_note gaiadr4_shared) |
| `gaiadr4_close_companion_source_id` | int64 | Close pairs (match_note close_pair_brighter / close_pair_equal): the other DR4 component, 0.2-0.4 arcsec away, whose light is also in the GALAH fibre |
| `close_pair_choice` | string | Close pairs: brighter (linked to the component brighter by > 0.1 mag in DR4 G, which dominates the light) or equal_within_noise (within 0.1 mag: the component at the DR3 position kept) |
| `close_pair_dg` | float64 | Close pairs: G(companion) - G(counterpart), Gaia DR4 [mag]; > 0.1 for brighter, -0.1..0 for equal_within_noise |
| `close_pair_sep_arcsec` | float64 | Close pairs: separation of the two DR4 components [arcsec] |
| `g_gaia_dr4` | float64 | Best Gaia DR4 G of the star [mag]: ESA's gaia_source G of the counterpart, or, when DR4 published the star twice, the brighter entry's all_source G (photometry_source_gaia_dr4). Plot against phot_g_mean_mag_gaia_dr3 |
| `bp_rp_gaia_dr4` | float64 | Best Gaia DR4 BP-RP of the star [mag], from the same entry as g_gaia_dr4 |
| `photometry_source_gaia_dr4` | string | Where g_gaia_dr4 / bp_rp_gaia_dr4 come from: gaia_source (counterpart's ESA row), duplicate_entry (gaiadr4_duplicate_source_id, the brighter entry), all_source (counterpart not in gaia_source); null if no DR4 photometry |

<!-- schema:end -->

## Layout
- `config/`, `scripts/`, `src/galah_dr4x/` (mirror readers, helpers), `slurm/`, `env/`, `docs/`, `reports/`
- `data/` (not in git): symlink to $SCRATCH/galah_gaia_dr4 (`raw/`, `interim/`, `output/`). $SCRATCH is
  purged after 90 days without modification: it must never hold the only copy of the final products.
