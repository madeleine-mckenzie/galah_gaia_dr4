# GALAH DR3 × Gaia DR4

The same crossmatch as GALAH DR4 × Gaia DR4 (README), run on the GALAH DR3 catalogue
(`GALAH_DR3_main_allstar_v2.fits`, 588,571 spectra) with `XMATCH_CONFIG=config/xmatch_dr3.yaml`.
Products are in `data/output_dr3/` (Parquet) and `data/output_fits_dr3/` (FITS), all prefixed `galah_dr3_gaia_dr4_`.
Run: `bash slurm/production_dr3.sh` (needs a clean commit; builds the input, then the same chain as GALAH DR4).

There is no GALAH validation table and no allstar-style publication catalogue for DR3; the match table, corrections,
dynamics/binarity, neighbours, blends, table counts and the Gaia DR4 tables (`tables/`) are produced as for DR4.

## Result

| | spectra |
|---|---:|
| matched | 587,844 |
| matched_with_caveat | 725 |
| unmatched (both vetted: α Cen, solar spectrum) | 2 |
| low_confidence | 683 |

| match_method | spectra |
|---|---:|
| dr3_neighbourhood | 588,079 |
| position | 337 |
| dr4_duplicate_pair | 125 |
| close_pair_brighter | 25 |
| bright_source | 3 |
| none | 2 |

`scripts/final_checks.py`: 93/93 checks pass. This includes an exact-id check of the four GALAH DR4 link columns.

## What differs from the GALAH DR4 run

1. **Input** (`scripts/galah_dr3_input.py` -> `inputs/galah_dr3_allstar_ID_ONLY.fits`, with the source file's sha256
   in the sidecar). `tmass_id` = DR3 `star_id`; `gaiadr3_source_id` = DR3 `dr3_source_id` (Gaia eDR3 ids, identical to
   Gaia DR3 ids); `ra`, `dec` = `ra_dr2`, `dec_dr2`. GALAH DR3 has no G column: `phot_g_mean_mag` and `bp_rp` are the
   raw Gaia DR3 values of the DR3 id (KIPAC DR3 mirror), which is what GALAH DR4 quotes as well.
2. **Position epochs.** The 588,464 rows with a Gaia id have Gaia DR2 positions at J2015.5. The 107 rows without one
   have 2MASS positions at J2000. The input carries a per-row `pos_epoch`, and the position fallback and `match_sep`
   propagate Gaia DR4 positions to that epoch.
3. **Wide pre-selection for high proper motion.** The position-match search box is widened per star by
   `max_pm_mas_yr` × |epoch − 2016.0|, so stars moving several arcsec between epochs (β Hyi, η Boo, ...) are found.
   The same setting is now in `config/xmatch.yaml`.
4. **No GALAH G, so more low_confidence.** Position matches of stars without a Gaia DR3 id cannot be checked against
   a GALAH G magnitude; they are matched but flagged `low_confidence`.
5. **Vetted per-star notes** (config `star_notes`):
   - 140708001701306 (α Cen) is `not_in_gaia_dr4` and is excluded from the position fallback. The nearest source
     is an unrelated G = 19.6 star 0.83" away.
   - 150405000901378 is a solar (twilight) spectrum with no position.

   These are the only 2 unmatched rows.
6. **Bright-source matches** for Aldebaran, Arcturus and Procyon (config `bright_source`).

## Link to GALAH DR4

The match table has four extra columns linking every DR3 row to GALAH DR4:

- `galah_dr4_sobject_id` links by 2MASS id, or by Gaia DR3 id if that fails.
- `in_galah_dr4` says whether the star is in GALAH DR4.
- `gaiadr4_source_id_galah_dr4` is the counterpart from the GALAH DR4 crossmatch.
- `same_counterpart_as_galah_dr4` says whether the two crossmatches agree.

572,324 of the 588,571 DR3 spectra link to a GALAH DR4 star: all but 2 of them by 2MASS id. The other 16,247 are not in
GALAH DR4 (16,048 distinct stars). They come from whole observing nights that DR4 did not reprocess, not from
poor-quality spectra.

The two crossmatches agree on the Gaia DR4 counterpart for 572,273 of the 572,323 rows matched in both. In all 50
disagreements, GALAH DR3 and GALAH DR4 give the same 2MASS star *different Gaia DR3 ids*, and each crossmatch follows
its own release's id:

- 43 are id matches in both.
- 7 have no DR3 id in GALAH DR3. They are position-matched here and are `low_confidence`, because there is no G to
  check against.

Both choices are usually plausible (two Gaia stars inside one 2MASS source). Where it matters, prefer the GALAH DR4
assignment (`gaiadr4_source_id_galah_dr4`): GALAH DR4 updated these ids, and its G agrees with Gaia DR4 within
0.3 mag for 48 of the 50.

A `sobject_id` match between the two releases finds only 526,208 of the 588,571 DR3 rows. DR4 re-reduced the
observations and allstar keeps one spectrum per star. Use `galah_dr4_sobject_id` rather than `sobject_id` to join the
two releases.

<!-- schema:start -->
## Table schema

Generated from the files by `scripts/schema_doc.py`; every column of every product is in [schema_dr3.md](schema_dr3.md).

| product (`data/output_dr3/`) | rows | columns | content |
|---|---|---|---|
| [`galah_dr3_gaia_dr4_match`](schema_dr3.md#galah_dr3_gaia_dr4_match) | 588,571 | 52 | Match table: one row per GALAH DR3 spectrum (588,571; GALAH_DR3_main_allstar_v2) |
| [`galah_dr3_gaia_dr4_match_corrections`](schema_dr3.md#galah_dr3_gaia_dr4_match_corrections) | 349 | 31 | Corrections table: one row per id match examined after the DR3-id match (DR4 G fainter than GALAH G by > 0.3 mag) |
| [`galah_dr3_gaia_dr4_dynamics_binarity`](schema_dr3.md#galah_dr3_gaia_dr4_dynamics_binarity) | 588,571 | 115 | GALAH DR3 x Gaia DR4: one row per GALAH spectrum with 6D phase-space inputs and binarity indicators (galah_gaia_dr4 scripts/dynamics_binarity.py). Epoch J2017.5. |
| [`galah_dr3_gaia_dr4_neighbours`](schema_dr3.md#galah_dr3_gaia_dr4_neighbours) | 588,571 | 18 | Neighbours summary: one row per GALAH spectrum (null for unmatched or targets not in all_source) |
| [`galah_dr3_gaia_dr4_blends`](schema_dr3.md#galah_dr3_gaia_dr4_blends) | 261,295 | 34 | Blends: one row per (GALAH star, DR4 neighbour within 5 arcsec) |
| [`galah_dr3_gaia_dr4_table_counts`](schema_dr3.md#galah_dr3_gaia_dr4_table_counts) | 588,571 | 42 | Counts: one row per GALAH spectrum, rows in each extracted Gaia DR4 table |

### `galah_dr3_gaia_dr4_match` (588,571 rows)

| column | type | description |
|---|---|---|
| `sobject_id` | int64 | GALAH DR3 spectrum identifier (allstar); primary key |
| `tmass_id` | string | 2MASS designation (GALAH DR3 star_id; blank for 4 spectra) |
| `gaiadr3_source_id` | int64 | Gaia DR3 source_id (GALAH DR3 dr3_source_id, Gaia eDR3 = DR3 ids; null for 107 spectra) |
| `gaiadr4_source_id` | int64 | Gaia DR4 source_id of the counterpart (null if unmatched). bright_source matches point to bright_source_astrometry |
| `match_status` | string | matched / matched_with_caveat (match_note has a caveat code) / unmatched (match_note and star_note give the reason) |
| `match_note` | string | Semicolon-separated codes explaining the match (definitions: README and sidecar match_note_codes); for unmatched stars the reason |
| `match_flags` | int32 | The match_note codes as a bitmask, e.g. (match_flags & 4) != 0 for close_pair_brighter. Fixed bits: 0 low_confidence, 1 gaiadr4_shared, 2 close_pair_brighter, 3 close_pair_equal, 4 fainter_no_alternative, 5 bright_source_position_only, 6 manual, 7 per_star_note, 8 gaiadr4_duplicate_pair, 9 photometry_on_duplicate_entry, 10 not_in_gaia_source, 11 position_match, 12 galah_position_wrong, 13 galah_dr3_id_wrong, 15 unmatched (bits 0-7 are caveats) |
| `star_note` | string | Free text per star, '<code>: <text> (<evidence>)' joined with ' \| ': hand-vetted notes (config/xmatch.yaml star_notes), manual and bright_source evidence, the pipeline reason for unmatched stars, wrong GALAH positions / DR3 ids; null otherwise |
| `match_method` | string | How the counterpart was found: dr3_neighbourhood (DR3 id via ESA's Dr3Neighbourhood), dr4_duplicate_pair (preferred entry of a DR4 duplicate pair at the DR3 position), close_pair_brighter (brighter component of a close pair DR3 did not resolve), position (nearest source within 2 arcsec), manual (by hand), bright_source (bright_source_astrometry), none |
| `correction` | string | Change made after the DR3-id match (null otherwise): dr4_duplicate_pair_rematch, g_from_duplicate_loser, close_pair_brighter; every examined star is in galah_dr3_gaia_dr4_match_corrections |
| `low_confidence` | bool | Match flagged: id match not probable_match with \|dmag\| > 0.3 or distance > 100 mas; position/manual match with \|G_GALAH - G_DR4\| > 0.3; corrected rows: best G off by > 0.3 or > 100 mas from DR3 (close_pair_brighter: G only) |
| `ra` | float64 | GALAH DR3 ra_dr2 [deg]: Gaia DR2 position at J2015.5 for spectra with a Gaia id, 2MASS position (J2000) for the 107 without (epoch: see match_sep_arcsec) |
| `dec` | float64 | GALAH DR3 dec_dr2 [deg]: Gaia DR2 position at J2015.5 for spectra with a Gaia id, 2MASS position (J2000) for the 107 without |
| `phot_g_mean_mag_gaia_dr3` | float64 | Raw Gaia DR3 G of gaiadr3_source_id from the Gaia DR3 archive (GALAH DR3 has no G column) [mag] |
| `bp_rp_gaia_dr3` | float64 | Raw Gaia DR3 BP-RP of gaiadr3_source_id from the Gaia DR3 archive [mag] |
| `id_pos_sep_arcmin` | float64 | Distance from GALAH ra/dec to the centre of the DR3 id's level-12 HEALPix cell (source_id >> 35) [arcmin]; > 5 = the id and the position disagree |
| `name_vs_pos_arcsec` | float64 | Position encoded in the 2MASS designation (J2000, truncated) vs GALAH ra/dec [arcsec] |
| `name_vs_id_arcmin` | float64 | Position encoded in the 2MASS designation vs the DR3 id's HEALPix cell centre [arcmin] |
| `position_bad_tmass` | bool | The 2MASS designation shows GALAH's ra/dec is wrong for this single star: the designation sits on the DR3 id (> 60 arcsec from ra/dec), or on the id-matched DR4 star while ra/dec are > 10 arcsec away; id kept |
| `position_bad` | bool | GALAH ra/dec judged wrong (position_bad_tmass); false for every GALAH DR3 spectrum (the GALAH DR4 2021 position issue postdates DR3) |
| `id_bad` | bool | GALAH DR3 id judged wrong (far from the GALAH and 2MASS positions, not position_bad); id not used |
| `n_candidates` | int64 | Number of Dr3Neighbourhood rows (DR4 candidates) for the DR3 id |
| `n_probable_candidates` | int64 | Of which flagged probable_match by ESA |
| `best_is_probable_match` | bool | Dr3Neighbourhood probable_match of the chosen candidate (null unless match_method = dr3_neighbourhood) |
| `match_angular_distance_mas` | float32 | Dr3Neighbourhood angular_distance of the chosen candidate [mas] (null unless dr3_neighbourhood) |
| `match_magnitude_difference` | float32 | Dr3Neighbourhood magnitude_difference of the chosen candidate [mag] (null unless dr3_neighbourhood) |
| `match_pm_propagation` | bool | Dr3Neighbourhood proper_motion_propagation of the chosen candidate (null unless dr3_neighbourhood) |
| `best_differs_from_nearest` | bool | The chosen candidate is not the nearest Dr3Neighbourhood candidate (null unless dr3_neighbourhood) |
| `id_candidate_dr4_source_id` | int64 | Best Dr3Neighbourhood candidate of the DR3 id, kept even when not used (id_bad rows, corrected rows) |
| `pos_centre` | string | Position match: centre used, galah (GALAH ra/dec at its epoch: J2015.5, or J2000 for the 107 spectra without a Gaia id) |
| `pos_n_within_radius` | float64 | Position match: DR4 sources within the radius |
| `pos_nearest_arcsec` | float64 | Position match: separation of the nearest source [arcsec] |
| `pos_second_arcsec` | float64 | Position match: separation of the second-nearest source [arcsec] |
| `pos_n_duplicate_losers` | float64 | Position match: DR4 duplication losers within the radius (skipped in favour of their preferred entry) |
| `ra_gaia_dr4` | float64 | Gaia DR4 ra of the counterpart (J2017.5) [deg]; use this, not ra, where position_bad |
| `dec_gaia_dr4` | float64 | Gaia DR4 dec of the counterpart (J2017.5) [deg] |
| `gaiadr4_in_gaia_source` | bool | Counterpart is in ESA's gaia_source (false: only in all_source / bright_source_astrometry) |
| `match_sep_arcsec` | float64 | GALAH ra/dec vs the counterpart moved with DR4 pm to the epoch of ra/dec (J2015.5 with a Gaia id, J2000 without) [arcsec] (bright_source: without pm, none published) |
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
| `galah_dr4_sobject_id` | int64 | sobject_id of the same star in GALAH DR4 allstar (linked by tmass_id = GALAH DR3 star_id, else by gaiadr3_source_id); null if the star is not in GALAH DR4. Not the same spectrum: DR4 re-reduced the observations and keeps one spectrum per star |
| `in_galah_dr4` | bool | True if the star is in GALAH DR4 allstar (galah_dr4_sobject_id not null) |
| `gaiadr4_source_id_galah_dr4` | int64 | gaiadr4_source_id that the GALAH DR4 x Gaia DR4 match table gives for galah_dr4_sobject_id; null if not in GALAH DR4 or unmatched there |
| `same_counterpart_as_galah_dr4` | bool | True if gaiadr4_source_id equals gaiadr4_source_id_galah_dr4; null unless both are matched |

<!-- schema:end -->
