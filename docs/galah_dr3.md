# GALAH DR3 × Gaia DR4

The same crossmatch as GALAH DR4 × Gaia DR4 (README), run on the GALAH DR3 catalogue
(`GALAH_DR3_main_allstar_v2.fits`, 588,571 spectra) with `XMATCH_CONFIG=config/xmatch_dr3.yaml`.
Products are in `data/output_dr3/` (Parquet) and `data/output_fits_dr3/` (FITS), all prefixed `galah_dr3_gaia_dr4_`.
Run: `bash slurm/production_dr3.sh` (needs a clean commit; builds the input, then the same chain as GALAH DR4).

There is no GALAH validation table and no allstar-style publication catalogue for DR3; the match table, corrections,
dynamics/binarity, neighbours, blends, table counts and the Gaia DR4 tables (`tables/`) are produced as for DR4.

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

16,048 GALAH DR3 stars are not in GALAH DR4. They come from whole observing nights that DR4 did not reprocess,
not from poor-quality spectra.

A `sobject_id` match between the two releases finds only 526,208 of the 588,571 DR3 rows. DR4 re-reduced the
observations and allstar keeps one spectrum per star. Use `galah_dr4_sobject_id` rather than `sobject_id` to join the
two releases.

<!-- schema:start -->
<!-- schema:end -->
