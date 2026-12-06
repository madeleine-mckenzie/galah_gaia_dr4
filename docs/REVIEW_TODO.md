# Open items before the publication release (2026-12-05)

The products in `data/output/` come from the production run of 2026-12-05 (commit 1da965a/073702d; final checks 85/85).
They are **under review**: the items below are decided-but-not-yet-applied, need checking, or need a decision.
Ticked items are done.

## Decided, to apply in the next (single) rerun
- [x] **301 close pairs** (`match_note` `close_pair`): link the spectrum to the **brighter DR4 component** (the one that
      dominates the fibre's light) instead of the component at the DR3 position. The other stays in
      `dr4_close_companion_source_id`.
      - Evidence (`scripts/explore/explore_bright_neighbour.py`, `check_close_pairs.py`, `check_close_pair_transits.py`): separation 0.17–0.37";
        brightness difference 0–0.84 mag (median 0.48); the fainter component gives 32–50% of the light.
      - They are bound pairs, not projections: ~2 chance alignments expected over all 301, 266 are in DR4
        `nss_resolved_pair`, and 79% have pm differences < 2 mas/yr.
      - For the 28 pairs within 0.1 mag, "brighter" is within the noise.
      - **Done (branch `followups-dup-best-values`):** 273 relinked (`match_method` `close_pair_brighter`), 28 within
        `corrections.close_pair_min_dg` = 0.1 mag kept (`close_pair_equal`). Transit counts show two real stars
        that DR3 measured as one (C 258 + B 262 G transits ≈ the 636 of a single star).
- [x] **Publication catalogue** `galah_dr4_allstar_gaiadr4` (`scripts/publication_catalogue.py`): add it to the chain
      (after `dynamics_binarity`), to `final_checks.py` (the checks in `scripts/explore/check_publication.py`),
      to `config/schema.yaml` / `docs/schema.md`, to the FITS copies and to the delivery.
      - It is built and verified by hand: 917,588 x 285, and the 177 unchanged GALAH columns are bit-identical to
        allstar.
      - It contains no match diagnostics; the match table with `match_status` is the companion table.
      - **Done:** built in `slurm/validate.sbatch` (Parquet + its own FITS copy), checked in `final_checks.py`
        (`check_publication`) and again on the FITS copy in `slurm/fits_copies.sh`; in `docs/schema.md`.
- [x] **README / TLDR caveat on DR4 duplicate entries (384 stars, correction `g_from_duplicate_loser`).** Gaia DR4
      published each of these stars twice, at the same position.
      - ESA's preferred entry (the one in `gaia_source`, our `gaiadr4_source_id`) has photometry from a median 33 G
        transits and is biased ~0.7 mag faint. The duplicate entry has 470 transits and agrees with GALAH/DR3 G to
        0.02 mag.
      - The publication catalogue takes G / BP-RP from the duplicate entry (`photometry_source_id_gaia_dr4`). Where
        the counterpart has no RV, it also takes the duplicate entry's valid `radial_velocity_single` (224 stars,
        `rv_source`).
      - The user accepted this on condition that it is stated explicitly.
      - **Done:** README "Be aware of" item 9; best values `g_gaia_dr4` / `bp_rp_gaia_dr4` / `radial_velocity_gaia_dr4`
        now cover all 977 stars with a duplicate entry (rule: the brighter entry; the transit-count rule failed for 63).
- [x] **Match table naming:** rename the GALAH-input photometry `phot_g_mean_mag` / `bp_rp` (Gaia DR3) to
      `dr3_phot_g_mean_mag` / `dr3_bp_rp`, and add `dr4_star_phot_g_mean_mag` / `dr4_star_bp_rp`: the DR4 photometry
      representing the star (the duplicate entry's for the 384). The user found the unprefixed DR3 pair misleading.
      - **Done, with the names the user approved:** `phot_g_mean_mag_gaia_dr3` / `bp_rp_gaia_dr3`, `g_gaia_dr4` /
        `bp_rp_gaia_dr4`; ids and flags `gaiadr4_*`. Internal diagnostics moved to `data/interim/xmatch/match_full.parquet`;
        `match_flags` bitmask and enriched `star_note` added.
- [x] `final_checks`: the publication catalogue's swapped columns (G, BP-RP, RUWE, parallax, RV) must equal the DR4
      values and must not equal GALAH's DR3 values, in both the Parquet and the FITS copy. On 2026-12-05 a FITS-writer
      bug copied GALAH's DR3 values into the same-named columns; it was caught by hand and fixed.
- [ ] Publication catalogue descriptions: GALAH columns carry GALAH's own text and FITS column definitions, unchanged.
      Notes formerly appended to them go to the README caveats: `ra`/`dec` are 2MASS-epoch positions; `logg`, `mass`,
      `age`, `lbol` and `r_*` were computed by GALAH with Gaia DR3 inputs.
- [ ] Precision: full precision for testing now; **float32** for the publication catalogue later (user).

## To check
- [ ] **ESA guidance on duplicate entries.** We found no ESA statement on whose photometry to use; check the DR4
      photometry documentation and the known-issues page. ESA's own `gaia_source` rows for these 384 carry the poor
      photometry: possibly worth reporting to ESA.
- [ ] **Which GALAH allstar quantities were computed from Gaia DR3 inputs.** We assumed `logg`, `e_logg`, `mass`,
      `age`, `lbol`, `r_med`, `r_lo`, `r_hi` (parallax-based distance and luminosity; Buder et al. 2024), and the
      publication catalogue labels them so. Also check `bc_ks`, `a_ks` and `ebv`. They are kept as GALAH published
      them, not recomputed with DR4.
- [x] **Dynamics table vs publication catalogue for the 384 duplicate-entry stars.**
      - The dynamics table keeps ESA's `gaia_source` G and RV for the counterpart; the publication catalogue uses the
        duplicate entry's.
      - Decide whether the dynamics table should follow (consistency), or say so in its description.
      - **Done:** the dynamics table now carries the best values (`*_gaia_dr4`) plus ESA's (`raw_*`); the publication
        catalogue takes the same best values.
- [ ] **161 duplicate-entry stars whose DR4 astrometry disagrees with DR3 beyond 3σ**
      (`reports/xmatch/dup384_astrometry_disagree_dr3.csv`). Kept as matched (user, 2026-12-05): 157 have DR3
      RUWE > 1.4 (median 8.1), and even ordinary same-id matches agree with DR3 within 3σ only 51% of the time at
      DR3 RUWE < 1.4. Worth a look: the **4** with DR3 RUWE ≤ 1.4, and the **5** where the duplicate entry's
      astrometry agrees with DR3 but the preferred entry's does not (`agree3_L_vs_DR3` = 1 in the CSV).
- [ ] 1 position match with no DR4 photometry at all (160724003501344, `23140010-7837293`, low_confidence): fine to
      leave?
- [ ] Cite the 2MASS designation convention (J2000, truncated) used for the 2MASS arbitration
      (`scripts/check_tmass_positions.py`, `common.tmass_name_pos`): currently justified from the data only.
- [ ] Thresholds that are our choices, not a paper's: `low_confidence` (0.3 mag, 100 mas), corrections
      (`examine_min_dg` 0.3, `rematch_min_dg` 0.753), blend flag (10% within 3"), GALAH validation thresholds
      (`config/galah_validation.yaml`).
- [ ] Per-star notes (`config/xmatch.yaml` `position_match.star_notes`, 8 stars) and the 2 bright-source matches:
      read the evidence text.
- [ ] User's review of the FITS files (`output_fits/galah_dr4_gaia_dr4_dynamics_binarity.fits`,
      `galah_dr4_allstar_gaiadr4.fits`) for inconsistencies: findings go here.

- [ ] **Parallax zero point.** GALAH allstar `parallax` = raw DR3 + 0.034 mas (median; Lindegren et al. 2021
      correction, presumably: check the GALAH DR4 paper). Raw DR4 − raw DR3 = −0.038 mas (robust sigma 0.027),
      a shift of ~2 combined sigma for typical GALAH stars (`reports/validation/dr3_vs_dr4.csv`). Decide:
      (a) say so in the publication catalogue description of `parallax` (DR4, uncorrected) / README; (b) whether to
      offer a DR4 zero-point-corrected parallax once ESA publishes a DR4 recipe (check the DR4 astrometry docs).
      Also: `plx_bad` in the GALAH validation compares GALAH's corrected parallax with raw DR4.
- [ ] G(DR4) − G(DR3) = +0.017 mag and BP-RP +0.007 mag (robust sigma 0.003 / 0.0015): a calibration difference
      between the releases, not noise; mention when comparing to GALAH quantities derived from DR3 photometry.

## Housekeeping
- [x] FITS copy of `galah_dr4_gaia_dr4_galah_validation` failed: the FITS job hit its 16 GB memory limit on it and
      was cancelled after 85 min (2026-12-05); every other FITS copy completed. Give `slurm/fits_copies.sh` more memory
      (the publication catalogue converted in 3 min with 24 GB). **Done:** the real cause was `spec_sobject_ids` (up to 3,295 chars) built as numpy unicode (12 GB); now bytes, 2 min.
- [ ] Long-term home for the release: Oak project folder (path from the user). `$HOME` is at 11.3 / 15 GB;
      `$SCRATCH` is purged after 90 days.
- [ ] After the rerun: regenerate `docs/schema.md` (`scripts/schema_doc.py`), refresh `reports/TLDR.md` numbers,
      update `docs/STATUS.md`, deliver and run `final_checks`, rebuild the FITS copies.
- [x] Scratch cleanup of test outputs and the superseded backup `prev_match_bb4f1d4` (2026-12-05, by the user).

## Where to look when reviewing
- `reports/TLDR.md`: one-page summary.
- `reports/validation/README.md`, `mismatch_candidates.csv`, `binaries.md`: GALAH-based checks.
- `reports/xmatch/corrections.md`: the plume fix, before/after.
- `reports/multiplicity/rv_fill.md`: invalid RV fill.
- `docs/unmatched_stars.md`: the 3 unmatched stars, the bright stars, field 140117.
- `docs/schema.md`: every column.
- `scripts/final_checks.py`: what is checked automatically.
- `config/xmatch.yaml`: every rule and threshold, with comments.
