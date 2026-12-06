# TL;DR: GALAH DR4 × Gaia DR4 crossmatch (production run, 2026-12-05, follow-ups on branch `followups-dup-best-values`)

> **Under review.** Items still to check: [../docs/REVIEW_TODO.md](../docs/REVIEW_TODO.md).

**Every one of the 917,588 GALAH DR4 spectra is matched to Gaia DR4 or has a vetted reason why not.**

| | spectra |
|---|---:|
| matched, no caveat (`match_status = matched`) | 915,784 |
| matched with a documented caveat (`matched_with_caveat`) | 1,801 |
| unmatched, each with a reason (`unmatched`) | 3 |

The 3 unmatched: the Vesta solar spectrum (no position), α Centauri (not in Gaia DR4), and one fibre with no
star within 10" (`Checked_No_2MASS`, SNR 2.5: sky). Every row carries `match_status`, machine-readable
`match_note` codes, and for hand-vetted stars a `star_note` with the evidence.

## How the stars were matched
| `match_method` | spectra | what |
|---|---:|---|
| `dr3_neighbourhood` | 916,706 | GALAH's Gaia DR3 id through ESA's DR3→DR4 table |
| `position` | 401 | no usable DR3 id or no DR3→DR4 candidate: nearest source within 2" (mostly DR4 duplicate pairs) |
| `close_pair_brighter` | 273 | DR3 saw one star where DR4 resolves two < 0.4" apart: linked to the component that gives most of the light |
| `dr4_duplicate_pair` | 202 | rematched: the old counterpart was a faint neighbour; the real star is a DR4 duplicate pair at the DR3 position |
| `bright_source` | 2 | Aldebaran, Arcturus: only in DR4 `bright_source_astrometry` (position only) |
| `manual` | 1 | identified by its G and BP-RP (`06450285+0039450`) |

## What changed in this release (fixes of 2026-12-05)
- **Faint-counterpart "plume" fixed.** Of 1,331 id matches whose DR4 G was > 0.3 mag fainter than GALAH's:
  - 202 were matched to a faint neighbour and are now matched to the correct DR4 duplicate pair.
  - 384 were right, but DR4 published the star twice and put its light on the other ("duplicate") entry.
  - 301 are 0.2–0.4" pairs unresolved by DR3 and by GALAH's 2" fibre: 273 now point to the brighter component
    (`close_pair_brighter`); 28 whose components differ by ≤ 0.1 mag keep the DR3 id's match (`close_pair_equal`).
    The other component is `gaiadr4_close_companion_source_id`.
  - 444 have no alternative source (`fainter_no_alternative`).
  - All 1,331 are listed in `galah_dr4_gaia_dr4_match_corrections`.
- **Invalid RVs no longer filled.** All 19,289 `radial_velocity_single` values previously copied into the dynamics
  table were flagged invalid by DR4 (GALAH disagrees by a median 24.5 km/s). Only valid ones are used now.
- **2MASS designations used as a third witness** when GALAH's position and DR3 id disagree. Two bright stars
  (G ≈ 6–7) had wrong GALAH positions, not wrong ids, and are now id-matched correctly. No DR4 source is shared by
  two GALAH spectra any more.
- **One best G, BP-RP and RV per star** (`g_gaia_dr4`, `bp_rp_gaia_dr4`, `radial_velocity_gaia_dr4`): for the
  977 stars DR4 published twice, taken from the brighter entry (which agrees with GALAH's G); ESA's own values kept as
  `raw_*` and in `tables/`. 893 stars take their RV from the duplicate entry (median |ΔRV| to GALAH 1.24 km/s for the 885 with a GALAH RV).
- **Wrong GALAH positions documented**: 7,414 spectra (`position_bad`, each with a `star_note`); the 25 April-2021
  fields are offset by a precession to equinox J1984.0 ([../docs/galah_position_issue.md](../docs/galah_position_issue.md)).
- **Columns**: `gaiadr4_` / `_gaia_dr4` names (no confusion with GALAH DR4), a `match_flags` bitmask of the
  `match_note` codes, internal diagnostics moved out of the published match table (48 columns).
- **Aldebaran and Arcturus matched** to their DR4 `bright_source_astrometry` entries.

## Independent validation against GALAH's own data
Product: `galah_dr4_gaia_dr4_galah_validation`, report: [validation/README.md](validation/README.md).
- **RV:** GALAH vs Gaia DR4 for 890,423 stars: median |ΔRV| 0.77 km/s.
  - Where Gaia DR3 also has an RV, all three agree for 782,881 stars.
  - Disagreements are binaries (GALAH multi-epoch variability, GALAH SB flags, DR4 binary products) or flagged
    GALAH spectra, not wrong matches. A wrong DR3 id was ruled out using the 2MASS positions and G−Ks colours.
- **Mismatch candidates:** stars where GALAH's own data and a match-side warning both point at a problem.
  297 before the fixes, 45 after. All 45 were among the 53 of the previous run, each examined in the Gaia DR4
  mirror; none is a wrong match. The other 8 were close pairs that dropped out once linked to the brighter component.
  - Most differ only in parallax, from DR3 astrometry (RUWE up to 44): DR4's two entries agree with each other,
    while GALAH's DR3 parallax is the outlier.
  - The rest already carry a caveat: large-amplitude variables (a long-period variable and two YSOs, G ranges
    3–6 mag in DR4's own variability tables), and one star whose GALAH photometry belongs to a neighbour.
- **Magnitude:** counterparts more than 1 mag fainter than GALAH's G (and fainter than G 16) went from 231 to 2,
  and both are explained by per-star notes.

## Products (`data/output/`; schema in [../docs/schema.md](../docs/schema.md))
- `galah_dr4_gaia_dr4_match`: one row per spectrum (48 columns).
- `galah_dr4_gaia_dr4_match_corrections`: the 1,331 examined stars.
- `galah_dr4_gaia_dr4_galah_validation`: per-star GALAH-vs-Gaia checks.
- `galah_dr4_gaia_dr4_dynamics_binarity`: astrometry + RV + binarity summary. 217,872 stars have at least one DR4
  binary product.
- `galah_dr4_gaia_dr4_neighbours` / `_blends`: 31,522 possible blends.
- `galah_dr4_allstar_gaiadr4`: GALAH's allstar catalogue with its Gaia DR3 values swapped for DR4 (publication catalogue).
- `tables/`: every row of 42 Gaia DR4 tables for the matched stars (3.4 GB). FITS copies of everything are in
  `$SCRATCH/galah_gaia_dr4/output_fits/`.

## Checks
- `scripts/final_checks.py`: 99/99 pass. These include:
  - one row per spectrum;
  - int64 ids;
  - counts consistent across tables;
  - corrections applied as recorded;
  - every unmatched star has a vetted reason;
  - all products from the same commit.
- Delivery runs only if every check passes.

## Caveats for users
- `matched_with_caveat` rows are our best identification with a stated doubt: read `match_note`.
- GALAH's `phot_g_mean_mag` / `bp_rp` / parallax are Gaia DR3 values. DR3 astrometry of binaries is often poor:
  - DR3 RUWE > 1.4 for 99% of the stars whose DR3 and DR4 parallaxes disagree.
  - DR3 RUWE does not prove binarity for blends.
- Never use GALAH `ra`/`dec` where `position_bad` is set; use `ra_gaia_dr4` / `dec_gaia_dr4`.
- For DR4 duplicate-entry stars ESA's own G is up to ~3 mag too faint: use `g_gaia_dr4`, not `raw_phot_g_mean_mag`.
- BP-RP does not validate close pairs, because both components fall in the same BP/RP window.
- Gaia DR4 known issues apply (e.g. 9,855 stars take parallax/pm from their binary orbit); see the README.
- GALAH does not analyse hot stars (Teff > 8000 K), so the GALAH-based checks are weaker there.
