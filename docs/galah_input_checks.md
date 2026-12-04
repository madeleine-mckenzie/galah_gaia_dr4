# GALAH input checks (step 2), 2026-12-03

File: `inputs/galah_dr4_allstar_ID_ONLY.fits` (52,315,200 bytes,
sha256 7586a8ae9e97e465e389b045037d9f13bd7d5f3e3617d003533857853bb35dbf).
Written by STILTS/TOPCAT (STIL 4.3-2) on 2026-12-03T23:30:29, HDU name "Joined".
Uploaded by the user from their laptop on 2026-12-03. Upstream provenance: TODO (user).

## Contents
917,588 rows, 7 columns: `sobject_id` (int64), `tmass_id` (17-char string), `gaiadr3_source_id`
(int64), `ra`, `dec` (float64; header says "Gaia DR3"), `phot_g_mean_mag`, `bp_rp` (float32).
No proper motions, parallax or epoch column.

- `sobject_id`: unique, no nulls.
- `gaiadr3_source_id`: 917,578 positive; 10 rows have id <= 0 (no DR3 id). One of those is
  `tmass_id = "VESTA"` (dec 0.0), the asteroid.
- `phot_g_mean_mag`: 12 null (the no-id rows plus 2), range 2.25 to 21.28, median 13.06; 36 stars
  have G < 6.
- `bp_rp`: 81 null.

## Ids that disagree with positions
Check: the level-12 HEALPix cell encoded in the DR3 source_id (source_id >> 35) against the cell
of (ra, dec). 905,203 of 917,578 agree; most disagreements are within 1 arcmin of a cell edge.
7,416 rows are more than 5 arcmin off:

1. **7,407 rows in ~28 fields from 2021-04-20/21** (sobject_id 21042000xxxxxxx and
   21042100xxxxxxx). Each field has one coherent offset of about 7.8 arcmin, with 0.3 arcmin
   scatter. For 25 stars in field 210420000101, the DR4 gaia_source row with the same id has G
   within 0.03 mag of the GALAH G. So **the ids are right and the ra/dec are wrong** in these fields:
   ra/dec there are not Gaia DR3 positions. Consequence: never position-match these rows with the
   input ra/dec.
2. **One DR3 id shared by 8 rows**: 4762794963745841536. Its HEALPix cell is at
   (79.77, -58.82), which matches only sobject_id 131216001101002 (dec -58.825). The other 7
   (fields 140117001101, 140117002101, 140117002601) are at unrelated positions: their id is wrong.
3. **2 single rows in 2014** (fields 140807002101, 140807002501) whose id points tens of degrees
   away: their id is wrong or their position is.

Total rows whose DR3 id should not be trusted: 7 + 2 = 9, plus the 10 with no id.

## The positions are not Gaia DR3 J2016.0 positions
Despite the FITS header ("Gaia DR3 Right ascension"), `ra`/`dec` behave like 2MASS positions:
- against the positions encoded in the 2MASS designations (`tmass_id`, truncated to 0.01 s / 0.1"):
  median offset 0.13", 90th pct 0.30", 99th pct 1.8" (917,581 parsable ids);
- against DR4 (J2017.5) for id-matched probable matches, the offsets scale with DR4 proper motion as if
  the epoch were ~2001.7 (RA 2001.80, Dec 2001.58; 200k-star sample). Assuming J2000.0 leaves a median
  residual of 65 mas (90th pct 216 mas), far above Gaia precision and typical of 2MASS.
Confirmed by the user (2026-12-03): GALAH positions come from 2MASS, not Gaia.
So: treat them as ~2MASS positions at epoch ~2000. The position fallback moves DR4 positions to J2000.0
and uses a 2" radius (config/xmatch.yaml). In the 25 bad fields the positions are also ~13' from the
2MASS designation positions, so there the positions (not the ids) are wrong.

Check scripts were run interactively (login node, light reads); see the session of 2026-12-03.
