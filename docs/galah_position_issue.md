# Wrong `ra`/`dec` in 25 GALAH DR4 fields observed 2021-04-20/21

A note for the GALAH team. Written 2026-12-05 from the GALAH DR4 × Gaia DR4 crossmatch. Reproduce it with
`scripts/explore/check_followups.py` (section 3); its output is in `data/interim/xmatch/galah/followups_check.log`
and `followups_position_bad_{fields,rows}.csv`.

## Summary
- **Which rows:** all 7,407 spectra in the 25 fields observed on 2021-04-20 and 2021-04-21
  (`sobject_id` 21042000xxxxxxx and 21042100xxxxxxx), listed below.
- **What is wrong:** `ra`/`dec` in the GALAH DR4 allstar input are offset by **7.4′ to 13.4′** from the stars'
  true positions.
- **What is right:** `gaiadr3_source_id` and `tmass_id` are correct. For every one of the 7,407 rows, the Gaia DR3
  id leads to a DR4 source whose position agrees with the position encoded in the 2MASS designation. GALAH's own
  G matches that source.
- **Cause (inferred):** the offsets are a precession. GALAH's `ra`/`dec` equal the stars' J2000 positions
  precessed to **equinox J1984.0**, to a median **0.08″** (90th percentile 0.14″, maximum 0.82″). That is the
  precision of 2MASS positions.
  - J1984.0 is J2000.0 minus 16 years.
  - So the positions were probably precessed by the J2000.0 → J2016.0 interval in the wrong direction. J2016.0
    is the Gaia DR3 reference epoch. A likely mechanism is an epoch (J2016.0) passed to a routine that expects
    an equinox.
  - We have not seen the GALAH code, so this is an inference from the numbers alone.
- **Effect:** any match by position fails for these rows, as does any use of their `ra`/`dec` (sky plots, other
  crossmatches, extinction maps).
  - Within each field the offset is nearly a pure shift: scatter 0.002′–0.12′, and an affine fit leaves 0.06″–0.17″.
  - So it looks like a constant offset per field, but it is a sky rotation.

## Offsets per field
ΔRA·cosδ and ΔDec are GALAH `ra`/`dec` minus the Gaia DR4 position of the matched star, in arcmin. The epoch
difference between them, ≤ 17 yr × proper motion, is negligible here. The last column is the median residual after
precessing the DR4 position from J2000.0 to equinox J1984.0.

| field (sobject_id // 1000) | date | n | median RA, Dec (deg) | ΔRA·cosδ (′) | ΔDec (′) | offset median (′) | scatter (′, 1.48 MAD) | min–max (′) | residual after equinox fix (″) |
|---|---|---:|---|---:|---:|---:|---:|---|---:|
| 210420000101 | 2021-04-20 | 322 | 185.31, -63.92 | -5.82 | +5.32 | 7.89 | 0.117 | 7.72–8.09 | 0.04 |
| 210420000501 | 2021-04-20 | 312 | 185.58, -52.13 | -7.95 | +5.32 | 9.57 | 0.087 | 9.42–9.73 | 0.06 |
| 210420001001 | 2021-04-20 | 313 | 191.12, -59.35 | -7.15 | +5.25 | 8.87 | 0.099 | 8.69–9.03 | 0.05 |
| 210420001401 | 2021-04-20 | 266 | 216.29, -46.27 | -10.78 | +4.32 | 11.61 | 0.067 | 11.50–11.73 | 0.07 |
| 210420001801 | 2021-04-20 | 296 | 205.97, -44.78 | -10.38 | +4.81 | 11.44 | 0.078 | 11.31–11.56 | 0.07 |
| 210420002201 | 2021-04-20 | 311 | 227.97, -44.69 | -11.52 | +3.59 | 12.07 | 0.057 | 11.98–12.17 | 0.08 |
| 210420002601 | 2021-04-20 | 327 | 228.26, -34.27 | -12.40 | +3.57 | 12.91 | 0.036 | 12.85–12.97 | 0.09 |
| 210420003001 | 2021-04-20 | 300 | 231.41, -36.44 | -12.37 | +3.34 | 12.82 | 0.035 | 12.75–12.89 | 0.08 |
| 210420003401 | 2021-04-20 | 236 | 238.76, -23.65 | -13.10 | +2.78 | 13.39 | 0.006 | 13.38–13.40 | 0.11 |
| 210420003801 | 2021-04-20 | 272 | 239.19, -26.12 | -13.06 | +2.75 | 13.35 | 0.013 | 13.32–13.37 | 0.10 |
| 210420004201 | 2021-04-20 | 312 | 241.12, -37.85 | -12.58 | +2.59 | 12.84 | 0.038 | 12.78–12.91 | 0.08 |
| 210420004601 | 2021-04-20 | 236 | 243.00, -24.15 | -13.17 | +2.44 | 13.39 | 0.005 | 13.38–13.40 | 0.10 |
| 210421003201 | 2021-04-21 | 306 | 184.69, -55.87 | -7.25 | +5.33 | 9.00 | 0.102 | 8.83–9.17 | 0.05 |
| 210421003601 | 2021-04-21 | 327 | 181.93, -51.22 | -7.84 | +5.34 | 9.49 | 0.093 | 9.33–9.65 | 0.06 |
| 210421004001 | 2021-04-21 | 309 | 190.74, -68.50 | -5.43 | +5.25 | 7.56 | 0.116 | 7.36–7.74 | 0.04 |
| 210421004401 | 2021-04-21 | 280 | 197.50, -49.78 | -9.16 | +5.10 | 10.48 | 0.087 | 10.35–10.63 | 0.06 |
| 210421004801 | 2021-04-21 | 318 | 224.92, -40.86 | -11.76 | +3.79 | 12.36 | 0.053 | 12.27–12.45 | 0.08 |
| 210421005201 | 2021-04-21 | 323 | 229.74, -37.82 | -12.21 | +3.46 | 12.69 | 0.040 | 12.62–12.76 | 0.09 |
| 210421005601 | 2021-04-21 | 272 | 212.04, -39.22 | -11.32 | +4.54 | 12.19 | 0.056 | 12.09–12.28 | 0.08 |
| 210421006001 | 2021-04-21 | 355 | 234.88, -31.43 | -12.77 | +3.08 | 13.14 | 0.029 | 13.09–13.18 | 0.09 |
| 210421006401 | 2021-04-21 | 227 | 241.35, -22.96 | -13.15 | +2.57 | 13.40 | 0.005 | 13.39–13.41 | 0.11 |
| 210421006801 | 2021-04-21 | 252 | 241.78, -19.81 | -13.16 | +2.54 | 13.41 | 0.002 | 13.40–13.41 | 0.11 |
| 210421007201 | 2021-04-21 | 305 | 244.78, -22.30 | -13.21 | +2.29 | 13.41 | 0.002 | 13.40–13.41 | 0.10 |
| 210421007601 | 2021-04-21 | 311 | 245.14, -25.25 | -13.19 | +2.26 | 13.38 | 0.009 | 13.37–13.40 | 0.10 |
| 210421008001 | 2021-04-21 | 319 | 250.07, -39.25 | -12.70 | +1.83 | 12.83 | 0.038 | 12.77–12.90 | 0.09 |

Total: 7,407 spectra in 25 fields.

Our first input check (`docs/galah_input_checks.md`) quoted "~7.8′ per field". That was field 210420000101
only. The offset depends on where the field is on the sky, as precession predicts: largest (13.4′) near RA 240°,
Dec −20°.

## Other GALAH positions that disagree with the star (not part of the April-2021 issue)
- **Two single spectra in 2014**, `position_bad_tmass`. Their `ra`/`dec` are tens of degrees from both the DR3 id
  and the 2MASS designation, while the id and the designation agree with each other:
  - 140807002101174 (`17525257-4159476`)
  - 140807002501174 (`19324033-2801108`)
- **Five spectra 10″–30″ off**, below our flagging thresholds:
  - In each, GALAH's position differs from the 2MASS-designation position by the same amount as from the DR4
    star.
  - The id and designation are right; the `ra`/`dec` are off.

  | sobject_id | tmass_id | offset from DR4 star (″) |
  |---|---|---:|
  | 140820001801222 | 00214307-7202160 | 10.0 |
  | 140117001501328 | 06034615+0750174 | 12.4 |
  | 140117002601136 | 06230323+0340430 | 29.8 |
  | 140117002101041 | 06444333+0008104 | 10.1 |
  | 220420001601073 | 07491431-4622236 | 11.9 |
- **Field 140117:** its spectra also share one placeholder Gaia DR3 id (4762794963745841536). See
  `docs/unmatched_stars.md`.
- **Arcturus** (150210005801171) is 39″ from its DR4 `bright_source_astrometry` position. That is its proper
  motion (~2.3″/yr) over the epoch difference, not a position error.

## What the crossmatch does about it
- Rows in these fields are flagged `position_bad` in `galah_dr4_gaia_dr4_match`, and they are matched through
  their DR3 id only.
- **Never use GALAH `ra`/`dec` for `position_bad` rows.** Use the Gaia DR4 position instead:
  - `ra`/`dec` in `galah_dr4_gaia_dr4_dynamics_binarity`;
  - `dr4_ra`/`dr4_dec` in the match table;
  - `ra_gaia_dr4`/`dec_gaia_dr4` in the publication catalogue.
