# The GALAH stars without a Gaia DR4 counterpart

The first full crossmatch (2026-12-03) left 10 of 917,588 GALAH DR4 spectra unmatched. This note
explains what each one is, which could be recovered, and how. Four were recovered by the pipeline and
one (`06450285+0039450`) was identified by its G and BP-RP and is matched by hand (`match_method =
"manual"`), with a blend flag. Since 2026-12-05 Aldebaran and Arcturus are matched to their DR4
`bright_source_astrometry` entries (`match_method = "bright_source"`): **3 remain unmatched**, each with a vetted
reason in `match_note` / `star_note` (config `position_match.star_notes`).

Evidence: `reports/xmatch/unmatched_neighbours.md` (`scripts/diagnose_unmatched.py`: every DR4
source within 5" of the DR3 and GALAH positions) and `reports/xmatch/unmatched_colour_check.md`
(`scripts/unmatched_colour_check.py`: G and BP-RP of nearby DR3 and DR4 sources against the values
in the GALAH input file).

## Summary

| sobject_id | 2MASS id | what it is | Gaia DR4 | status |
|---|---|---|---|---|
| 210115002201239 | `VESTA` | solar reference spectrum (sunlight reflected by the asteroid Vesta), ra = dec = 0 | none | unmatched (by design) |
| 141102003801353 | 04355524+1630331 | Aldebaran (α Tau, G ≈ 0) | 3313069967485704576 in `bright_source_astrometry` only | **matched** (`bright_source`, position only) |
| 150210005801171 | 14153968+1910558 | Arcturus (α Boo) | 1233966596884553472 in `bright_source_astrometry` only | **matched** (`bright_source`, position only) |
| 140708001701306 | 14393592-6050069 | α Centauri | not in DR4 | unmatched |
| 140117002101371 | 06450285+0039450 | wrong DR3 id; a 2.45" common-proper-motion pair near the fibre | **3125604523445696896** | **matched by hand** (`manual`), flagged `possible_blend` |
| 140117002101037 | `Checked_No_2MASS` | same wrong DR3 id as above; nothing within 10" in DR4; SNR 2.5 (sky) | none | unmatched (`no_source_at_position`) |
| 210420000101353 | 12253408-6329518 | wrong GALAH position (April-2021 field), DR4 duplicate pair | 6053739674866973568 | **recovered** |
| 210420003801233 | 15540376-2541434 | same | 6235630783894699648 | **recovered** |
| 210421006401283 | 16034744-2217190 | same | 6243281082724052480 | **recovered** |
| 210421008001236 | 16354909-3839010 | same | 6017606767842381824 | **recovered** |

## The very bright stars: Vesta, Aldebaran, Arcturus, α Centauri

GALAH observed a handful of benchmark stars and a solar spectrum. None has a Gaia DR3 id in the input.

- **VESTA** is the solar reference spectrum. It has no position (ra = dec = 0), so there is nothing to
  match.
- **Aldebaran** and **Arcturus** are too bright for the regular Gaia processing (V ≈ 0–1). They
  are not in `gaia_source` or `all_source`, but DR4 publishes them in the small
  `bright_source_astrometry` table (49 sources), with a position only: no parallax, no proper motion,
  and `matched_source_id = 0`. The bright-source entry is 4.0" from Aldebaran's 2MASS position and
  39.9" from Arcturus's. Both offsets are just the stars' own proper motion over 2000 → 2017.5, which
  cannot be corrected because DR4 gives no proper motion: Arcturus moves 2.3"/yr, so 17.5 yr × 2.3"/yr ≈ 40".
  These are confident identifications. Since 2026-12-05 they are in the match table with `match_method =
  "bright_source"` and `match_note` `bright_source_position_only`; `tables/bright_source_astrometry.parquet` and the
  `gaia_source` rows (`row_origin = bright_source_astrometry`) carry the position. There is no parallax, proper motion
  or photometry in DR4 for them.
- **α Centauri** is not in DR4 at all (the nearest bright-source entry is degrees away).

## 06450285+0039450 (sobject_id 140117002101371): Gaia DR3/DR4 3125604523445696896 (manual match)

The input file gives this star the DR3 id 4762794963745841536, but that source is 63° away
(ra 79.77, dec −58.83). The spectrum `Checked_No_2MASS` (140117002101037), in the same field,
has the **same** DR3 id, so the id is an assignment error in the GALAH catalogue for that field. With the
id unusable, the position fallback found nothing within its 2" radius. The nearest DR4 sources are 2.10"
and 2.13" away.

The G and BP-RP colour settle which star it is. The input file's photometry (G = 13.967, BP-RP = 0.925)
does not belong to the wrong DR3 id (that source has G = 14.026). It equals, to 1 mmag, the DR3
photometry of **3125604523445696896**, one of the two sources near the 2MASS position. So GALAH's own
catalogue took its photometry from that star. In DR4 the same source_id has G = 13.984 and BP-RP = 0.940,
offsets of −0.016 and −0.015 mag from the file, exactly the median offsets for the whole matched sample.
The other source, 3125604592165173888, is 0.82 mag fainter in G (ΔG = −0.84 against the file), so it is
ruled out.

| DR3 = DR4 source_id | sep from 2MASS | DR3 G | DR3 BP-RP | DR4 G | DR4 BP-RP | parallax (DR3) | pm (DR3) | RUWE |
|---|---|---|---|---|---|---|---|---|
| 3125604523445696896 | 2.10" | 13.967 | 0.925 | 13.984 | 0.940 | 1.009 ± 0.017 | (0.86, −2.57) | 0.96 |
| 3125604592165173888 | 2.13" | 14.790 | 0.945 | 14.806 | 0.964 | 1.117 ± 0.045 | (0.79, −2.42) | 1.93 |

The two stars are 2.45" apart, with proper motions equal to within 0.17 mas/yr and parallaxes equal
to within 2.2σ: probably a physical pair (about 2,400 au apart at about 1 kpc). Both lie about 2.1" south
of the GALAH position, and a 2dF fibre is 2" across. The spectrum may therefore contain light from both
stars; the companion would add up to about a third of the flux, so the stellar parameters may be
affected. It is matched to **3125604523445696896** as a manual identification (`config/xmatch.yaml`,
`position_match.manual`; match-table columns `match_method = "manual"` and `manual_reason`). The blend
shows in `galah_dr4_gaia_dr4_neighbours.parquet` (`possible_blend`) and the pair is in
`galah_dr4_gaia_dr4_blends.parquet`, with both stars' photometry and astrometry, for later spectral
disentangling.

## Checked_No_2MASS (sobject_id 140117002101037)

This spectrum carries the same wrong DR3 id as the star above. Its file photometry (G = 20.55) belongs
to no source near its position: there is nothing within 5" in DR3 or DR4. It is probably a fibre on
empty sky or a mis-assigned target. No counterpart.

## The four April-2021 stars (recovered)

The 25 April-2021 fields have wrong positions in the input file (`docs/galah_input_checks.md`), so
these stars are matched by their DR3 ids. For these four the DR4 `Dr3Neighbourhood` table has no
candidate. That is the same situation as the other ~386 "no candidate" stars, which are DR3 binaries or close
pairs: in DR4 each is a duplicate pair in `all_source` (a preferred entry plus a loser flagged by
quality_flag bit 3), and neither entry is in `gaia_source`. For the 386 the position fallback recovered
them; for these four it could not run because their GALAH positions are wrong.

The fix (commit c74d725, `config/xmatch.yaml: position_match.dr3_position_when_position_bad`): for
position_bad stars with a valid DR3 id and no neighbourhood candidate, run the position fallback at the
**DR3 position (J2016.0)** instead. Each star then finds its DR4 duplicate pair at < 0.01". The match
points to the preferred entry, and the loser is recorded in `dr4_duplicate_loser_source_id`. Match-table
column `pos_centre = "dr3"` marks them.

The colour check confirms all four. In each case the file's G and BP-RP equal the DR3 photometry of the
GALAH DR3 id exactly, and the DR4 duplicate-loser entry, which carries the photometry (the preferred entry
has none), differs by ΔG −0.02 to −0.04 and ΔBP-RP −0.002 to −0.017. Those are the sample-wide offsets.

## Field 140117 (2026-12-05)

All spectra of field 140117 carry the same placeholder DR3 id (4762794963745841536), so they are matched by position.
`06222631+0431234` (140117002601219) is matched to the only DR4 source at its 2MASS position (0.09"; G 21.47,
no astrometry). The GALAH file's G = 20.02 / BP-RP = 2.05 are those of DR4 3125489727561580416, 4.8" away; Ks = 12.98
implies a very red object, and GALAH has no results for it (SNR 3). `star_note` code `galah_photometry_from_neighbour`.
