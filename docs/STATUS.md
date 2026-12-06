# Status (2026-12-05, follow-up release on branch followups-dup-best-values)

Read `/etc/agents/AGENTS.md` (and the topic files it names) at the start of every session on Sherlock,
including after resuming from a summary.

## State: production run complete, checked and delivered (2026-12-05, commit c8fc105)
- Summary for users: `reports/TLDR.md`. Every column: `docs/schema.md` (and README "Table schema").
- Goal (user): publish on the GALAH webpage as the updated catalogue; every star matched or with a vetted reason.
  User signs off alone.
- Match: 917,585 of 917,588 (916,706 Dr3Neighbourhood, 401 position, 273 close_pair_brighter, 202
  dr4_duplicate_pair, 2 bright_source, 1 manual); 3 unmatched with vetted reasons (Vesta, α Cen, Checked_No_2MASS).
  `match_status`: 915,784 matched, 1,801 matched_with_caveat, 3 unmatched. No shared counterparts.
- Corrections (`xmatch_corrections.py`): 1,331 examined: 202 rematched, 384 photometry on the duplicate entry,
  273 close pairs relinked to the brighter component + 28 kept (≤ 0.1 mag), 444 no alternative.
- Best values: `g_gaia_dr4` / `bp_rp_gaia_dr4` (977 from the duplicate entry), `radial_velocity_gaia_dr4`
  (893,355 gaia_source + 893 duplicate entry). `position_bad` 7,414.
- GALAH validation: 45 mismatch candidates (all among the 53 examined before; 8 close pairs dropped out).
- `scripts/final_checks.py`: **99/99 passed** (deliver job 54872699). Products copied to `~/galah_gaia_dr4_output/`;
  FITS copies of all 8 products + 42 tables in `$SCRATCH/galah_gaia_dr4/output_fits/` (13 GB; fits job 54872700,
  validation table redone in 54902981 after the bytes fix in `tables_to_fits.py`; publication FITS check 5/5 PASS).
- Publication catalogue `galah_dr4_allstar_gaiadr4` (917,588 x 284) now built by `validate.sbatch`.
- 42 DR4 tables in `tables/`; 31,522 `possible_blend` stars.
- Backup of the pre-fix products: `data/interim/xmatch/prev_match_b951ac1/`. Test output of this session:
  `$SCRATCH/galah_gaia_dr4/test_out` (symlinks into output/tables; delete when convenient, user's call).

## Pipeline (order; all job scripts in slurm/)
Everything after the region scans: `bash slurm/production.sh` (login node; submits the chain below with afterok
dependencies and --kill-on-invalid-dep; commit first). ~1.5 h end to end.
1. `xmatch_regions.sbatch` (Dr3Neighbourhood scan; only if the DR3 ids change) → `combine_corrections.sbatch`
   (xmatch_prep, xmatch_combine, xmatch_corrections; ~6 min)
2. `tables_extract.sbatch` (array 0-59, ~13 min each) → `tables_assemble.sbatch`
3. `neighbours.sbatch` (array 0-19, < 3 min each; needs only the match table)
4. `finalize.sbatch` (flags, neighbours/blends, reports) → `validate.sbatch` (GALAH validation, published table,
   reports) → `deliver.sbatch` (final checks, copy to ~) → `fits_copies.sh`
   Then `python scripts/schema_doc.py` (docs/schema.md + README schema) and commit.
5. `multiplicity_report.py` (dev, ~2 min)
If only a few stars change, rerun only the extraction tasks whose regions hold them (see the region→task
mapping in tables_extract.py: task = index of region in the sorted union of labels, mod n_tasks).

## Possible next steps (none requested yet)
- Long-term home: products are in $HOME (not purged) and $SCRATCH; an Oak project folder would be better
  for sharing ($OAK/data/gaia is a read-only mirror; ask the user for a path).
- `data/interim/` (5.9 GB on $SCRATCH) holds intermediate files and backups of earlier match tables
  (`data/interim/xmatch/prev_match_bb4f1d4/`); can be deleted once the user is happy, or left to purge.
- Not extracted but in the mirror: epoch photometry, RVS/XP spectra (docs/dr4_tables.md, "Not included").
- Blend thresholds (config `neighbours`) are our choice; the user may want to tune them for the
  disentangling work.
- CLAUDE.md "Goals" section is still a TODO for the user.

## Done (history)
00. 2026-12-05 follow-ups (branch `followups-dup-best-values`, user brief after PR #1):
   - Diagnosis (`scripts/explore/check_followups.py`, log in `data/interim/xmatch/galah/followups_check.log`):
     the 384 duplicate-entry stars' DR4 astrometry vs DR3 and vs the duplicate entry; the duplicate entry carries
     BP/RP for 383 and a valid single RV for 327.
   - Close pairs: 273 relinked to the brighter component (`close_pair_brighter`), 28 within 0.1 mag kept
     (`close_pair_equal`); transit counts show two real stars (`scripts/explore/check_close_pair_transits.py`).
   - Best values: `g_gaia_dr4` / `bp_rp_gaia_dr4` (match + dynamics; brighter entry of a duplicate pair, 977 stars),
     `radial_velocity_gaia_dr4` (dynamics); ESA's values as `raw_*`. `tables/` unchanged.
   - GALAH positions: 5 more stars (10-30") `position_bad`; April-2021 offsets explained as precession to equinox
     J1984.0 (`docs/galah_position_issue.md`, for the GALAH team).
   - Columns: `gaiadr4_` / `_gaia_dr4` naming, `match_flags` bitmask, enriched `star_note`; internal diagnostics in
     `data/interim/xmatch/match_full.parquet`. Publication catalogue added to the chain and checked.
0. 2026-12-05 fixes (user brief): faint-counterpart plume (DR4 duplicate pairs at the DR3 position), invalid RV
   fill, possible_blend nulls (SEA components), README notes on BP-RP and DR3 RUWE for blends; GALAH allstar/allspec
   validation; 2MASS-designation arbitration (2 G~6-7 stars had wrong GALAH positions); bright_source matches;
   match_status / match_note / star_note; close pairs (0.2-0.4", unresolved by DR3 and the fibre) kept at the
   DR3-position component with dr4_close_companion_source_id.
1. Mirror inventory: 50 DR4 tables used (`docs/mirror_inventory.json`); the external best-neighbour tables
   and the `nss_*_supp` tables are not in the mirror.
2. GALAH input checks (`docs/galah_input_checks.md`). Input: `galah_dr4_allstar_240705.fits` from the GALAH
   website, columns selected by the user in TOPCAT. ra/dec are 2MASS positions (epoch ~2000); 25 April-2021
   fields have wrong positions (ids fine).
3. Crossmatch (Dr3Neighbourhood, then position fallback; DR4 duplicate losers skipped). 390 DR3 ids without
   a neighbourhood candidate are DR3 binaries/close pairs that DR4 lists only as duplicate pairs in all_source.
4. Step 4 extraction (46 tables with GALAH rows, 3 empty). 190 counterparts exist only in
   gaia_source_environment / crowded_field_source (not a bug: separate DR4 source lists).
5. Step 4c flags. nss_two_body_orbit adopted solution derived from the data (exact equality of astrometry);
   9,855 stars hit the DR4 known issue (no gaia_source parallax/pm for OrbitalPoorlyConstrained /
   AstroSpectroSB2).
6. Unmatched stars investigated: 4 April-2021 stars recovered at their DR3 position (`pos_centre = dr3`);
   06450285+0039450 identified by its G and BP-RP (user's idea) → manual match 3125604523445696896
   (probably blended with a 2.45" companion); Aldebaran/Arcturus only in bright_source_astrometry
   (position only); α Cen not in DR4; Vesta = solar spectrum.
7. Neighbour search and blends: spurious DR4 sources excluded (in_gaia_source = false and
   spurious_class > 0, DR4 Content and Properties App. B.2); duplication losers excluded; SEA components
   that coincide with an all_source neighbour dropped.

## Gotchas learned
- pandas turns a list of ints with None (or a concat with an all-None frame) into float64: Gaia ids get rounded.
  Build id columns from Python ints (object dtype) or Arrow directly; gaia_source_fill.py asserts this.
- The mirror's Parquet files carry an `IVOA.VOTable-Parquet.content` header that TOPCAT indexes by column
  position: any added column needs a FIELD (`common.fix_votable_meta`). pandas/pyarrow ignore it, so only a
  header check catches this. The mirror's nss_acceleration_astro header is invalid XML (`<Fg>`).
- On the DTN a relative rsync path starts in $SCRATCH, not $HOME: give absolute paths.
- Astropy masks NaN when reading FITS (use `mask_invalid=False` to compare); Arrow `equals()` treats NaN != NaN.
- `pyarrow .to_pandas()` turns int64 columns that contain nulls into float64, which rounds Gaia ids.
  Use `galah_dr4x.common.read_parquet_pd` or `types_mapper`. Building a DataFrame from dicts that have
  gaps does the same. The combine step asserts that ids are intact.
- Sherlock's git is 1.8.3, which has no `git -C`.
- Slurm MaxRSS sits at about 16.76 GB on `dev` jobs whatever they do; it seems to count file cache.
- Dr3Neighbourhood.angular_distance is in mas.
- A DataFrame column named `eq` (or any DataFrame method name) is shadowed by the method under attribute
  access: use `df["col"]`.
- Sidecars record `git dirty`: don't edit tracked files while a job that writes outputs is running;
  commit first. Untracked new files don't count.
- `tables_assemble.py` rewrites `reports/tables/summary.md`; `tables_flags.py` appends its own section, so
  don't hand-edit that file.
- Small jobs (combine, reports, diagnostics) fit on `dev` via `srun` (no sbatch on dev); arrays go to
  kipac,hns.
- Nullable string columns: `s != "x"` is NA for NA rows and a boolean mask drops them silently. Compare on a
  non-null column or fillna first.
- Adding a stage that writes outputs: final_checks compares the commits recorded by products, so don't commit
  between the stages of one production run.
- FITS string columns: build them as bytes, not numpy unicode (4 bytes/char): a 3,295-char column of 917k rows
  is 12 GB as unicode and made the FITS job thrash (`tables_to_fits.str_bytes`).
- Node.js for the dataviz palette validator: `module load devel nodejs/24.13.0`.
