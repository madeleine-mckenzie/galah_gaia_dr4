# Guide to the Gaia DR4 tables matched to GALAH DR4

`data/output/tables/<table>.parquet` holds, for each Gaia DR4 table below, every row belonging to a matched
GALAH star. The first three columns are `sobject_id` (GALAH), `gaiadr4_source_id` (its DR4 counterpart) and
`galah_role` (`source`, or `secondary` when the GALAH star is the second star of a pair row). After them come
the table's own columns, unchanged. Join on `sobject_id`.

"GALAH stars" is the number of the 917,583 matched GALAH stars with at least one row (as of commit 62fa8fb;
current numbers are in `reports/tables/summary.md`). "1:n" marks tables with several rows per star
(see [Rows per star](#rows-per-star)).

**Where to read more.** The column-by-column definitions are in the DR4 data model:
<https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/> (one section per table,
under the group names used below). The release overview is the ESA DR4 content page,
<https://www.cosmos.esa.int/web/gaia/dr4>. The papers describing each processing chain (astrometry,
photometry, astrophysical parameters, non-single stars, variability, ...) are listed at
<https://www.cosmos.esa.int/web/gaia/dr4-papers>, and the problems found after release at
<https://www.cosmos.esa.int/web/gaia/dr4-known-issues> (read this one before using any table).
The descriptions below paraphrase the ESA content page; "Use with GALAH" is ours.

## Main catalogue

| table | GALAH stars | what it is | use with GALAH |
|---|---:|---|---|
| `gaia_source` | 917,192 (+ 391 filled from all_source, 5 blank: `row_origin`) | The main DR4 catalogue (~2 billion sources): astrometry, photometry, radial velocities and summary astrophysical parameters, each taken from the best module for that source (`*_origin` columns say which). | The default table for parallax, proper motion, G/BP/RP and RV. Note: 9,855 GALAH stars lack parallax/pm here (DR4 known issue, see `nss_two_body_orbit`); RUWE is null when astrometry comes from a non-single-star or source-environment solution. |
| `gaia_source_with_rv` (**dropped**, [why](dropped_tables.md)) | 893,487 | Distributed with the mirror rather than listed as a separate ESA table: the `gaia_source` rows that have a radial velocity, same columns. | Redundant: we checked it is exactly the subset of `gaia_source` with `radial_velocity` not null, with identical values. Use `gaia_source` instead. |
| `spurious_signal` | 916,314 | Statistics and models for scan-angle-dependent signals (photometric and astrometric periodicities tied to Gaia's scanning). | Check whether a variability period or an astrometric wobble could be a scanning artefact before interpreting it. |

## All-source (every processed source, including those not in `gaia_source`)

| table | GALAH stars | what it is | use with GALAH |
|---|---:|---|---|
| `all_source_astrometry` | 917,393 | Astrometry for almost all processed sources, with quality flags (`quality_flag`, `spurious_class`, duplicates, `ruwe`, IPD and blending diagnostics). | The astrometry for the ~390 GALAH counterparts that are not in `gaia_source` (DR4 duplicate pairs); `blended`, `ipd_frac_multi_peak` and `ruwe` as close-companion diagnostics. |
| `all_source_photometry` | 917,393 | G (and BP/RP where available) photometry for almost all sources, with variability statistics and BP/RP blending/contamination counts. | Photometry for counterparts outside `gaia_source`; `phot_bp/rp_n_blended_transits` as a blend indicator. |
| `all_source_rvs` | 914,338 | RVS radial velocities, line broadening (`vbroad`) and G_RVS for all sources, including double-lined (`rv_assumed_sb2`, `fraction_double_lined`) and systemic velocities. | Compare with GALAH RVs and vsini; double-lined fractions flag SB2 candidates whose GALAH spectra may be composite. |
| `all_source_flags` | 917,393 | Which other DR4 tables and products exist for each source (`has_epoch_photometry`, `has_xp`, `in_ap_*`, `non_single_star`, `sea_env_flag`, variability flags). | A quick index of what else to fetch for a star, e.g. epoch photometry or RVS spectra from the archive. |
| `all_source_match` | 43,533 (1:n) | Links between source ids of the all-source, source-environment and crowded-field lists (which pipeline "won" a source). | Resolving a star that has entries in several of those lists. |

## Astrophysical parameters

| table | GALAH stars | what it is | use with GALAH |
|---|---:|---|---|
| `ap_rvs` | 896,241 | Parameters from mean RVS spectra: GSP-Spec Teff, logg, [M/H], [α/Fe], [Fe/H] (raw and calibrated), and FLAME radius, luminosity, mass, age. | Direct comparison with GALAH Teff/logg/[Fe/H]; FLAME masses and ages for comparison with GALAH ages. |
| `ap_chem` | 896,241 | Chemical abundances from mean RVS spectra (GSP-Spec): [X/Fe] for Mg, Si, Ca, Ti, Cr, Ni, Zr, Ce, Nd, N, S, Al, Na, K, Sr, Sm, Hf, P, Cl and [Fe/M], with uncertainties, line counts and calibrated versions. | The closest Gaia analogue to GALAH abundances: cross-calibration and validation element by element. |
| `ap_xp` | 916,281 | Parameters from mean BP/RP spectra: GSP-Phot Teff, logg, [M/H], distance and extinctions, ESP-UCD (ultra-cool dwarfs), ESP-ELS (emission-line spectral type, Hα). | Photometric parameters and extinction (A_G, A_0) for every star; comparison with GALAH's spectroscopic values. |
| `ap_xp_supp` | 915,953 | GSP-Phot results with each of three stellar libraries (e.g. `*_marcs`), including extinctions in several bands. | Library-dependence of the BP/RP parameters; extinction in other bands (A_V, A_J, A_H, A_Ks). |
| `ap_class` | 916,292 | Source classification: DSC class probabilities (star/galaxy/quasar), OA and UCA self-organised-map labels. | Sanity check that targets are stars; outliers via OA neuron distances. |
| `ap_class_ir` | 842,543 | DSC classification using Gaia plus external infrared photometry. | As `ap_class`, with IR information. |
| `ap_hot` | 38,953 | ESP-HS parameters for hot (OBA) stars: Teff, logg, [Fe/H], vsini, extinction. | Parameters for hot stars, where GALAH's analysis is least reliable. |
| `ap_emission` | 615,279 | Emission-line and activity parameters: ESP-ELS class probabilities (Be, T Tauri, Herbig, WR, PN, dMe) and chromospheric activity indices/fluxes from the Ca II triplet. | Chromospheric activity for comparison with GALAH activity indicators (Hα, Ca); emission-line star identification. |

## Spectroscopy and photometry summaries

| table | GALAH stars | what it is | use with GALAH |
|---|---:|---|---|
| `xp_summary` | 916,300 | Summary of each mean BP/RP spectrum: number of transits, rejected/blended/contaminated transits, χ². | BP/RP quality; blended-transit counts as a crowding indicator. The spectra themselves (`xp_continuous_mean_spectrum`) are in the mirror but not extracted. |
| `synthetic_photometry_gspc` | 593,260 | Synthetic photometry from BP/RP spectra in standard systems: Johnson-Kron-Cousins UBVRI, SDSS ugriz, HST ACS/WFC F606W/F814W. | Homogeneous standard-system magnitudes for SED work or comparison with older catalogues. |
| `rvs_two_body_orbit` | 34,459 | Spectroscopic binary orbits from RVS radial velocities. | Known SB orbits: GALAH RVs of these stars vary; spectra may be composite. |

## Non-single stars

| table | GALAH stars | what it is | use with GALAH |
|---|---:|---|---|
| `nss_two_body_orbit` | 103,204 (1:n) | Two-body orbital solutions (astrometric, spectroscopic, eclipsing, combined); a source can have several solution types. | Binary orbits and periods. `adopted_in_gaia_source` (added by us) marks the solution whose astrometry `gaia_source` uses; for 9,855 GALAH stars it is also the only place their parallax/pm are published (DR4 known issue). |
| `nss_acceleration_astro` | 57,620 | Astrometric solutions with acceleration terms (long-period companions). | Long-period binaries: likely unseen companions. |
| `nss_non_linear_spectro` | 3,794 | Spectroscopic binaries with an RV trend. | As above, for RV trends. |
| `nss_multiple_orbits` | 610 (1:n) | Orbital models for systems with more than two bodies. | Hierarchical triples and planetary systems. |
| `nss_masses` | 97,736 (1:n) | Masses (and flux ratios) derived from the NSS orbits, one per solution / method (`combination_method`). | Companion masses; exoplanet and low-mass-companion candidate probabilities. |
| `nss_vim_fl` | 121 | Variability-induced movers (photocentre moves with brightness: an unresolved variable companion). | Flags composite light. |
| `nss_resolved_pair` | 47,091 (1:n) | Astrometric models of resolved, physically bound pairs. Includes rows where the GALAH star is the secondary (`galah_role`). | Wide binaries; the companion's id and relative astrometry. |
| `nss_multiplicity` | 126,169 | For each source, the resolved pairs it belongs to (`number_of_pairs`, `related_sources`). | Index into `nss_resolved_pair` / `optical_pair`. |
| `optical_pair` | 27,741 (1:n) | Pairs of nearby sources judged to be chance alignments. Includes rows where the GALAH star is the secondary. | Contamination by unrelated neighbours. |

## Variability

| table | GALAH stars | what it is | use with GALAH |
|---|---:|---|---|
| `vari_summary` | 282,657 | Which variability tables a source is in, plus statistics of its G/BP/RP (and RV) time series. | Starting point for variability: amplitudes, scatter, number of epochs. |
| `vari_classifier_result` | 163,145 (1:n) | Results of all supervised variability classifiers, one row per classifier. | Variable-star class; `is_primary` (added by us) marks the `Ovr` classifier row, which every star has. |
| `vari_classifier_feature` | 163,145 | The features used by the classifiers. | Re-classification or custom selections. |
| `vari_unsupervised` | 138,718 | Coordinates in the latent space of unsupervised variability clustering. | Finding stars with similar light curves. |
| `vari_rad_vel_statistics` | 276,928 | Statistics of each RVS radial-velocity time series (scatter, range, Stetson index, ...). | RV variability: binary candidates whose single-epoch GALAH RV may differ from the mean. |
| `vari_rotation_modulation` | 98,388 | Solar-like stars with rotational modulation (spot) signals: periods, amplitudes. | Rotation periods for gyrochronology and activity–rotation studies with GALAH ages and activity. |
| `vari_long_period_variable` | 16,188 | Long-period variables (Miras, semi-regulars). | Giants whose GALAH parameters may be phase-dependent. |
| `vari_short_timescale` | 29,159 | Variables on short timescales. | Rapid variables. |
| `vari_eclipsing_binary` | 4,746 | Eclipsing binaries: light-curve models, periods. | Eclipsing systems; composite spectra possible. |
| `vari_yso` | 2,869 | Young stellar objects. | Young stars; compare with GALAH Li and activity. |
| `vari_flaring_star` | 1,160 | Flaring stars. | Activity. |
| `vari_rrlyrae` | 425 | RR Lyrae stars: periods, amplitudes, metallicities. | Pulsators; GALAH parameters depend on phase. |
| `vari_cepheid` | 123 | Cepheids. | As above. |
| `vari_planetary_transit` (**dropped**, rows listed in [dropped_tables.md](dropped_tables.md)) | 57 | Planetary transit candidates. | Host-star characterisation with GALAH. |
| `vari_compact_companion` (**dropped**, rows listed in [dropped_tables.md](dropped_tables.md)) | 17 | Candidates for compact (white dwarf / neutron star / black hole) companions from ellipsoidal variability. | Interesting binaries. |
| `vari_pms_oscillator` (**dropped**, rows listed in [dropped_tables.md](dropped_tables.md)) | 6 | Pre-main-sequence oscillators. | — |
| `vari_microlensing`, `vari_agn` | 0 | Microlensing events; active galactic nuclei. | No GALAH stars, as expected. |

## Special source lists

| table | GALAH stars | what it is | use with GALAH |
|---|---:|---|---|
| `gaia_source_environment` | 189 | Sources found around main-catalogue sources by the source-environment analysis (SEApipe), with their own ids. | The 189 GALAH counterparts that exist only in this list. The companions SEApipe found around GALAH stars are in our blends table, not here (this table is extracted by the counterpart's own id). |
| `crowded_field_source` (**dropped**, [why](dropped_tables.md)) | 1 | Sources from the crowded-field pipeline (dense regions). | The one GALAH star is also in `gaia_source` with the same astrometry. |
| `bright_source_astrometry` | 0 | Positions for 49 of the 51 brightest stars, not processed in the main pipeline. | Aldebaran and Arcturus are here (position only, no parallax or pm): see `docs/unmatched_stars.md`. Not linked by id, so the file is empty. |

## Rows per star

Most tables have one row per star. In the 1:n tables, choose rows like this:
- `nss_two_body_orbit`: `adopted_in_gaia_source == True` for the solution `gaia_source` uses; other rows are
  alternative solution types for the same star.
- `vari_classifier_result`: `is_primary == True` (the `Ovr` classifier), or filter on `classifier_name`.
- `nss_masses`: one row per orbital solution / mass method (`combination_method`).
- `nss_resolved_pair`, `optical_pair`: one row per pair; `galah_role` says whether the GALAH star is the
  `source` or the `secondary`.
- `all_source_match`, `nss_multiple_orbits`: all rows are relevant.

`data/output/galah_dr4_gaia_dr4_table_counts.parquet` gives the number of rows per star in every table.

## Our own products (not Gaia tables)

- `galah_dr4_gaia_dr4_match.{parquet,fits}`: the crossmatch, one row per GALAH spectrum.
- `galah_dr4_gaia_dr4_neighbours.parquet`: per star, DR4 neighbours within 2/3/5" and `possible_blend`.
- `galah_dr4_gaia_dr4_blends.parquet`: one row per (GALAH star, neighbour within 5"), both stars' photometry
  and astrometry, for spectral disentangling. See `reports/multiplicity/README.md`.

## Not included

- **In the mirror but not extracted:** epoch data and spectra (`EpochPhotometry`, `EpochAstrometry`,
  `RvsMeanSpectrum`, `XpContinuousMeanSpectrum`, `XpEpochSpectrum`, `XpEpochCrowding`), `VariEpochFlags`,
  `VariGvdClassifierFeature`, the astrophysical-parameter auxiliary tables, extragalactic, solar-system
  and reference-frame tables. The same pipeline (`scripts/tables_extract.py`) can extract them: add them to
  `docs/mirror_inventory.json`.
- **Not in the KIPAC mirror:** the supplementary non-single-star run (`nss_*_supp` tables), the 7 external
  best-neighbour tables, and the performance-verification tables.
