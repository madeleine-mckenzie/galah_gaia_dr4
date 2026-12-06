
- [ ] **DR3-run pipeline changes, effect on the delivered GALAH DR4 products** (regression run 2026-12-06, job 54910418):
  the per-star high-proper-motion search box (`max_pm_mas_yr`) and the `not_in_gaia_dr4` position-fallback skip leave
  every DR4 match decision unchanged (counterparts, flags, photometry identical for all 917,588 rows). Only diagnostics
  differ: α Cen's `unmatched_reason` now reads `vetted_not_in_gaia_dr4;position_match_skipped`, and 7 stars now have
  `pos_nearest_arcsec`/`pos_second_arcsec` filled (sources 11-34" away, beyond the match radius). Rerun DR4 only if
  these diagnostics should be in the delivered table. Note: `data/interim/xmatch` now holds the regression run's files.
