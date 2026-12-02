# VET1 note, 2026-12-02 (before any VET1 data are read): DR4 has `rv_chisq_pvalue`, so V2's full rule applies

Read from ESA's published DR4 table listing saved at G1
(`dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/datamodel/vosi_tables.xml`, sha256 60bd5b40...):

- `gaiadr4.gaia_source` has `rv_nb_transits` and `rv_renormalised_gof`, and no `rv_chisq_pvalue`.
- `gaiadr4.all_source_rvs` has all three: `rv_chisq_pvalue`, `rv_renormalised_gof`, `rv_nb_transits`.

FROZEN_CRITERIA section 3 says the two-condition fallback applies only "if DR4 has no `rv_chisq_pvalue`". DR4 has it,
so the fallback does **not** apply. V2 is the full three-condition rule as frozen (`rv_nb_transits >= 10` and
`rv_renormalised_gof > 4` and `rv_chisq_pvalue <= 0.01`), with all three read from `gaiadr4.all_source_rvs` by
`source_id`, so the three come from the same RV solution. This is reading the frozen text against the published data
model, not a change of rule.

Correction: the session's chat summary at G1 said the RV p-value column "doesn't exist" in DR4. That was wrong; it is
absent only from `gaia_source`. Found by a second session's check of the saved listing. No manifest or other file
recorded the column as absent.

kappa = 1/2 FITTED. Footings never pooled. No VET1 data have been fetched or read.
