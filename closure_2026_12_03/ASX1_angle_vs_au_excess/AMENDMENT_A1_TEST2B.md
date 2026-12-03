# ASX1 Amendment A1: test 2b variables, fixed before any of their values is fetched (POST HOC)

Written 2026-12-03 (about 18:30 UTC), after ASX1's RESULT (ba7a311a06) and before any column below has been fetched or
seen for any star. Owner's words relayed by the coordinating session: "swing it", to "Want me to have ASX1 run the
scan-direction and spurious_signal download now, to finish the artefact check?". Changes no registered word; adopts
nothing; the test-1 word and the test-2 words already given are unchanged.

## Why an amendment

Criteria section 7 named `scan_direction_strength_k1..k4`, `astrometric_excess_noise`, `ipd_gof_harmonic_amplitude` and
"any DR4 spurious-signal statistic" in `gaiadr4.gaia_source` (DR3 names). DR4's schema (tap_schema read 18:25 UTC, no
data) puts them elsewhere: the scan-direction strengths, `spurious_class`, `astrometric_excess_noise` and
`ipd_gof_harmonic_amplitude` are in `gaiadr4.all_source_astrometry`; the spurious-signal statistics form their own table,
`gaiadr4.spurious_signal` (one row per source with published time series). Section 7 left "any spurious-signal statistic"
open. This amendment fixes the exact list before any data.

## The 11 variables (pair value = the larger of the two stars' values unless stated)

From `gaiadr4.all_source_astrometry`:
1-4. `scan_direction_strength_k1`, `_k2`, `_k3`, `_k4`
5. `astrometric_excess_noise`
6. `ipd_gof_harmonic_amplitude`
7. `spurious_class`, two groups: both stars 0 (bottom) / either star non-zero (top); no middle group.

From `gaiadr4.spurious_signal`:
8. `astro_scanangle_sig35` (significance of the K3+K5 scan-angle model in the along-scan astrometry)
9. `astro_scanangle_ampl35_over_error`
10. `phot_g_scanangle_sig24` (significance of the K2+K4 scan-angle model in G photometry)
11. `astro_scanangle_red_chi2`

A pair with a missing value for either star is left out of that variable's slices (counted and printed).

## Rule (section 5, unchanged)

Terciles stratified at fixed s within each sample (variable 7: its two groups). Delta is pooled over 0.3-30 kAU with the
data's weights, against the same 64 Newton skies restricted to the same pairs. Trend = top - bottom. Templates' trends come
from their 64-sky means; sys comes from the H0_flat / H0_f1.3 trends. Words: ARTEFACT FINGERPRINT / NO TREND / UNDECIDED.
**Look-elsewhere: 9 + 11 = 20 variables, so the fingerprint line becomes 3.82 sigma (two-sided 0.0027 / 20) for all 20.**
The 9 earlier words are re-read at 3.82 sigma and printed beside the 3.6-sigma words; neither replaces the other.

## Fetch

Two logged-in TAP jobs, one after the other, through the DP9 hook (`dr4_push_2026_11_05/DP9_gaia_login_hook`,
credentials path from the environment, never read). Each job uploads the component source_ids of samples U and V and
joins one table on source_id. Neither job starts while another lane's TAP fetch is alive (checked with `ps`). Outputs go
to this lane's scratch, with sha256 printed. A login refusal by the session's permission check is not worked around: the
exact command goes to the coordinating session.
