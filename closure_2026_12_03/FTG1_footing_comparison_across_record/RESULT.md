# FTG1 RESULT: which footing sits nearer the data across the record, at kappa = 1/2

2026-12-03. Criteria `FROZEN_CRITERIA.md` (5c4c98b27f, committed alone before any script or number). Script `ftg1.py`
-> `ftg1.out` / `ftg1.json`; mutant `ftg1.py --mutate` -> `ftg1_MUTATE.out` / `.json`. One departure (D1,
`DEPARTURES.md`). A few seconds of compute.

**POST HOC and NOT BLIND.** Every input is another lane's committed result. Information only: it adopts nothing and
changes no registered label, gate word or scorecard word. kappa = 1/2 and 5.41 FITTED on both footings. Footings never
pooled. Rule 6 and P9 stay ADOPTED. The yardstick is the framework's own predicted numbers; no fitted dark-matter
reference is used.

## The word, as frozen: **LEVEL**

| tally | value |
|---|---|
| independent blocks | 4 (A HI-rich galaxies, B Milky Way, C Gaia DR4 wide binaries, D KiDS G11a), from 5 primary rows |
| (i) sign tally | canonical nearer in 2, alt nearer in 2 |
| (ii) Delta chi2 = chi2_can - chi2_alt (failing rows rescaled) | **-1.68** (unscaled, information: -7.19) |
| word rule | a footing needs \|Delta chi2\| >= 9 and a majority of blocks; neither is reached |
| twins | pass (wrong word 0 of 20 at each planted footing); mutant passes (Delta chi2 -1.68 -> +2.18) |

## Per row (negative Delta chi2 = canonical nearer)

| block | row | datum +- error | canonical pred | alt pred | z can | z alt | Delta chi2 | source @ commit |
|---|---|---|---|---|---|---|---|---|
| A | CFG493 combined a0 (SPARC gas points, MIGHTEE-HI, WALLABY; shared terms in its GLS) | log a0 -10.1073 +- 0.0985 | -10.0286 | -9.9465 | -0.80 | -1.63 | -2.03 | `campaign_fresh_gravity/CFG493_kappa_combined/cfg493_kappa_combined.out` @ 01e24734d4 |
| B | DR4MJ1 J3: DR4 curve + vertical force + RR Lyrae slope (shared s, R0) | joint chi2 | Delta_J3 +1.61 (mean of 4 R0) | +3.06 | - | - | +1.45 | `closure_2026_12_03/DR4MJ1_milky_way_joint_odds/dr4mj1.out` @ 28e9aac8c0 |
| C | REL-WB 250 pc gamma-hat vs the bare law (law-first anchor) | 1.1375 +- 0.0629 / 1.1575 +- 0.0572 | 1.1614 | 1.1917 | -0.38 | -0.60 | -0.21 | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/RESULT_WIDE_BINARIES_2026-12-02.md` @ f1e9d9db8d |
| C | DR4CS1 shell (R sample) gamma-hat vs the bare law (H2 mock mean) | 1.0525 +- 0.0365 / 1.0450 +- 0.0405 | 1.1762 | 1.2255 | -3.39 | -4.45 | -8.34 | `closure_2026_12_03/DR4CS1_shell_250_500pc/post_build/out/S8/cs1_score.out` @ 759cafe085; `.../cs1_predictions.json` @ e0b9fe7309 |
| D | G11a at P9, rule 6 layout, audit fix (variant c, CENTRAL) | B21 raw ESD, 48 points | chi2 319.0 | 316.9 | - | - | +2.10 | `closure_2026_12_03/FBR1_form_b_rows_at_p9/fbr1_g11a_audit.out` @ 2d652a497c |

Blocks as tallied:

| block | Delta chi2 raw | best footing's p | used |
|---|---|---|---|
| A | -2.03 | 0.42 | -2.03 (canonical) |
| B | +1.45 | about 1 | +1.45 (alt) |
| C (2 rows, sigma_sys fully correlated) | -8.71 | 0.0022 | **rescaled** by chi2_min / 2: -1.42 (canonical) |
| D | +2.10 | 3e-41 | **rescaled** by chi2_min / 48: +0.32 (alt) |

- Block C with no correlation: raw -8.55, used -1.47. Without block C the sum is -0.26.
- Block C's lean comes from the data sitting **below both** bare-law predictions, the shell by 3.4 / 4.5 sigma.
  There the nearer footing is the one with the smaller boost. That is why the frozen rescale applies to it.
- Block D: neither footing fits G11a (chi2 317-319 for 48). The two differ by 2.1 in chi2.

## (iii) The direct measurements of the acceleration scale

CFG493 (gas-rich galaxies; footing-free a0) and KDR4 (DR4 Milky Way curve, kappa free; each footing's own scan) are
independent objects with independent systematics.

| | log a0 | a0 (m/s^2) | stat | sys | z vs 9.36e-11 | z vs 1.13e-10 |
|---|---|---|---|---|---|---|
| CFG493 | -10.1073 +- 0.0985 | 7.81e-11 | 0.0907 | 0.0385 (shared floor) | -0.80 | -1.63 |
| KDR4, canonical scan | -9.9643 +- 0.0741 | 1.086e-10 | 0.0671 | 0.0315 (stellar mass) | +0.87 | -0.24 |
| **combined, canonical scan** | **-10.0159 +- 0.0592** | **9.64e-11** | 0.0539 | 0.0244 | **+0.21** | **-1.17** |
| combined, alt scan | -10.0139 +- 0.0589 | 9.69e-11 | 0.0536 | 0.0244 | +0.25 | -1.14 |

- As kappa: canonical **0.515 +- 0.070** (+0.21 sigma from 1/2); alt **0.428 +- 0.058** (-1.14 sigma from 1/2).
- The two measurements differ by 1.16 sigma (CFG493 below, KDR4 above).
- **This subset depends on which reduction of the SPARC-type galaxies stands in for CFG493** (variants, information):

| replacing CFG493 by | log a0 | with KDR4: z can / z alt |
|---|---|---|
| SPARC estimator A / C | -10.074 / -10.091 | +0.13 / -1.48; +0.07 / -1.47 |
| SPARC estimator B (shape only) | -9.961 +- 0.137 | +1.00 / -0.26 |
| PAPER43 pool | -10.080 +- 0.058 | -0.16 / -1.95 |
| Desmond 2023 (literature, free M/L) | -9.925 +- 0.037 | +2.94 / +0.43 |
| external SPARC RAR 1.20e-10 (OUT4 table) | -9.921 +- 0.087 | +1.47 / +0.01 |
| KiDS late z 0.20 (stat only) | -9.806 +- 0.105 | +1.92 / +0.57 |

The record's own reductions (CFG493 and its estimators) sit nearer canonical; the literature SPARC values sit nearer alt.

## Where "record 0.551 +- 0.043" comes from

KDR4's RESULT quotes it. The value is the distance-free SPARC determination of the summer. The record itself marks it
superseded:
- `STANDING.md` correction of 2026-10-19: "it mixed H₀ conventions and held the bulge M/L fixed"; the H0-consistent value
  is 0.58 +- 0.18.
- `RETRACTIONS.md` (kappa_h0_convention_audit): its error bar was understated.
- The kappa ledger (`campaign_fresh_gravity/CFG894_kappa_campaign_ledger/KAPPA_CAMPAIGN_RULES.md`) says never to quote it.
  The primary is CFG493: canonical 0.417 +- 0.095, alt 0.345 +- 0.078.

This lane does not use 0.551.

## Twins and mutant (pass marks frozen first)

| planted | 20 seeds: right / LEVEL / wrong | pass | 2,000 seeds (information): right / LEVEL / wrong |
|---|---|---|---|
| alt | ALT NEARER 8 / 12 / CANONICAL NEARER 0 | PASS | 35.2 % / 64.9 % / 0.00 % |
| canonical | CANONICAL NEARER 5 / 15 / ALT NEARER 0 | PASS | 30.3 % / 69.6 % / 0.10 % |

- **Power:** the record as it stands reads the true footing about one time in three. LEVEL is the usual reading even
  when one footing is planted.
- **Mutant** (prediction columns swapped): Delta chi2 -1.68 -> +2.18, the sign changes: PASS.
- Effective separations used by the twins: D_B 1.11, D_D 1.61 (approximations; see DEPARTURES).

## Second path (SI)

The record's constants (CFG493's script) are H0 67.4, Omega_Lambda 0.685 and G 6.67430e-11. They give:
- rho_crit = 8.5329e-27 kg/m^3 and rho_Lambda = 5.8450e-27 kg/m^3;
- **a0(1/2) = 9.36238e-11** (canonical) and **1.13120e-10** (alt). Both reproduce the quoted 9.36e-11 and 1.13e-10 to the
  digits quoted. Against the record's FP0 values, 9.3603e-11 and 1.1312e-10, they differ by +2.2e-4 and 0. PASS.
- The FP0 rho_Lambda (5.8424e-27) is 4.4e-4 below the SI value. That is a rounding of the background, and it is
  immaterial.
- The footing separation is log10(a0_alt / a0_can) = -0.5 log10 Omega_Lambda = **0.0822 dex** (ratio 1.208).

## Forecast

- To put the other footing 3 sigma from a datum that sits on one footing, a0 must be known to **0.0274 dex (6.5 %)**.
- Today the direct subset is at 0.059 dex (14.6 %), so the footings are 1.39 sigma apart.
- **What limits it:**
  - CFG493's shared-systematic floor alone is 0.0385 dex (9.3 %), above the 6.5 % needed. The gas-mass scale sets that
    floor (S_gas, its largest systematic).
  - KDR4's Milky Way stellar-mass term is 0.0315 dex (7.5 %).
  - The choice of SPARC reduction moves the answer by more than the separation (the table in (iii)).
- No route in the record reaches 6.5 % in a0 at present.

## Left out (listed in the criteria)

- L189Z1: no datum, and the same Delta on both footings.
- AZT1 / row 26 (a ratio), REL-R (footing-free) and MWB1 (NOT DIAGNOSTIC).
- Rows 12 and 13: known answers failed.
- Rows 21, 22 and 24: distance from the fitted reference.
- Clusters: no per-footing datum +- error.
- Rows 30 and 34: medians, no error.
- ISO1, OSK1, CRL1 and TAE1: added-component models.
- Rows 35-37 and the remaining DR4 secondary lanes: not inventoried here.

Variants printed in `ftg1.out`:
- J4 with the quasar glide: +5.87, alt nearer.
- DR4HIS2 M3: -4.59, canonical nearer.
- Row 11: -0.76. Row 25: -1.16 / -1.54 / -0.03. Both pre-P9.

None of them enters a tally.

## For the owner

- KDR4's RESULT quotes the superseded 0.551 +- 0.043 as "record". That is erratum material for KAP1 (the record's
  current primary is CFG493). Nothing was changed here.
- The answer to "which footing do the data prefer" is LEVEL on this inventory. The rows that lean hardest (the DR4 shell,
  the quasar glide, Desmond's SPARC fit) lean in opposite directions. Each of them rests on a systematic that is open in
  its own lane.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
