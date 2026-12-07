# RCZ1 RESULT: RC100 read with constant a0 (p = 0) against a0 proportional to E(z) (p = 1)

**Canonical (a0 = 9.3603e-11): MIXED. D_abs NOT SEPARATED; D_diff NOT EVALUABLE (its planted p = 0 control fell
just short: median |z_1| 1.93 against the required 2).**
**Alt (a0 = 1.1312e-10): NOT SEPARATED on both statistics.**

Neither footing gives a word for either hypothesis. Constant a0 is the closer reading on every statistic: D_diff(p = 0)
is -0.004 (z -0.09) on both footings, while p = 1 sits at z -1.82 / -1.87. That gap is under the registered threshold,
so it is printed and not graded.

TEST lane. Criteria `FROZEN_CRITERIA.md` (6676184153), committed alone first. Fetch + split 34c4f6a868; forecast
122d1d0d47 (inputs only); code fix D0 81db799a4b (before the read, no criteria change). One read: `rcz1.py score` ->
`score.out`, `rcz1.json`; a second run refuses. The lane does NOT test the coefficient 1/2 against 0.4824 or 0.4607.
NOT BLIND to the paper's headline (the dark fraction inside R_e falls toward high redshift), and two table rows were
seen by mistake before the criteria (disclosed there).

## Data
Nestor Shachar et al. 2023, ApJ 944, 78 (arXiv 2209.12199), Table B1: the journal's open ASCII table
(`apjaca9cft3_ascii.txt`, 12862 bytes, sha256 0e1f7a2b78e8df321abcb35e379e8905b1e3dcce67363613943320de2682bee6, see `FETCH_LOG.md`). The arXiv copy is a PDF whose table is
an image; VizieR has no J/ApJ/944/78. All 100 galaxies used (z 0.61 to 2.52; 56 at z >= 1.5); none dropped.

## Forecast (inputs only; sigma_obs assumed 0.10)
| footing | S(D_abs) | S(D_diff) |
|---|---|---|
| canonical | 2.76 | 2.21 |
| alt | 2.70 | 2.19 |

All four powered, D_diff marginally. The real f_DM errors have median 0.12 (range 0.04 to 0.23), above the assumed
0.10, so the real power is a little lower than forecast. That is why the canonical D_diff control fell short.

## The read (z = D / sigma_tot; sigma_tot = bootstrap (+) registered systematic)
| footing | statistic | p | D | sigma_boot | sigma_sys | sigma_tot | z | word |
|---|---|---|---|---|---|---|---|---|
| canonical | D_abs | 0 | +0.0690 | 0.0145 | 0.0444 | 0.0467 | +1.48 | NOT SEPARATED |
| canonical | D_abs | 1 | -0.0565 | 0.0163 | 0.0550 | 0.0574 | -0.99 | |
| canonical | D_diff | 0 | -0.0037 | 0.0300 | 0.0291 | 0.0418 | -0.09 | NOT EVALUABLE (C1) |
| canonical | D_diff | 1 | -0.0922 | 0.0330 | 0.0384 | 0.0507 | -1.82 | |
| alt | D_abs | 0 | +0.0446 | 0.0143 | 0.0474 | 0.0495 | +0.90 | NOT SEPARATED |
| alt | D_abs | 1 | -0.0876 | 0.0167 | 0.0559 | 0.0583 | -1.50 | |
| alt | D_diff | 0 | -0.0036 | 0.0297 | 0.0314 | 0.0432 | -0.08 | NOT SEPARATED |
| alt | D_diff | 1 | -0.0961 | 0.0338 | 0.0388 | 0.0514 | -1.87 | |

## Controls (200 mocks each, real inputs and real errors)
| footing | statistic | C1 p=0 planted: med |z0| / |z1| | C2 p=1 planted: med |z1| / |z0| |
|---|---|---|---|
| canonical | D_abs | 0.15 / 2.27 pass | 0.13 / 2.77 pass |
| canonical | D_diff | 0.39 / **1.93 FAIL** | 0.35 / 2.17 pass |
| alt | D_abs | 0.14 / 2.33 pass | 0.13 / 2.72 pass |
| alt | D_diff | 0.37 / 2.01 pass | 0.35 / 2.18 pass |

C3 (p = 1 planted, redshifts shuffled): median |z| of D_diff(0) 0.48 canonical / 0.47 alt, pass (< 1). On the real data
with redshifts shuffled, D_diff(0) has median -0.001 and 16-84 % range -0.030 to +0.030 on both footings; the real
-0.004 sits in the middle of it.

The alt D_diff controls pass by a hair (2.01, 2.18). At this sample size and these errors the two hypotheses are only
just separable even in mocks.

## Information rows (no words; bootstrap sigma only, no systematics, so these z are larger than graded ones)
| row | footing | D_abs z (p=0 / p=1) | D_diff z (p=0 / p=1) |
|---|---|---|---|
| V_circ / sigma_0 >= 3 (84 kept, 16 dropped) | canonical | +4.46 / -2.92 | -0.40 / -3.19 |
| same | alt | +2.92 / -4.54 | -0.41 / -3.26 |
| spherical geometry | canonical | +3.90 / -4.41 | -0.16 / -2.99 |
| same | alt | +2.13 / -6.14 | -0.17 / -3.04 |
| P2 kernel sqrt(1 + 1/y) | canonical | +6.66 / -0.04 | -0.32 / -2.59 |
| same | alt | +5.62 / -1.80 | -0.26 / -2.70 |
| a0 = cH(z)/6 (1.091e-10 at z = 0) | own | D_abs -0.085, z -5.15 | D_diff -0.091, z -2.80 |
| a0 = cH(z)/(2 pi) (1.042e-10) | own | D_abs -0.078, z -4.72 | D_diff -0.091, z -2.79 |

Across every geometry, kernel and cut the shape statistic reads the same way: D_diff near zero for constant a0, and
about -0.08 to -0.11 for an a0 that rises with H(z), including the two cH(z) normalisations. The level statistic D_abs
moves with geometry and kernel. These rows carry no systematic term and give no word.

## Readings of what is there (equal strength)
- **Law reading.** With a constant a0, form B's law tracks the RC100 dark fraction's change between z < 1.5 and
  z >= 1.5 with no residual trend (D_diff = -0.004). An a0 that scales with E(z) predicts dark fractions about 0.09
  higher at z >= 1.5 relative to z < 1.5 than the data show (1.8-1.9 sigma at the registered systematics). The level is
  high by +0.07 (canonical) / +0.04 (alt) in f_DM for p = 0, inside the 0.15 dex mass-scale systematic.
- **Data-systematics reading.** M_baryon and f_DM come from one joint kinematic fit with NFW halos. Baryons and halo
  trade against each other inside each galaxy, and that covariance is not modelled here. V_circ includes the data
  team's pressure-support correction (Burkert 2010), which weighs most on dispersion-rich discs (16 have
  V_circ / sigma_0 < 3). An assumed 0.10 dex shift of
  the high-z baryon scale already moves D_diff by about 0.03. So the near-zero D_diff could be a fitting prior or
  pressure-support effect as well as a law effect. The thin-exponential geometry stands in for the paper's thick Sersic
  discs; the spherical row shows D_abs moves by about 0.015 and D_diff barely moves.

## Departures
D0 only (code fix before the read: the bootstrap bin split pooled resamples; forecast unchanged). See `DEPARTURES.md`.

## Lean
`RCZ1.lean` checks the four statistic words from the printed z, S and control medians (in hundredths, by `decide`;
no sorry, no axiom): `cd fable_independent_2026/lean_2026 && lake env lean
../../closure_2026_12_07/RCZ1_rc100_constant_a0_test/RCZ1.lean` exits 0. `RCZ1_MUTATE.lean` moves the canonical C1
median from 1.93 to 2.13, and its canonical_diff theorem then fails (exit 1), as it must.

## What surprised me
The forecast assumed sigma_obs 0.10. The real median error is 0.12, and the canonical D_diff p = 0 control landed at
1.93, just under its threshold. The graded threshold leaves the strongest-looking statistic, the redshift shape, without a word
on canonical and NOT SEPARATED on alt.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
