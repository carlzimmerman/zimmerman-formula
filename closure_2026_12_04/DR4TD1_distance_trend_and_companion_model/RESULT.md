# DR4TD1 result: does the ordinary-companion model predict the distance climb, and what is left at zero distance?

**Checked again on 2026-12-23 ([WBM1](../../closure_2026_12_23/WBM1_full_map_of_wide_pairs/CORRECTIONS.md)):** NO WORD does not stand: the second path lacked the cut on fast pairs; with it the lane's own rule gives PREDICTS PART OF IT, 44 +- 8 per cent.

**POST HOC, not blind. Information only. No registered label changes** (the registered DR4 wide-binary labels and DR4CS1's
word stay UNDECIDED on both footings). kappa = 1/2 and 5.41 FITTED. Footings never pooled. The data statistics are ratios of
velocities against Newton skies and do not depend on the footing; a footing enters only through a planted template (TP6,
BL), given per footing. Rule 6 and P9 stay ADOPTED. Nothing is adopted. Nothing here says the data confirm, support, rule out
or close anything.
Criteria `FROZEN_CRITERIA.md` committed alone first (4efa3a75d1); code before any sky (60a5f13502); skies, twins, power and the
second path before any data number (2e32e4967e, with departure D-TD1-02); one data run (this commit). No network.

## The words

| question | word |
|---|---|
| **Q1** central population (headline) | **NO WORD (the second path failed, D-TD1-02).** The frozen rule alone reads THE COMPANION MODEL PREDICTS PART OF IT (f = 44 +- 8 %) |
| Q1 HI corner / LO corner | NO WORD (same reason); rule alone: PREDICTS PART OF IT, f = 63 +- 12 % / 34 +- 7 % |
| **Q3 TP6, canonical and alt** (wide level, L1 and L2) | **NOT SEPARABLE (no power)** |
| **Q3 BL, canonical and alt** (wide level, L1 and L2) | **BELOW IT** |

Every gating twin passed (TW-N, TW-C, TW-Q1t; TW-T BLc 9/10, BLa 10/10; TW-T TP6 not gating because not separable). The
second path did not pass: it gives a central model D_UV of +0.051 where the main path gives +0.032 (n-weighted), 0.0189 apart
against a tolerance of 0.0180. So Q1 carries no word. The numbers below are printed as information.

## In plain words

The question was whether ordinary hidden companions, the kind every star population has, could make the excess grow with
distance the way DR4FA2 found. In this model a companion's velocity kick does not depend on distance. What depends on distance
is whether Gaia catches the companion and the pair is thrown out. Nearby, a companion more often wobbles the star enough to
trip the RUWE veto, sits in the image-blending window, or is resolved as a third star. Farther out it hides. So the surviving
pairs carry more companions with distance: 17 % of the nearest wide pairs hold one, against 35 % at 450-500 pc.

That makes a climb. The model's wide-pool level rises from +0.039 at 0-100 pc to +0.111 at 450-500 pc. That is close to the
data's level slice by slice (+0.015 to +0.123); averaged over the slices the data sit only -0.004 +- 0.005 from the central
model. But the model climbs in the close pairs (0.3-2 kAU) just as much, from +0.037 to about +0.11. The data's close pairs do
not: they stay near +0.03 to +0.06 at every distance. Once separation, acceleration and brightness are matched (D_UV), the
model's near-far difference is +0.033 +- 0.002, about 44 % of the data's +0.074 +- 0.013, a 3.1 sigma shortfall. The missing
part is the rise from close to wide pairs, which the data show growing with distance (+0.01 near, +0.08 to +0.09 at 400-500 pc)
and the model does not (about 0 at every distance).

Taking away the model's distance-dependent detector (computing every star's detection as if it sat at 150 pc) leaves almost
no climb (D_UV +0.005, slope +0.002 per 100 pc). Removing angular resolution alone costs about half of it (D_UV +0.018);
removing the RUWE veto alone costs a fifth (+0.026). So in this model the climb is selection: what Gaia can catch at each
distance.

At zero distance, a straight-line extrapolation of the data's wide level gives +0.016 +- 0.014. The mock skies say what that
extrapolation returns when the truth is known: about -0.003 for Newton with no companions, +0.042 for companions alone, +0.072
/ +0.079 for companions plus the slight boost TP6, and +0.147 / +0.154 for companions plus the bare law. The data's limit is
1.8 sigma below companions alone and 1.3 sigma above Newton. TP6 sits only 2.2 / 2.7 sigma above companions alone in this
statistic, below the frozen 3-sigma line, so a TP6-size boost cannot be told from companions here: no word, as fixed before
the data. The bare law's limit is far above the data's (z -8.9 / -9.3): BELOW IT.

## Q1: the model against the data (data cells and weights; model = mean over its skies +- SEM)

| population | model D_UV | data - model (z) | f = model / data | rule alone (no word) |
|---|---|---|---|---|
| **central C (32 skies)** | **+0.0327 +- 0.0021** | **+0.0414 (z 3.13)** | **0.44 +- 0.08** | PART OF IT |
| HI corner (16) | +0.0463 +- 0.0036 | +0.0277 (2.05) | 0.63 +- 0.12 | PART OF IT |
| LO corner (16) | +0.0252 +- 0.0029 | +0.0488 (3.65) | 0.34 +- 0.07 | PART OF IT |
| F_lo / F_hi (8 each) | +0.0187 / +0.0506 | +0.055 / +0.024 | 0.25 / 0.68 | PART / PREDICTS (information) |
| P_lo / P_hi | +0.0239 / +0.0404 | | 0.32 / 0.55 | PART / PART |
| Q_lo / Q_hi | +0.0311 / +0.0308 | | 0.42 / 0.42 | PART / PART |
| E_lo / E_hi | +0.0397 / +0.0375 | | 0.54 / 0.51 | PART / PART |

Data D_UV +0.0741 +- 0.0131 (reproduces DR4FA2 exactly, check K4). Only the one-at-a-time fraction-scale bracket F_hi (input
companion fraction x 1.5) comes within 2 sigma. Slope of the wide level (L1, per 100 pc; information): data +0.0238 +- 0.0045;
central +0.0150 (f 0.63, within 2 sigma), HI +0.0269, LO +0.0118. The slope alone does not separate the model from the data;
the matched near-far difference does.

**How the model makes companions depend on distance (central, 32 skies, wide pairs per slice):**

| slice (pc) | pairs with a companion (wide / close) | stars | first-draw veto: RUWE / ipd / resolved triple | resolved share | median added v (km/s), wide / close |
|---|---|---|---|---|---|
| 0-100 | 0.170 / 0.158 | 0.089 | 0.150 / 0.098 / 0.132 | 0.108 | 0.076 / 0.144 |
| 150-200 | 0.240 / 0.244 | 0.128 | 0.116 / 0.099 / 0.089 | 0.069 | 0.122 / 0.248 |
| 250-300 | 0.279 / 0.284 | 0.151 | 0.110 / 0.100 / 0.071 | 0.050 | 0.159 / 0.317 |
| 450-500 | 0.346 / 0.358 | 0.192 | 0.107 / 0.100 / 0.050 | 0.029 | 0.183 / 0.345 |

(all nine slices in `td1_twins.out`). The kept companion fraction doubles from the nearest to the farthest slice; the RUWE
veto and the resolved-triple screen bite most nearby; the ipd window is flat. The added velocity per companion-holding pair
also grows (more unresolved, blended companions whose photocentre moves, fewer resolved ones). Ablations (information):

| variant | D_UV | change | slope B | change |
|---|---|---|---|---|
| central | +0.0327 | | +0.0150 | |
| NV (RUWE veto off) | +0.0262 | -0.0065 | +0.0106 | -0.0044 |
| NR (no angular resolution: all unresolved, ipd and triple screens off) | +0.0179 | -0.0148 | +0.0096 | -0.0054 |
| DF (detector frozen at 150 pc) | +0.0053 | -0.0273 | +0.0021 | -0.0129 |

The detector's distance dependence carries the model's climb (DF removes 84 % of D_UV); within it angular resolution
(resolved / blended / triple screen) matters more than the RUWE veto.

## Q2: data minus model by slice (sigma = data sigma and model SEM in quadrature)

| slice | wide: data | C resid (z) | HI resid | LO resid | close: data | C resid (z) | HI | LO | rise: data | C resid (z) | HI | LO |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0-100 | +0.015 +- 0.024 | -0.025 (-1.0) | -0.082 | +0.004 | +0.001 +- 0.015 | -0.036 (-2.4) | -0.077 | -0.014 | +0.013 +- 0.028 | +0.011 (+0.4) | -0.005 | +0.018 |
| 100-150 | +0.047 +- 0.018 | -0.023 (-1.3) | -0.102 | +0.008 | +0.035 +- 0.012 | -0.017 (-1.4) | -0.069 | +0.001 | +0.012 +- 0.021 | -0.006 (-0.3) | -0.033 | +0.007 |
| 150-200 | +0.052 | -0.019 (-1.2) | -0.099 | +0.009 | +0.043 | -0.022 (-2.0) | -0.073 | +0.008 | +0.009 | +0.003 (+0.2) | -0.027 | +0.001 |
| 200-250 | +0.072 | -0.010 (-0.7) | -0.096 | +0.023 | +0.048 | -0.033 (-2.7) | -0.089 | +0.002 | +0.024 | +0.023 (+1.3) | -0.008 | +0.022 |
| 250-300 | +0.092 | -0.001 (-0.1) | -0.089 | +0.034 | +0.058 | -0.026 (-2.1) | -0.098 | +0.012 | +0.034 | +0.025 (+1.3) | +0.010 | +0.022 |
| 300-350 | +0.121 | +0.022 (+1.6) | -0.073 | +0.063 | +0.054 | -0.039 (-2.5) | -0.118 | -0.004 | +0.067 | +0.061 (+2.9) | +0.046 | +0.067 |
| 350-400 | +0.087 | -0.020 (-1.5) | -0.119 | +0.021 | +0.054 | -0.052 (-3.2) | -0.129 | -0.011 | +0.033 | +0.032 (+1.5) | +0.009 | +0.033 |
| 400-450 | +0.116 | +0.011 (+0.7) | -0.099 | +0.048 | +0.032 | -0.084 (-4.6) | -0.173 | -0.037 | +0.084 | +0.095 (+4.0) | +0.074 | +0.085 |
| 450-500 | +0.123 | +0.012 (+0.7) | -0.103 | +0.050 | +0.034 | -0.070 (-2.7) | -0.169 | -0.013 | +0.089 | +0.081 (+2.6) | +0.066 | +0.063 |
| **overall** | | **-0.004 +- 0.005** | -0.097 | +0.032 | | **-0.035 +- 0.005** | -0.097 | -0.002 | | **+0.032 +- 0.007** | +0.009 | +0.032 |
| **D_UV** | +0.074 +- 0.013 | **+0.041 +- 0.013** | +0.028 | +0.049 | | | | | | | | |

Model levels (central), wide: +0.039, +0.071, +0.071, +0.081, +0.093, +0.099, +0.107, +0.105, +0.111; close: +0.037, +0.053,
+0.065, +0.081, +0.085, +0.092, +0.105, +0.116, +0.104 (`td1_results.out` has every row). No single population fits all three
pools: the central model matches the wide level, the LO corner the close level, and none makes the data's rise at 300-500 pc.

## Q3: the zero-distance limit, calibrated on mock skies

Data limits (wide level): L1 (linear in d, at 0) **+0.0163 +- 0.0143**; L2 (linear in ln d, at 40 pc) -0.028 +- 0.022; direct
0-100 pc +0.015 +- 0.024; 0-150 pc +0.036 +- 0.014. sigma_eff = max(data sigma, SD over 32 companions-only skies).

| statistic, form | data | Newton mu_N (z) | companions mu_C (z) | TP6 + C can / alt | BL + C can / alt | TP6 words (can / alt) | BL words (can / alt) |
|---|---|---|---|---|---|---|---|
| **wide L1** | **+0.016 +- 0.014** | -0.003 (+1.3) | +0.042 (-1.8) | +0.072 / +0.079 (z_T -3.7 / -4.3; sep 2.1 / 2.6) | +0.147 / +0.154 (z_T -8.9 / -9.3) | NOT SEPARABLE / NOT SEPARABLE | BELOW IT / BELOW IT |
| wide L2 | -0.028 +- 0.022 | -0.004 (-1.0) | +0.012 (-1.8) | +0.045 / +0.051 | +0.127 / +0.131 | NOT SEPARABLE | BELOW IT |
| wide D (0-100) | +0.015 +- 0.029 | -0.001 (+0.5) | +0.034 (-0.6) | +0.075 / +0.082 | +0.146 / +0.164 | NOT SEPARABLE | BELOW IT |
| wide D2 (0-150) | +0.036 +- 0.014 | -0.001 (+2.5) | +0.056 (-1.4) | +0.089 / +0.096 | +0.160 / +0.163 | NOT SEPARABLE | BELOW IT |
| close L1 | +0.024 +- 0.011 | +0.001 (+2.0) | +0.027 (-0.3) | +0.029 / +0.026 | +0.035 / +0.028 | NOT SEPARABLE | NOT SEPARABLE |
| rise L1 | -0.019 +- 0.019 | -0.005 (-0.7) | +0.010 (-1.5) | +0.038 / +0.048 | +0.110 / +0.126 | NOT SEPARABLE | BELOW IT |
| rise L2 | -0.042 +- 0.028 | -0.007 (-1.2) | +0.011 (-1.9) | +0.041 / +0.055 | +0.117 / +0.135 | NOT SEPARABLE | BELOW IT |

(close L2 / D / D2 and rise D / D2 in `td1_results.out`; every TP6 word and every close-pool word is NOT SEPARABLE; BLc rise D
is NOT SEPARABLE, every other BL wide or rise word is BELOW IT.)

**Power (stated before the data, `td1_twins.out`).** TP6 against companions-only: sep 2.2 (canonical) / 2.7 (alt) sigma_eff in
the wide L1 limit, 1.6 / 1.9 in L2, at most 2.75 anywhere; the chance of an AT word is 0 by construction (below the 3-sigma
line). BL against companions-only:
sep 7.7 / 8.2 (wide L1), P_AT 0.96 / 1.00 on BL + C skies, false AT on companions-only skies 0 / 42 and on Newton skies 0 / 26.
The close pool cannot see either template (sep below 0.8). As information only (no word): the data's wide L1 limit lies 3.7 /
4.3 sigma_eff below the TP6 + companions calibrated limit; with sep only 2.2 / 2.7, a reading against TP6 would have a high
false-alarm rate, which is why the criteria withhold it.

## Twins and checks (mock skies only, before the data)

| check | outcome |
|---|---|
| K1 sky function = fa2_lib.sky2 (4 / 4 each), K2 star response = tr1_core (2 / 2 each), K3 TP6 factor (diff 0) | PASS |
| K4 (data run) DR4FA2's nine wide levels and D_UV reproduced (max diff 3e-17, 0) | PASS |
| TW-N: NO CLIMB 10/10; limit within 2 sigma of mu_N 10/10; no false AT 10/10 (BLc, BLa) | PASS |
| TW-C: PREDICTS / NO CLIMB 9/10; within 2 sigma of mu_C 8/10 (at the line); no false AT 10/10 | PASS |
| TW-Q1t (C x (1 + 3.56e-4 d)): not PREDICTS 10/10 (all PART, f 24-50 %) | PASS |
| TW-T BLc / BLa: AT 9/10 / 10/10; TP6c / TP6a not separable (not gating) | PASS / PASS / - |
| Second path: n-weighted central D_UV +0.0508 +- 0.0024 vs main +0.0319; tolerance 0.0180 | **FAIL** (by 0.0009) |

## Two readings, at equal strength

- **The excess and its distance trend are ordinary companions and measurement.** A standard companion population, with no
  change to gravity, puts an excess of the data's size into every distance slice of the wide pool and makes it climb, because
  Gaia catches fewer companions farther out. Over the nine slices the central model is -0.004 +- 0.005 from the data's wide
  levels, and the extrapolated zero-distance limit of the data (+0.016 +- 0.014) is below the companions-only calibrated limit
  (+0.042), with nothing left over at zero distance. On this reading the model's shortfall in D_UV and in the close-to-wide
  rise is a detail of a PROVISIONAL model: its close-pair contamination is too high (TR1 saw the same, +0.069 against
  +0.046) and is built on memory-based numbers and a detector calibrated on the 250 pc field and reused at 500 pc. Raising the
  fraction (F_hi) already reaches 68 % of D_UV, and a model whose companions hid more at large separation would fill the rest.
- **A distance-independent change of gravity sits under them.** The model does not make what the data show most clearly: at
  matched acceleration and brightness, the near-far difference is +0.074 against the model's +0.033 (3.1 sigma), and the
  rise from close to wide pairs grows with distance in the data (+0.01 to +0.09) but not in the model (about 0 everywhere).
  The close pool tracks the model's companions poorly (data flat near +0.04, model climbing to +0.11), so the companions do
  not explain the wide pairs' pattern alone. A boost depends on acceleration, so it would show in the wide pool and not the
  close pool, in every slice. The zero-distance test cannot tell a TP6-size boost from companions here (sep 2.2 / 2.7), and
  the data's limit sits between Newton (+1.3 sigma) and companions alone (-1.8 sigma); a TP6 boost under fewer companions
  than modelled would sit there too. On this reading, a model whose companions are fewer nearby and in close pairs would
  leave room for a boost of about that size.
- Neither reading is chosen. The bare law at its registered size reads BELOW IT on both footings in every powered form; that
  is a statement about the calibrated limits in this statistic, under this companion model, and nothing more.

## Caveats (all; every model assumption the trend depends on)

- **Q1 has no word**: the second path failed by 0.0009 beyond its tolerance. Its unconditioned mocks never apply the host cuts
  (orbital-motion cut, parallax consistency), so its levels run about twice the main path's; the two paths agree on the sign
  and the rising shape, not the size. That disagreement is itself a model uncertainty of order 0.02 in D_UV.
- **The model's distance dependence rests on the detector** (DR4CS1's H4, PROVISIONAL): the resolution limit 1.2 arcsec, the
  ipd window 0.15-1.2 arcsec with Delta G < 4, the resolved-triple screen G2 < 20, a Gaussian single-star RUWE by G, sigma_eff
  by G, all calibrated on the 250 pc field and used unchanged for 250-500 pc. DF shows the climb is almost entirely this
  detector; a different resolution or RUWE model would change the climb directly.
- Population numbers are DR4TR1's, PROVISIONAL and from memory (fraction 0.27-0.46 by mass; log P 5.03 +- 2.28; flat q above
  0.1; e uniform below 0.9; stability a < s / 3); the fraction scale dominates (D_UV 0.019-0.051 across 0.75-1.5).
  Companions are drawn independently of the wide orbit except for the stability cut. The blend Delta G is added to the
  catalogue magnitudes, which already contain any real blend. Cut 12 is not applied (as in the samples).
- The RUWE a close pair's own partner adds is left out (DR4TR1), which may overstate companions kept in close pairs; this is
  where the model and data disagree most (close pool).
- The model is pushed through DR4FA2's statistic with the data's cells and weights; the reference is DR4FA2's 64 Newton skies
  per sample (thermal eccentricities). Eccentricity, mass-scale or chance-pair effects that grow with distance are not
  modelled.
- Q3's extrapolations are model-calibrated, not model-free: "companions-only" means this model's companions. Slice levels
  share the 64 reference skies; D-FA2-01's slice-difference over-scatter is absorbed only through sigma_eff's floor (SD of the
  limit over 32 companion skies). The rise uses the wide slices' distances (D-TD1-01).
- TW-C's limit check passed exactly at its line (8 / 10). The power table's sep uses the median calibration sigma; each word
  uses the sky's own sigma (D-TD1-01).
- POST HOC on samples examined many times; statistical errors only.

## Files

`FROZEN_CRITERIA.md` (4efa3a75d1); `td1_lib.py`, `td1_skies.py`, `td1_twins.py`, `td1_second.py`, `td1_run.py`,
`DEPARTURES.md` D-TD1-01 (60a5f13502); `td1_checks.json`, `td1_skies.out`, `td1_twins.json/.out`, `td1_second.json`,
`DEPARTURES.md` D-TD1-02 (2e32e4967e); `td1_results.json/.out` and this file (result commit). Skies and logs in
`_external_data/dr4td1_work/` (not in git). Compute: 584 skies 201 s wall on 3 processes; twins 56 s; second path 69 s; data
run 19 s; nice 17.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. No registered label changes.
