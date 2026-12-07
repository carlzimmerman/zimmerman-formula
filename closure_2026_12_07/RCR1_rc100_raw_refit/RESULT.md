# RCR1 RESULT: RC100 with halo-free baryons and the law, no NFW halo

**Step 1 (data): GO on Table B1.** RC100's per-galaxy curves are not public. Its halo-free baryon prior is public:
SED M*, plus gas from the Tacconi et al. 2020 scaling (needs z and the main-sequence offset, both in Table B1).
**Canonical (a0 9.3603e-11) and alt (1.1312e-10): G1 LAW CONSISTENT AT R_e (z -1.12 / -1.30). G2 (constant vs
E(z) a0) NOT EVALUABLE. G3 (law vs LCDM prediction) NOT EVALUABLE.** The planted-rise twin was NOT caught, so the
D_diff grader is not trusted on either footing.

TEST lane. Criteria `RCR1_CRITERIA.md` (ffbdb1734b), committed alone first. Code, split and controls ca01747523,
before the read. One read: `rcr1.py score` -> `score.out`, `rcr1.json` (`score.lock` refuses a second run). Twin:
`rcr1.py mutate` -> `rcr1_MUTATE.out`, `rcr1_MUTATE.json`. No departures. Not blind to RCZ1's f_DM numbers or one
outcome row (disclosed in the criteria).

## What was compared
Observed: Table B1 V_circ(R_e). This is the total circular speed at R_e, which the rotation curve pins whatever halo
the data team assumed. It includes their pressure-support correction. Predicted from halo-free baryons
M* + M_gas(Tacconi 2020) at the table R_e (mostly HST-fixed), thin exponential disc + Hernquist bulge, with:
- the standing law nu = 1/2 + sqrt(1/4 + 1/y), a0 constant (p = 0) or a0 E(z) (p = 1);
- LCDM as a prediction: Moster 2018 Table 8 SMHM inverted at z, Dutton & Maccio 2014 c(M, z), uncontracted NFW,
  on the same baryons.
r = log10 V_obs - log10 V_pred. Negative r means the model predicts too much speed.

## Known-answer controls: ALL PASS (`controls.out`)
K0 reproduces RCZ1 (canonical D_abs p=0 +0.0690, alt D_diff p=1 -0.0961, exact). K1 gas scaling by hand. K2 NFW
V(R200) = V200. K3 SMHM inversion round trip 2e-15 dex. K4 law limits.

## The read (z = D / sigma_tot; sigma_tot = bootstrap (+) registered systematics)
| footing | model | D_abs | sigma_tot | z | D_diff | sigma_tot | z | chi2/N |
|---|---|---|---|---|---|---|---|---|
| canonical | law p=0 | -0.060 | 0.053 | -1.12 | -0.066 | 0.041 | -1.61 | 1.29 |
| canonical | law p=1 | -0.102 | 0.049 | -2.09 | -0.086 | 0.037 | -2.33 | 1.89 |
| canonical | LCDM | -0.085 | 0.048 | -1.76 | -0.075 | 0.041 | -1.86 | 1.66 |
| alt | law p=0 | -0.068 | 0.052 | -1.30 | -0.063 | 0.040 | -1.57 | 1.35 |
| alt | law p=1 | -0.113 | 0.048 | -2.36 | -0.086 | 0.037 | -2.35 | 2.08 |
| alt | LCDM | -0.085 | 0.048 | -1.76 | -0.075 | 0.041 | -1.86 | 1.66 |

## Why G2 and G3 have no word
Mock controls (200 per planted model, real errors) use the real read's sigma_tot, which the registered systematics
dominate (0.047-0.052 dex on D_abs; the bootstrap is 0.012). Under a planted law p = 0, the median |z| of the p = 1
model is 0.81 canonical / 0.93 alt on D_abs, against a required 2. Under planted LCDM, the law's median |z| is
0.50 / 0.33. So with these systematics the three models cannot be told apart, even in mocks. The real read would
have said "constant a0 stands, Hubble-tied does not" on both statistics and both footings (p = 1 sits at |z| 2.1-2.4,
p = 0 at 1.1-1.6). That is printed and not graded.

## MUTATE (planted rise, +0.06 dex at z >= 1.5): NOT CAUGHT
D_diff(p = 0) goes from -0.066 to -0.006 (z -0.14) canonical, and from -0.063 to -0.003 (z -0.08) alt. The rise
cancels the real fall instead of reading as a rise. That is a design flaw of the frozen twin: it planted onto the
real data, not onto a mock. And 0.06 dex is under 2 sigma_tot (0.08) anyway. By the frozen rule, the D_diff words
are NOT EVALUABLE (they already were, through the controls).

## Information rows (no words)
| row | canonical D_abs / D_diff | alt D_abs / D_diff |
|---|---|---|
| table's kinematic M_baryon (NFW-fit baryons), law p=0 | -0.008 / -0.036 | -0.017 / -0.033 |
| nu_RAR kernel | -0.052 / -0.064 | -0.061 / -0.061 |
| B/T = 0 | -0.040 / -0.069 | -0.048 / -0.066 |
| spherical geometry | -0.040 / -0.062 | -0.048 / -0.060 |
| Planck distances | -0.045 / -0.065 | -0.053 / -0.062 |
| LCDM, M200c = 0.85 M_vir | -0.081 / -0.076 | same |

Median log(M_baryon_kin / M_bar_free) = -0.12 dex. It is 0.056 dex lower at z >= 1.5 than at z < 1.5.

## Readings of what is there (equal strength)
- **Law reading.** With halo-free baryons and no halo, the law's speed at R_e is inside the registered systematics on
  both footings (0.06-0.07 dex high, z -1.1 / -1.3). It is the closest of the three models on every statistic.
- **Baryon-prior reading.** Every model predicts too much speed, and more so at high z (D_diff -0.07 to -0.09 for all
  three). The NFW joint fit pulled the baryons 0.12 dex below this same halo-free prior, and 0.06 dex further at
  z >= 1.5. Fed those kinematic baryons, the law sits at -0.01 / -0.02. So the RC100 baryon masses the data team
  quote are lower than their own SED + gas prior. The high-z excess points at the gas scaling, or the SED masses at
  z ~ 2, as much as at any gravity law. The answer to RCZ1's worry: replacing the NFW-fit baryons moves the law's level
  by about 0.05 dex and its redshift shape by about 0.03, as RCZ1 RESULT:82-83 estimated. It does not change any word.
- **Data-team assumptions still inside.** V_circ includes the Burkert 2010 pressure correction. R_e is partly
  kinematic (methods B and C). B/T comes from method A's kinematics. HI is neglected.

## What it would take to grade G2 / G3
Per-galaxy 1D curves (not public), or tighter baryon systematics (gas-scaling zero point 0.20 and SED 0.10 dex
dominate). A cube-level refit is possible for about 78 of 100 galaxies from the public KMOS3D (3.2 GB) and SINS AO
(3.8 GB) cubes, as a lane of its own (see `FETCH_LOG.md`).

## Lean
`RCR1.lean` checks every word from the printed z and control medians (hundredths, `decide`, no sorry, no axiom). From
`fable_independent_2026/lean_2026`: `lake env lean ../../closure_2026_12_07/RCR1_rc100_raw_refit/RCR1.lean` exits 0
(`RCR1_lean.out`). `RCR1_MUTATE.lean` claims the planted rise was caught, and it exits 1 as it must
(`RCR1_MUTATE_lean.out`).

kappa = 1/2 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
