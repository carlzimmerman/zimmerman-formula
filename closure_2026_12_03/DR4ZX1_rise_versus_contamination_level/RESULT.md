# DR4ZX1 result: does the rise of the excess go to zero together with its level as the stars get cleaner?

**POST HOC, not blind. Information only. No weight for any registered label in either direction.** The registered DR4
wide-binary labels and DR4CS1's registered word stay UNDECIDED on both footings. kappa = 1/2 and 5.41 FITTED. Footings never
pooled (the footing enters only the TP6 reference). Rule 6 and P9 stay ADOPTED. Nothing is adopted. Nothing here says data
confirm, support, rule out or close anything.
Criteria `FROZEN_CRITERIA.md`, committed alone first (928386769a). Code and outputs 5c20dd8b8c. Departures D-ZX1-01, D-ZX1-02.
No network; inputs are the copies under `_external_data/dr4zx1_inputs/` (sha256 in `INPUTS_SHA256.txt`).

## The words

- **Canonical footing: UNDECIDED.**
- **Alt footing: UNDECIDED.**
- All three scored twins passed (TZa, TZb, TZc), so the words stand as printed. Second path PASS.

R0 (U + V, central c) = **+0.0231 +- 0.0085** (stat 0.0072, sys from the c range 0.0045), z = +2.7, 95 % upper bound +0.037.
It falls short of the 3-sigma line for RISE EXCEEDS THE LEVEL'S SHARE. It is not TRACKS: |R0| is above 2 sigma, and the upper
bound is above the TP6 reference R0 (+0.0231 canonical, +0.0275 alt). The TP6 references are what a TP6-size boost would leave
after its own level's share is subtracted; the raw TP6 rise is +0.0257 / +0.0307. By chance, the data's R0 equals the
canonical TP6 reference to four decimals.

## In plain words

Strata were made of pairs of equal separation mix, sorted by how clean their astrometry is (astrometric excess noise, image
harmonic, RUWE). In these strata the level of the excess falls steeply toward the clean end. The rise falls less. In the
cleanest two fifths (U + V) the level is +0.032 +- 0.006 and the rise +0.032 +- 0.012. Over all strata, subtracting the share
of the rise that DR4TR1's companion model ties to each stratum's level leaves +0.023 +- 0.009. That is 2.7 sigma from zero and
the size a TP6 boost would leave. The rule needs 3 sigma, so the word is UNDECIDED.

Two readings fit these numbers equally well. This lane does not choose between them.
- **Boost reading.** After the companion share comes out, a rise remains of about the TP6 size. The TZb twin (companions plus
  a TP6 boost) gives the same pattern (mean R0 +0.025).
- **Companion reading.** The remainder depends on c, and c comes from one PROVISIONAL model. If the data's companions carry
  about 0.4 of rise per unit level, the line passes through zero: the free line gives c_free = 0.40 +- 0.12, which is above
  every DR4TR1 variant (c_U at most 0.35, c_V at most 0.20), and R0_free = +0.009 +- 0.010. The remainder also sits almost
  entirely in the 250-500 pc shell (V alone +0.042 +- 0.011, U alone +0.002 +- 0.011; they differ by 2.6 sigma), and V's
  level stays at +0.05 to +0.07 even in its middle quintiles, so part of V's excess is not ranked by Q.

**The asymmetry, stated as frozen (TZd).** If part of the level is a separation-flat artefact (a velocity inflation that grows
with Q), subtracting c L takes out too much. TZd gives R0 = -0.0105 on average and reads TRACKS in 9 of 10. So a positive R0
is conservative against a flat artefact, and a TRACKS word could have hidden a boost. Here R0 came out positive. A flat
artefact does not produce that in the twin. Companions with a steeper rise per unit level than modelled would.

## Strata (Q quintile 1 = cleanest; Delta over 64 Newton skies; L = pooled 0.3-30 kAU, R = wide 2-30 minus close 0.3-2 kAU)

| Q | U: L | U: R | V: L | V: R | U + V: L | U + V: R |
|---|---|---|---|---|---|---|
| 1 | +0.019 +- 0.011 | +0.005 +- 0.022 | +0.022 +- 0.012 | +0.040 +- 0.023 | +0.020 +- 0.008 | +0.022 +- 0.016 |
| 2 | +0.009 +- 0.011 | +0.026 +- 0.022 | +0.068 +- 0.010 | +0.051 +- 0.022 | +0.039 +- 0.007 | +0.039 +- 0.015 |
| 3 | +0.007 +- 0.011 | -0.014 +- 0.022 | +0.052 +- 0.010 | +0.040 +- 0.020 | +0.030 +- 0.007 | +0.015 +- 0.015 |
| 4 | +0.043 +- 0.012 | -0.012 +- 0.025 | +0.074 +- 0.010 | +0.050 +- 0.021 | +0.061 +- 0.008 | +0.025 +- 0.016 |
| 5 | +0.148 +- 0.012 | +0.063 +- 0.026 | +0.226 +- 0.013 | +0.093 +- 0.026 | +0.184 +- 0.009 | +0.078 +- 0.019 |

About 4,660 (U) and 5,260 (V) pairs per stratum. K2: every stratum holds 19.75-20.13 % of every separation bin.

**Reading A (clean end, measured as one subset):** stratum 1, U + V: L +0.023 +- 0.008, R +0.024 +- 0.016 (U L +0.022, R +0.009;
V L +0.024, R +0.039). Strata 1+2, U + V: L +0.032 +- 0.006, R +0.032 +- 0.012 (U L +0.017 +- 0.008, R +0.021 +- 0.017; V L
+0.047 +- 0.008, R +0.043 +- 0.016). These differ from the table's row 1 in the third decimal because the subset's bootstrap
seeds and weights differ.

**Reading B (primary):** c from DR4TR1 (model only): central c_U = 0.265, c_V = 0.124. Across its 11 populations c_U runs
0.208-0.351 and c_V 0.054-0.195. R0 by population: +0.0186 (F_hi) to +0.0265 (E_lo). Without strata (all pairs), R - c L =
+0.0227 +- 0.0075 (sys 0.0049).

**Free line R = R0_free + c_free L (information):** U + V +0.0089 +- 0.0103, c_free +0.40 +- 0.12 (chi2 6.1 / 8, corr -0.71);
U alone -0.004 +- 0.014, c_free +0.41 +- 0.22; V alone +0.030 +- 0.016, c_free +0.28 +- 0.16. Most of the slope comes from
quintile 5.

## Twins (10 seeds each, on Newton skies with the real pairs' strata; reference = mean of the other 63 skies)

| twin | result | pass |
|---|---|---|
| TZa companions only (fraction per stratum tuned to the data's level trend) | TRACKS 9/10 (canonical), 10/10 (alt); mean R0 +0.0014 (SD 0.0073) | PASS |
| TZb TZa + TP6 canonical boost | not TRACKS 10/10 (EXCEEDS 3, UNDECIDED 7); mean R0 +0.0252 vs planted +0.0231 (sigma_stat 0.0071); within 2 sigma 10/10 | PASS |
| TZc pure Newton | L within 2 sigma 9/10; R0 within 2 sigma 10/10; mean R0 -0.0002 | PASS |
| TZd flat artefact growing with Q (information) | mean R0 -0.0105 (SD 0.0047); TRACKS 9/10, UNDECIDED 1/10 | (no mark) |

Kick calibration: sigma_kick log-uniform from 0.03 km/s up to 5.0 km/s in both samples. This gave planted c 0.193 for U
(target 0.265; the grid could not reach it) and 0.141 for V (target 0.124). **D-ZX1-01:** with sigma_hi tuned finely (U 4.04,
V 5.47 km/s; c 0.263 / 0.128) TZa still reads TRACKS 9/10 on both footings (information). Companion fractions per stratum
(U 0.05, 0.03, 0.02, 0.12, 0.50; V 0.06, 0.18, 0.18, 0.20, 0.72) follow the data's level trend by construction.

Second path (`zx1_check.py`: own vtilde in SI, scipy ranks, np.quantile quintiles, own medians, own Newton means, own
bootstrap): R0 +0.0232 +- 0.0073 against the main path's +0.0231 +- 0.0072. PASS.
K1 (unstratified pools against DR4UX1, with ASX1's skies): U close +0.0374, wide +0.0518; V close +0.0584, wide +0.1085,
all within 0.004 of DR4UX1. PASS. K3 (c values) PASS.

## Secondary readings (information)

| proxy alone (quintiles at fixed s) | R0 (central c) | L by quintile (U + V) | R by quintile (U + V) | free line R0_free, c_free |
|---|---|---|---|---|
| astrometric_excess_noise | +0.027 +- 0.009 | +0.036 +0.030 +0.035 +0.044 +0.184 | +0.043 +0.039 +0.014 -0.003 +0.098 | +0.007 +- 0.011, 0.48 |
| ipd_gof_harmonic_amplitude | +0.025 +- 0.009 | +0.033 +0.044 +0.050 +0.059 +0.156 | +0.024 +0.034 +0.006 +0.041 +0.082 | +0.004 +- 0.012, 0.49 |
| RUWE | +0.017 +- 0.009 | +0.028 +0.027 +0.048 +0.055 +0.164 | +0.018 +0.038 +0.007 +0.008 +0.075 | -0.004 +- 0.012, 0.50 |
| fainter star's G | +0.022 +- 0.009 | +0.020 +0.039 +0.067 +0.095 +0.109 | +0.036 +0.027 +0.007 +0.028 +0.069 | +0.007 +- 0.016, 0.40 |

TWV1's I2 cut (ipd_gof_harmonic_amplitude < 0.15 on both stars) copied onto U and V: kept, U + V: L +0.040 +- 0.005, R +0.026
+- 0.010 (U 11,497 pairs: L +0.024, R +0.008; V 12,286 pairs: L +0.057, R +0.048). Removed, U + V: L +0.088 +- 0.005, R
+0.067 +- 0.012.

In every view the same pattern appears. With the model's c, a remainder of +0.017 to +0.027 is left. With a free slope of
0.40-0.50, the remainder is consistent with zero.

## Caveats (all)

- POST HOC and not blind: ASX1 had printed the tercile level trends of these proxies. DR4UX1 had printed V's RUWE-third rises.
- c comes from one PROVISIONAL forward model (DR4TR1: population numbers from memory, hand-set brackets, a detector model that
  leaves out close pairs' partner light; its own word was NO WORD). The c range used as the systematic covers only its
  variants. The data's free slope (0.40 +- 0.12) lies above that range. The rule also assumes that c is the same in every
  stratum, and the strata may select different companion types.
- U and V disagree in R0 by 2.6 sigma; the remainder is a V-sample feature in this statistic. V lacks the R_chance cut
  outside 2-30 kAU (D-UX1-01; close bins carry little chance contamination). Cuts 12 and 15 are not applied in either sample.
- The twins plant on Newton skies after conditioning (no re-conditioning), the companion plant is an isotropic kick model
  tuned to c (not DR4TR1's orbits), and the TP6 plant is a per-bin factor from DR4UX1's V shape used for both samples.
- TZd shows the rule's asymmetry: a flat artefact pulls R0 down. TRACKS is therefore not evidence against a boost, and a
  positive R0 is not evidence for one, because companions with a steeper c also leave a positive R0.
- r_b is measured against thermal-eccentricity Newton. Statistical errors plus the c systematic only. The skies are ASX1's 64
  per sample (seeds differ from DR4UX1's).

## Files

`FROZEN_CRITERIA.md` (928386769a); `zx1_run.py`, `zx1_results.out/.json`, `zx1_strata_cells.npz`, `zx1_check.py/.out`,
`INPUTS_SHA256.txt`, `DEPARTURES.md` (5c20dd8b8c); this file. Inputs (not in git): `_external_data/dr4zx1_inputs/`. Compute:
main run under 2 minutes, second path 3 s, one process at nice 17.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. No registered label changes.
