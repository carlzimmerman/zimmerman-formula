# ORI1 RESULT (2026-12-09): is G10c's HUD deficit gravity, or deprojection and mass model?

**Verdict: PARTIAL / PARTIAL** (canonical / alt) in substance. By the letter the word is NOT EVALUABLE, because the
frozen K1 tolerance (0.03) failed on its single planted catalogue (-0.051, interval [-0.140, +0.077] around 0). Averaged
over 30 planted catalogues (post hoc) the method's bias is -0.028 +- 0.010, inside the tolerance.

In plain words:
- **Geometry is part of the deficit, but not all of it.**
- **The mass model is not part of it.**
- **The axis-ratio trend is not evidence of a deprojection error.**

Details:
- Dropping per-object inclinations and fitting the HUD population as randomly oriented, selected, law-obeying discs
  lifts the HUD deficit from -0.51 / -0.55 to **-0.20 / -0.23**. That is the most favourable case: every HI disc tilted
  like its optical body.
- The data do not support that case. The width-to-law ratio falls with optical roundness only half as steeply as
  aligned discs predict. Calibrated on that slope (post hoc), about half the HI discs follow the optical tilt, and the
  orientation-free deficit is **about -0.41 / -0.44** (range -0.26 to -0.56).
- A disc mass model in place of the point mass deepens the deficit slightly (-0.53 / -0.57), the wrong way.
- No frozen recipe brings the HUDs above -0.10 on both footings. The closest is the rising-curve bracket,
  -0.105 / -0.142.

What this lane is: TEST lane. Criteria `FROZEN_CRITERIA.md` committed and pushed alone before any code (origin
fd167565a6). Code committed before its first run. Not blind. Departures D1-D5 in `DEPARTURES.md`. Adopts nothing and
changes no gate word (that is Carl's decision). Footings never pooled. kappa = 1/2 and 5.41 FITTED. Cold dark energy is
a gravitating field component, never a particle. No network; no raw data used beyond RAW10's committed tables.

## Controls

| check | result |
|---|---|
| K0 RAW10 rows | -0.5063 / -0.5445 vs -0.507 / -0.545: PASS |
| K0b HIW1 random-orientation central, from its table (D2) | -0.6466 vs -0.647: PASS |
| K1 planted law-obeying catalogue (aligned, selection on) | -0.051 [-0.140, +0.077], KS p 0.83: **FAIL by the 0.03 letter**. Post hoc, 30 plants: T1 -0.028 +- 0.010; RAW10's per-object chain +0.03 +- 0.007 (`ori1_k1_posthoc.out`) |
| K1 first run | +0.149, from a plant bug (D5): the planted surface brightness did not follow the planted tilt. Control only; fixed before any T1 line was read |
| K2 ring solver vs Freeman's thin disc, 1-6 h | within 0.7 %: PASS |
| S175 method control (153 SPARC, u = V sin i / V_law, i >= 30) | -0.034 / -0.067: PASS |
| MUTATE a0 x10 | T1 central -0.196 -> -0.667, S175 fails (-0.49): the grader responds |
| Lean | `ORI1.lean` 40 cell theorems + the word, exit 0; `ORI1_MUTATE.lean` (word flipped) exit 1 |

## T1 orientation-free population test (`ori1.out`)

Observable: u = W50 / (2 V_law(R_meas)), with no inclination used. The model uses random discs (cos i uniform) and
HIW1's HI-profile forward model (turbulence, asymmetric drift, W50 at 50 % of each peak, instrument FWHM 11 km/s for
our raw W50). It is weighted by the modelled selection:
- ALFALFA's flux-limit volume W50^(-3/4);
- Leisman's mu_g(0) >= 24 and r_eff >= 1.5 kpc, with surface brightness ∝ 1/q(i).

Delta_T1 is the shift that puts the median PIT at 0.5.

| HUD recipe (n 91) | canonical | alt |
|---|---|---|
| per object (K0, RAW10) | -0.507 | -0.545 |
| **T1 central** (HI aligned with optical, sigma 6) | **-0.196 [-0.309, -0.090]** | **-0.233 [-0.347, -0.128]** |
| sigma 5 / 8 / 10 | -0.183 / -0.219 / -0.247 | -0.221 / -0.256 / -0.286 |
| r_eff circularised | -0.195 | -0.233 |
| Leisman W50, no instrument term | -0.236 | -0.273 |
| rising curve rt 0.5 R50 | **-0.105** [-0.193, +0.005] | -0.142 [-0.231, -0.034] |
| q0 0.2 / 0.5 in the selection | -0.167 / -0.316 | -0.204 / -0.354 |
| Durbala SDSS b/a for the face-on SB | -0.298 | -0.335 |
| **HI tilt independent of optical** (flux weight only) | **-0.656** | **-0.693** |
| no selection at all | -0.717 | -0.754 |
| T1 + T2 disc g_bar | -0.197 | -0.235 |

Other samples:

| sample | T1 central | per object |
|---|---|---|
| FRIDA (9) | -0.003 [-0.49, +0.59] / -0.040 | -0.346 / -0.384 |
| S14 (SPARC D) | -0.186 [-0.40, -0.11] / -0.223 | -0.130 / -0.168 |
| S14 (our D) | -0.336 / -0.369 | -0.237 / -0.274 |

Even at the fitted level, the aligned model's shape is poor: AD p 0.008 / 0.007.

Why the result hangs on alignment: the HUDs sit just below Leisman's surface-brightness cut, so only near-face-on
optical bodies get in. If the HI disc shares that tilt, its widths are expected to be narrow, and narrow widths are
what is observed. If the HI tilt is independent, the widths should be about 0.66 dex (in g) wider than observed.

## T3 axis-ratio trend: real, but not a deprojection error

- rho(Delta, q) is +0.42 at q0 0.30 and stays at every q0 0.3-0.6 (+0.34 to +0.43, p <= 0.001), for both the point
  mass and the T2 disc. Binned medians at q0 0.30: -0.45 / -0.65 / -0.69 / -0.44 / -0.02 (q < 0.45 ... >= 0.90).
  **No q0 removes it.**
- Law-obeying simulated catalogues with the real q noise make the same trend, and a larger one:
  - aligned: rho(Delta, q) +0.52 to +0.72;
  - independent: +0.73 to +0.88.
  Noisy q near 1 maps to tiny i and large V. The trend is what per-object deprojection of noisy axis ratios does, so it
  cannot by itself point to a wrong deprojection.
- The informative statistic is rho(u, q), which uses no inclination. Observed: **-0.33**. Aligned discs give -0.79 to
  -0.56; independent discs give -0.22 to +0.22. **Neither fits.** Optical roundness only partly traces the HI tilt.
- FRIDA (9 with SDSS b/a):
  - i_opt vs i_HI: rho +0.69;
  - but the three roundest optical bodies (b/a 0.95-0.99, i_opt 10-19 deg) have HI tilts of 27-43 deg;
  - Delta(i_HI) does not depend on b/a (rho +0.03);
  - FRIDA's i_HI median is 43 deg (isotropic: 60).

Post hoc mixture (`ori1_mix_posthoc.out`, information only):

| fraction of HI discs aligned | Delta_T1 canonical | simulated rho(u, q) |
|---|---|---|
| 0.25 | -0.564 | -0.16 [-0.34, +0.01] |
| 0.50 | **-0.406** [-0.495, -0.309] | **-0.31** [-0.51, -0.07] |
| 0.75 | -0.262 | -0.46 [-0.61, -0.30] |

Alt runs 0.04 lower. A 0.05 dex intrinsic V scatter does not change rho. The observed -0.33 picks about 0.5
(about 0.3-0.8), so the data-calibrated orientation-free deficit is **about -0.41 / -0.44**.

## T2 enclosed mass

Recipe: a thin gas disc (FRIDA median Sigma_HI shape, Wang+2016 R50) plus a thick stellar exponential, at R_meas = 3 a_h.
At that radius the disc's in-plane pull exceeds the point mass's (g_bar ratio 1.21 HUD, 1.27 FRIDA, 1.15 S14,
1.18 AGC 114905), so the deficit deepens.

| sample | point mass | disc recipe | brackets |
|---|---|---|---|
| HUD | -0.507 / -0.545 | -0.533 / -0.570 | exponential gas -0.513; stellar z 0.15 / 0.5 h -0.534 / -0.532 |
| FRIDA | -0.346 / -0.384 | -0.371 / -0.408 | own measured Sigma_HI -0.345 / -0.383 |
| AGC 114905 | -0.996 | -1.034 | |

SPARC like for like, all 3168 points:
- rotmod baseline rms 0.179;
- this recipe 0.365, **outside** the scaled line 0.210;
- the record's HUD recipe (point mass at R) 0.533, median -0.09 / -0.12.

So neither simple recipe reproduces SPARC's real mass models. The point mass is the worse of the two. The HUD baryon
recipe is not a like-for-like twin of SPARC's, but making it more disc-like moves the HUDs the wrong way.

## LCDM on the same rows

| reading | LCDM, 8 combinations (R1-R4 x NFW / DC14) |
|---|---|
| point mass (LAW2) | -0.42 to -0.55 |
| disc g_bar | -0.43 to -0.55, unchanged |
| orientation-free, aligned | **-0.105 to -0.223** (R1+NFW -0.170) |

The orientation-free lift is the same size for LCDM as for form B (about +0.3 dex). With the about 50 % aligned mixture
it would sit near -0.3 to -0.4. **G10c stays a SHARED FAIL under every geometry and mass recipe here.** LCDM's
combinations range from 0.09 dex closer to the line than form B's -0.20 to 0.03 dex further, inside the intervals. Geometry does not separate
the two pictures.

## Reading (no word change)

1. About 0.1 dex of the -0.51 deficit is plausibly geometry. Per-object deprojection from optical axis ratios assumes
   the HI disc shares the optical tilt, and the data say that holds for about half of them. The full 0.3 dex lift
   needs every HI disc aligned, which rho(u, q) rejects.
2. The surface-brightness selection is the hinge. Without it, or with independent tilts, the deficit is -0.66 to
   -0.72. The selection model (thresholds 24 mag and 1.5 kpc, SB ∝ 1/q) is a frozen bracket. Leisman's exact SB
   definition was not re-derived.
3. The mass model is not the cause. The point mass slightly understates g_bar at 3 a_h for these discs.
4. The q trend Carl's session found is real, and law-obeying catalogues make it too. It is a symptom of noisy
   deprojection, not proof that the deprojection is wrong.
5. FRIDA's orientation-free reading (-0.00 / -0.04, n 9, interval +-0.5) is too weak to grade. It points the same way:
   the measured i_HI can sit below isotropy without making the per-object deficit go away.
6. The decisive data remain resolved HI kinematics (HI tilt and rotation per galaxy, the HI105 plan), not more
   optical axis ratios.

## Files

| file | content |
|---|---|
| `FROZEN_CRITERIA.md` | the frozen criteria |
| `DEPARTURES.md` | D1-D5 |
| `ori1.py` | `nice -n 15 python3 -B ori1.py [--mutate]` (several minutes each) |
| `ori1.out`, `ori1.json`, `ori1_MUTATE.out`, `ori1_MUTATE.json` | results |
| `ori1_k1_posthoc.py`, `ori1_k1_posthoc.out` | post hoc: K1 bias over 30 plants |
| `ori1_mix_posthoc.py`, `ori1_mix_posthoc.out` | post hoc: aligned-fraction mixture |
| `ori1_lean.py`, `ORI1.lean`, `ORI1_MUTATE.lean` and their `.out` | Lean certificate |

kappa = 1/2 and 5.41 FITTED. Adopts nothing; changes no gate word.
