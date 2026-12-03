# DR4FR1 result: is there a magnitude-dependent proper-motion frame term in the Gaia DR4 wide-binary pairs?

**POST HOC, information only. No registered word changes in either direction.** The registered 250 pc labels and DR4CS1's
registered word stay UNDECIDED on both footings. kappa = 1/2 and 5.41 FITTED (the fit's normalisation below is the pipeline's
nuisance factor, a different quantity). Footings never pooled. Rule 6 stays ADOPTED. Nothing is adopted. Nothing here says data
confirm, support, rule out or close anything. Criteria: `FROZEN_CRITERIA.md`, committed alone first (20c996ee28), before any
proper motion of these pairs was read. Code and outputs: 48d2adf595. Departures D-FR1-01..04 (`DEPARTURES.md`).

## The words

- **Frame word (combined U + V, 0.3-30 kAU): UNDECIDED.** The frozen rule needs every boundary class under 2 sigma for NOT PRESENT.
  X13 (bright star G < 13, faint star G >= 13) has a rotation at **2.06 sigma** (it just misses the line), and one same-side
  control (SS2, both stars 13-16) has a constant mean difference at 2.9 sigma. Nothing comes near the 5 sigma needed for PRESENT.
  The power condition holds by a wide margin: a 0.03 mas/yr term along any axis would read about 15 sigma.
  Information: each sample alone reads FRAME TERM NOT PRESENT (U: boundary max 1.5 sigma; V: 1.9 sigma).
- All four twins bite (TW-ROT, TW-0, TW-ISO, TW-MUT), and the second path passes, so the word stands as printed.
- **EXCESS word: none** (it is defined only if the frame term is PRESENT). The impact was computed as information (D-FR1-03).

**In plain words.** The idea was that Gaia measures bright and faint stars in slightly different proper-motion frames, so a pair
with one star on each side of a magnitude boundary would carry a spurious relative motion. If so, the bright-minus-faint
difference, averaged over many pairs, would show a rotation pattern on the sky. It does not, at the size that would matter. Across
the G = 13 boundary the fitted rotation is 0.006 +- 0.002 mas/yr, about 0.004 km/s at 150 pc and 0.011 km/s at 375 pc. The
unexplained added velocity is about 0.10 km/s per axis, roughly ten times more than any frame term these data allow. Taking the
fitted term out changes the flat offset, the rise with separation, gamma-hat and DR4BF1's brightness pattern by about nothing.
The word is UNDECIDED and not NOT PRESENT only because the X13 rotation sits at 2.06 sigma, just over the frozen 2 sigma line. That
is a statement about a term of a few microarcseconds per year, not about anything big enough to make the excess.

## Coherence fits (combined U + V, 0.3-30 kAU; constant and rigid rotation; sandwich errors; 200 sign flips)

omega = the spin of the faint star's frame relative to the bright star's, ICRS axes, mas/yr. The flip means are 2.6-3.3 for 3 dof,
so no error inflation was needed.

| class | n | constant (a*, d) | sigma | omega (x, y, z) | abs(omega) | km/s at 150 / 375 pc | sigma (p_flip) |
|---|---|---|---|---|---|---|---|
| X11 | 8,028 | +0.0019, -0.0012 (+- 0.003) | 0.3 | +0.0079, -0.0005, -0.0026 (+- 0.0037) | 0.0083 | 0.006 / 0.015 | 1.3 (0.19) |
| **X13** | 17,806 | +0.0018, -0.0017 (+- 0.0016) | 1.0 | **+0.0057, +0.0005, -0.0023 (+- 0.0020, 0.0019, 0.0019)** | **0.0061** | **0.004 / 0.011** | **2.1 (0.04)** |
| X16 | 16,185 | +0.0003, -0.0028 (+- 0.0017) | 1.2 | +0.0023, -0.0005, -0.0019 (+- 0.002) | 0.0030 | 0.002 / 0.005 | 0.5 (0.62) |
| SS0 (both < 11) | 1,244 | -0.0055, -0.0075 (+- 0.014) | 0.2 | -0.018, -0.020, +0.006 (+- 0.017) | 0.027 | 0.019 / 0.048 | 0.8 |
| SS1 (11-13) | 2,675 | -0.0043, +0.0052 (+- 0.004) | 1.1 | -0.0036, +0.0011, +0.0059 (+- 0.005) | 0.0070 | 0.005 / 0.012 | 0.5 |
| SS2 (13-16) | 11,533 | +0.0031, **+0.0050** (+- 0.0018) | **2.9** | +0.0013, -0.0007, -0.0038 (+- 0.002) | 0.0041 | 0.003 / 0.007 | 1.0 |
| SS3 (16-17) | 3,725 | -0.0029, +0.0010 (+- 0.0036) | 0.4 | -0.0034, -0.0004, +0.0025 (+- 0.0044) | 0.0042 | 0.003 / 0.008 | 0.2 |
| STRADDLE | 30,435 | +0.0011, -0.0018 (+- 0.0012) | 1.2 | +0.0035, -0.0003, -0.0019 (+- 0.0015) | 0.0040 | 0.003 / 0.007 | 1.6 |
| SAME | 19,177 | +0.0010, +0.0041 (+- 0.0015) | 2.4 | -0.0004, -0.0006, -0.0014 (+- 0.0018) | 0.0016 | 0.001 / 0.003 | 0.2 |

Per sample (`fr1_fit.out`): X13 rotation is 0.0084 +- ~0.005 mas/yr (0.7 sigma) in U and 0.0059 +- ~0.002 (1.8 sigma) in V. The
x component is the same sign in every boundary class and both samples (+0.003 to +0.009 mas/yr); this is information only.
The boundary scan (B = 12-14) gives abs(omega) 0.003-0.006 mas/yr, 0.9-1.8 sigma everywhere. No step appears at any magnitude.
Rotation plus glide (6 parameters): no class above 2.1 sigma. Extending to 0.3-100 kAU gives X13 0.0061 mas/yr, 2.7 sigma
(information only).
A rough two-sigma upper bound on a G = 13 frame spin is about 0.010 mas/yr, which is 0.007 / 0.018 km/s at 150 / 375 pc.
The hypothesis needed 0.05-0.1 mas/yr.

## Where the excess lives (no correction)

r_b excess over 64 conditioned Newton skies (the 'all' reference reproduces DR4SX1's exactly and DR4UX1's exactly, K2):

| sample | class | close 0.3-2 kAU | wide 2-30 kAU | 0.3-30 kAU | rise |
|---|---|---|---|---|---|
| U | STRADDLE (15,123) | +0.053 +- 0.008 | +0.051 +- 0.010 | +0.052 +- 0.007 | -0.002 +- 0.013 |
| U | SAME (8,401) | +0.013 +- 0.010 | +0.062 +- 0.016 | +0.027 +- 0.009 | +0.049 +- 0.019 |
| U | X13 / not X13 | +0.032 / +0.042 | +0.026 / +0.080 | +0.030 / +0.053 | -0.006 / +0.038 |
| V | STRADDLE (16,194) | +0.075 +- 0.010 | +0.106 +- 0.009 | +0.093 +- 0.007 | +0.031 +- 0.013 |
| V | SAME (11,224) | +0.038 +- 0.011 | +0.104 +- 0.012 | +0.067 +- 0.008 | +0.066 +- 0.016 |
| V | X13 / not X13 | +0.066 / +0.056 | +0.087 / +0.120 | +0.080 / +0.089 | +0.021 / +0.064 |

STRADDLE minus SAME, close pool: +0.040 +- 0.013 (U, z 3.0) and +0.037 +- 0.015 (V, z 2.5), about +0.039 +- 0.010 combined. Wide
pool: -0.011 +- 0.019 and +0.002 +- 0.015. So the extra in straddling pairs is a CLOSE-pair excess (0.3-2 kAU) with no sky
coherence. At 2-30 kAU the two classes read the same. The X13 class carries LESS wide excess than its complement (z -3.0 in U,
-2.4 in V), the opposite of what a frame term at G = 13 would produce.

gamma-hat (registered catalogues, against 64 conditioned Newton mocks per class; F = normalisation free, K = fixed at the full
catalogue's value), STRADDLE - SAME: 250 pc -0.148 +- 0.095 F / -0.077 +- 0.064 K (canonical), -0.136 / -0.077 (alt); shell +0.097
+- 0.065 F / +0.047 +- 0.044 K (canonical), +0.091 / +0.039 (alt). X13 - notX13: 250 pc -0.049 F / -0.125 K (canonical),
-0.106 / -0.165 (alt, K at z -2.5); shell +0.095 F / 0.000 K (canonical), +0.118 / +0.014 (alt). The signs change between samples,
and all are within 2 sigma except the 250 pc alt K entry (z -2.5, in the direction opposite to a frame-term excess). Per-class
values are in `fr1_gamma.out`.

## Impact (information: the combined X13 rotation removed from the X13 pairs)

Median change in v_perp: 0.002 km/s (U) and 0.005 km/s (V).

| quantity | before | after | share removed |
|---|---|---|---|
| flat offset (0.3-30 kAU r_b excess), U / V | +0.0432 / +0.0863 | +0.0430 / +0.0866 | +0.5 % / -0.4 % |
| flat offset, combined U + V | +0.0635 | +0.0636 | about 0 |
| rise (wide - close), U / V | +0.0168 / +0.0465 | +0.0171 / +0.0471 | -2 % / -1 % |
| 250 pc vs shell, wide pool | 0.0526 | 0.0532 | -1 % |
| gamma-hat F, 250 pc can / alt | 1.1375 / 1.1500 | 1.1375 / 1.1500 | 0 |
| gamma-hat F, shell can / alt | 1.0500 / 1.0450 | 1.0550 / 1.0500 | grows by one-two grid steps |
| DR4BF1 middle - bright, 250 pc can / alt | +0.315 / +0.283 | +0.315 / +0.258 | 0 / 9 % |
| DR4BF1 middle - bright, shell can / alt | +0.060 / +0.090 | +0.083 / +0.108 | grows |

DR4BF1's tercile values were reproduced exactly before the correction. The gamma-hat changes are a few 0.0025 grid steps
in either direction, which is fit-grid jitter. None of the five quantities moves by a meaningful share.

## Twins and checks

- TW-ROT (0.05 mas/yr planted on X13 pairs): the mean recovered vector (+0.0286, -0.0290, +0.0291) matches the planted
  (+0.0289, -0.0289, +0.0289), the median size is 0.0503, and the median significance is 25.7 sigma: BITES. The word read PRESENT
  in only 15 of 20 realisations, because a same-side control crossed 2 sigma by chance in 5. With eight control tests at
  2 sigma, the frozen PRESENT rule is strict.
- TW-0 (nothing planted): PRESENT 0 / 20, X13 under 2 sigma in 19 / 20: BITES. TW-ISO (the companion recipe, 0.10 km/s per axis
  isotropic on a random half): PRESENT 0 / 20, X13 under 2 sigma in 19 / 20, so it is not read as a frame term: BITES. TW-MUT
  (planted on X13 and on same-side SS2): not PRESENT 20 / 20, the control catches it: BITES.
- Second path (3D cross products, least_squares, 200-pair bootstrap): points identical, bootstrap sigmas within 2-15 %: PASS.
- K1: the recomputed v_perp equals the catalogue's exactly (U, V and both registered catalogues). K2: the Newton references
  reproduce DR4SX1's and DR4UX1's exactly.

## Caveats

- A rigid rotation and a constant are the only frame-term shapes tested (plus glide as information). A magnitude-dependent
  proper-motion term that varies on smaller sky scales, depends on colour or scan geometry, or acts as extra NOISE (errors
  under-stated in one magnitude range) rather than a coherent offset is not tested. An under-stated error would raise |Delta mu|
  without any mean pattern. That is the shape the close-pair STRADDLE excess has.
- The close-pair STRADDLE excess (+0.039 +- 0.010 in r_b, about 4 sigma combined) is new information but has no cause assigned.
  Straddling pairs are also the pairs with the largest brightness contrast and mass ratio. Close pairs have small angular
  separations, where a bright neighbour can disturb the faint star's astrometry. This lane cannot tell these readings apart.
- The PROVISIONAL statements about earlier Gaia releases (criteria section 1) were not checked against the literature here.
- The SS2 constant (+0.005 mas/yr in declination, 2.9 sigma) is a real-looking but tiny term (0.003-0.009 km/s). It is the reason
  the frozen rule prints UNDECIDED rather than NOT PRESENT.
- Sample V was a sha256-verified copy of DR4UX1's build (D-FR1-04). V's 30-100 kAU pairs lack the chance-alignment cut, which is
  why the word fits use 0.3-30 kAU.
- Statistical errors only. Weights follow the criteria; validity rests on the sandwich errors and the sign flips.
