# HIW1: red team of the HI-width -> circular-speed conversion behind UDP1's gas-rich UDG low. NO VERDICT (not FRAGILE); in substance the conversion does not explain the low

TEST lane (red team). Adopts nothing, relabels nothing, no scorecard change. kappa = 1/2 FITTED; not theory closed.
Cold dark energy is a gravitating field component, never a particle. Footings never pooled. Criteria:
FROZEN_CRITERIA.md (sha256 in CRITERIA_SHA256.txt), frozen before any corrected residual. Not blind.
Run: `python3 hiw1.py` (~25 min, one process, < 200 MB), `python3 hiw1.py --mutate`, `python3 hiw1_resolved.py`.
New download: arXiv source of Mancera Pina+2019 (1909.01363), 0.8 MB, in `_external_data/hiw1/mp2019/`.

## What was done

UDP1's prediction side is copied unchanged (HUDs: point mass at 3 r_h; FRIDA: FRD1-scaled law at R_last). The data side
V_c is rebuilt with a forward model of the HI profile: median FRIDA Sigma_HI(R/R50) profile (the galaxy's own for
FRIDA), V_c(R) = V_f (1 - exp(-R/R_t)), Gaussian turbulence sigma, asymmetric drift, W50 at 50 % of each peak; V_f is
solved so the model W50 equals Leisman's W50. HUD inclinations: random oblate discs with ALFALFA's flux-limit weight
W50^-3/4 and a face-on surface-brightness weight q_obs^beta, beta calibrated on Durbala+2020's SDSS b/a of the same
105 HUDs (fraction b/a > 0.7 = 0.343; random orientation already gives that, so beta = 0).

## Corrected class medians (dex in g, 95 % interval)

| chain | form B can. HUD (105) | form B can. FRIDA (9) | form B alt HUD / FRIDA | Newton HUD / FRIDA | MOND 1.2e-10 HUD / FRIDA |
|---|---|---|---|---|---|
| UDP1 (i 60, V = W50/2 sin i) | -0.698 | -0.376 | -0.735 / | +0.107 / | |
| central | **-0.647** [-0.732, -0.517] | **-0.395** [-0.650, -0.216] | -0.686 / -0.433 | +0.190 / +0.433 | -0.699 / -0.446 |
| most favourable corner | -0.419 [-0.530, -0.303] | -0.213 [-0.492, **-0.038**] | -0.458 / -0.251 | +0.468 / +0.672 | -0.470 / -0.264 |
| least favourable corner | -0.782 | -0.591 | | | |

Step sizes on the HUD median (one at a time, from central): inclination estimator -0.05 (i 60) to +0.02 (Durbala
per-galaxy b/a); q0 0.2-0.5 no effect at beta = 0; R_t 0.25 / 1.0 R50: -0.05 / +0.09; sigma 6 / 10: +0.00 / +0.02;
ADC off -0.06; H0 67 / 74: -0.02 / +0.03; HI flux x0.9 / x1.1: +0.03 / -0.02; helium 1.36 -0.00; M/L x0.5 / x2: +0.03 /
-0.03. FRIDA: i -+ 1 sigma: +0.05 / -0.04; R_t 1.0: +0.08. The whole conversion chain at central moves HUDs by +0.05.

**Word (both footings): NO VERDICT**, no single-element flip (not FRAGILE). Central chain: neither class reaches -0.10.
The HUD class stays below -0.10 in every corner (best upper end -0.30), so for the 105 the low stands; the frozen
"LOW STANDS" needs FRIDA too, and FRIDA's 9 reach -0.038 in the favourable corner (Durbala-type i, rising curve,
FRIDA i - 1 sigma), so the rule gives NO VERDICT.

## Red-team findings, step by step

1. Inclination: the UDP1 i = 60 deg is about right for a random, ALFALFA-weighted sample (central V_c / UDP1 V = 1.11).
   SDSS b/a shows no face-on excess. Using Hu+2023's re-measured b/a fraction (0.56 round) gives beta 0.4-0.8 and HUD
   -0.50 to -0.61. To zero the HUD median every galaxy would need sin i = 0.41 (i = 24 deg). That is the only escape, and
   it is what Lelli 2024 argues for AGC 114905 (i = 15 +- 2 with D = 68 Mpc against the measured 31 +- 2).
2. W50 vs V_f for rising curves: worth at most +0.09 dex (R_t = R50, still rising at the HI edge).
3. Turbulence: in the forward model, sigma broadening and its removal nearly cancel against asymmetric drift (sigma
   6-10: 0.02 dex). Measured UDG dispersions are lower (about 4 km/s in MP2019; 4.5-7.7 for AGC 242019), and sigma 4
   changes V by about 1 %.
4. Asymmetric drift: +0.06 dex (it is included at central).
5. Distance and mass: each step is at most 0.03 dex.

Route E (empirical, FLAGGED): McQuinn+2022 rising dwarfs with a100 W50 give K = V_res / (W50/2 sin i) = 0.79
[0.71, 0.84] (n 7). Route M gives 1.06, a 35 % difference. Read empirically, the widths over-state rotation, which
deepens the low by 0.21 dex. No SPARC dwarf (V_f <= 80, Q < 3, i >= 30) matched a Durbala position within 1 arcmin
with a consistent distance, so route E rests on McQuinn alone (deviation from the frozen plan).

Resolved curves (`hiw1_resolved.out`): at the papers' own HI inclinations the width-based V matches or exceeds the
resolved speed. Median ratio 1.19 (n 8): AGC 114905 MP2024 0.99, Shi+2021 AGC 242019 0.97, MP2019 six HUDs
0.87-1.61. The resolved speeds give form B residuals of -0.37 (AGC 242019) to -1.17. Resolved kinematics do not
recover a hidden higher rotation; they share only the inclination assumption.

## Reading

The data-side conversion moves the HUD low by between -0.08 and +0.28 dex. Empirical calibrations and resolved curves
push it lower if anything. What is left is a population-wide inclination about 30 deg lower than both random-orientation
statistics and the HI-morphology fits give. Lelli 2024 makes that argument for single objects; HIW1 finds no
population-level support for it in the b/a data. Newton is HIGH everywhere (+0.19 central). MOND with a0 = 1.2e-10
is about 0.05 dex lower than form B.

## Checks

KB1 UDP1 reproduced: -0.6982 / -0.3757 (PASS). KB2 thin, flat, sigma -> 0: W50 / 2 V sin i = 1.004 (PASS). KB3 MUTATE
nu = 1: form B = Newton to 9e-17 on the HUD rows (PASS; FRIDA rows carry FRD1's recorded law and cannot mutate, as in
UDP1). KB4 beta clipped at 0, because random orientation already gives >= the target fraction (stated, not a fit).
Caveats: one median profile shape for all HUDs; HUD R50,HI from the Wang+2016 size-mass relation x FRIDA's 0.665; SDSS
b/a of LSB discs is noisy (Hu+2023: 58 % change by > 0.1 on re-measurement); literature numbers were read from arXiv
source (MP2019) and WebFetch summaries (Shi+2021, Lelli 2024, Hu+2023), so they are PROVISIONAL.
