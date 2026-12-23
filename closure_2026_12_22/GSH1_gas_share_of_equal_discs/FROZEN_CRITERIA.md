# GSH1 FROZEN CRITERIA: do discs of equal ordinary mass turn equally fast, however much of it is gas?

Written 2026-12-22, committed before any forecast was set beside a speed of this sample. TEST lane. INFORMATION ONLY: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED.
Footings (canonical a0 = 9.36e-11, alt 1.13e-10 m/s^2) are never pooled.

## 1. Why this can decide where numbers could not

DSC1 and DSC2 ended in a tie, because the level, the bend and the spread of the relation can all be shifted by star-mass errors or by the choice of halos. Gas share cannot. For the law only the ordinary matter counts: stars or gas, a disc of given mass and ring turns at one speed. Halos whose mass goes with STAR mass say otherwise: of two discs of equal ordinary mass the gas-rich one has fewer stars, a lighter halo, and turns slower.

## 2. Known before writing

- DSC2's blind reader found, after the fact, in ALFALFA: the law's miss runs from about -0.02 dex in gas-poor to -0.09 in gas-rich discs of one mass. APF1's blind reader: -0.15 +- 0.05 per unit of gas share in Apertif. On SPARC and the DSC1 ladder the law's misses showed no link with gas share.
- So the direction is known from other galaxies. This sample is new: no lane has used these widths for a forecast.
- **Expectation:** the law BREAKS, by about -0.1 dex per factor ten in gas over stars; count halos nearly the same; Moster, Behroozi and lensing halos lie nearer.

## 3. Data

FASHI DR2 (FAST telescope), only sources ALFALFA did not list; atlas light, tilt and star mass as in DSC2 (Siena Galaxy Atlas, SPARC's scale). Cuts, fixed: distance beyond 15 Mpc; signal to noise at least 15; width error below 10 per cent; tilt 45 to 80 deg; E(B-V) below 0.15; no atlas neighbour of like redshift within 3 arcmin; ordinary mass 10^9 to 10^11.5; calibrating galaxies left out. **8,523 discs.**

**Width to speed** (`gsh1_width.out`, 128 galaxies with rotation curves, 29 SPARC and 99 Apertif, no forecast): log V = log W50/(2 sin i) - 0.028 at 150 km/s, slope 0.928 +- 0.016. The rule leans on gas share by -0.026 +- 0.008 dex per factor ten in gas over stars at one mass; this is applied.
**Rings** (`gsh1_rings.out`): neither ring size nor the layout of gas and stars leans on gas share (-0.013 +- 0.02, +0.02 +- 0.02, -0.01 +- 0.01).

## 4. Measure

x = log10(gas mass / star mass) minus its usual value at that ordinary mass. y = log10 V - forecast at the ring, as in DSC2 (1.10 hydrogen radii; 1.12 and 1.28 times a point's V^2).
**beta** = slope of y on x, robust (Huber), with an own level for each step of 0.25 dex in ordinary mass and one common slope with mass inside the steps. Zero if the model is right. Errors in star mass (0.12 dex) and gas mass (listed, plus 0.05) are allowed for by moving each galaxy to the mean true masses behind its measured ones, from the density of the sample in both masses.

**Error of beta:** chance (200 redraws of the galaxies) and, in quadrature, what beta moves by when: star scale 0.10, its drift with mass 0.03 per factor ten, gas scale 0.06, distance 0.02, width slope 0.016, the rule's lean 0.008, ring size 0.05 dex and its lean 0.03, layout lean of gas 0.025 and stars 0.01, star-mass error 0.08 and 0.16 for 0.12; for halos also mass 0.10 and concentration 0.05.

**Models:** the law; the four halo recipes of DSC1; Simba and UniverseMachine as in DSC2's addendum A2.

## 5. Words

Per model and footing, z = beta / error: **HOLDS** |z| up to 2, **STRAINED** 2 to 3, **BREAKS** above 3.

| lane word (per footing) | when |
|---|---|
| **EQUAL MASS, EQUAL SPEED** | the law HOLDS |
| **GAS SHARE MATTERS, THE LAW BREAKS** | the law BREAKS |
| **LEANS** | the law STRAINED |

Beside it, for each halo model: NEARER THAN THE LAW if z^2 is lower by more than 9, FARTHER if higher by more than 9, else LEVEL.

**Resolved check:** the same beta for the law from measured outer speeds, no width rule: SPARC (quality 1 and 2, tilt 40 to 80) and Apertif (DSC1's 77) together, their own rings and V^2. If the lane word is BREAKS but the resolved beta is within 2 errors of zero AND more than 3 joint errors from the new sample's, the word becomes **CONTESTED**.

**FRAGILE** if a variant gives the law another word: x1 neighbours kept; x2 distance beyond 60 Mpc; x3 tilt 60 to 80; x4 star masses from z light instead of r; x5, x6 ring at 0.7 and 1.4; x7 W20 for W50 (level and slope free, lean as measured); x8 signal to noise at least 30; x9, x10 above and below 10^10.25; x11 the lean of the width rule not applied; x12 FASHI's other flux (direct sum); x13 red and early types out (g - r below 0.65); x14 star-mass error 0.20; x15 10 km/s of turbulence taken out of the widths; x16 ALFALFA's discs (DSC2's sample) in place of these.

An independent agent repeats it blind. Another lane word there: NOT REPEATED.

## 6. Meaning, fixed now

- **EQUAL MASS, EQUAL SPEED:** the trend seen in ALFALFA was not real; the last handle disc speeds offered does not separate the two.
- **GAS SHARE MATTERS, THE LAW BREAKS:** ordinary matter alone does not set the speed of discs as the law says. The law as it stands, applied to its own home ground, misses something, and halos tied to star mass (if NEARER) have it. The record must say so wherever it uses disc speeds for the law. Gates are Carl's decision; this lane moves none.
- **CONTESTED:** line widths and resolved speeds disagree; to be settled there first.
