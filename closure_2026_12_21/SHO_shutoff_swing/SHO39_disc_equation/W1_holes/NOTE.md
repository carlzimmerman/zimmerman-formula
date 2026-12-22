**MISS. No mechanism built here is an equation that beats the round relation by 9 in both zones; no finalist from this lane.**
The best rule gains +23.7 on the clean sample but loses 5.2 beyond two lengths, falls to +3.1 without its three best galaxies, and its density ceiling is too low for dwarf galaxies.

# W1: the holes in the walls
2026-12-21. Set A only, not blind. Information only: no gate word moves, kappa = 1/2 FITTED, nothing adopted, footings never pooled. Every score is in `../parts/trials_W1.tsv`. Nothing here is in Lean or reviewed.
Gains are in -2 ln L over the round relation / over the action's field. One number = over the round relation.
## 1. The most that a smooth shape can win (`w1_ceiling.py`)
Free steps in R / disc length, ordinary effects in: clean 27.5 with 7 numbers, clean inside 20.6 with 4 (nearly all from a dip of -0.14 +- 0.05 in ln V at half a length), beyond 9.5 with 3.
So a law whose effect depends only on R / disc length can hardly gain 9 beyond two lengths. T itself gains 16.4 there at size -0.91, but only 2.4 on the clean sample: the zones ask for different things.
## 2. Solved as field equations
Shape: ln V minus round at 0.5, 1, 2, 3, 5 lengths, exponential disc, GM/(Rd^2 a0) = 0.3 (action: -.148 -.085 -.032 -.009 +.007).
| mechanism, equation | constants | shape | clean | inside | beyond | why it falls |
|---|---|---|---|---|---|---|
| **Companion**: law reads A = \|g_N\|^t U^(1-t), U = G int rho/\|x-x'\|^2 (section 3); t = 1/2 | t, chosen | +.00 -.03 -.03 -.03 -.03 | -82.7/-21.6 | -49.7 | -11.1/+39.7 | discs |
| same, t = 2/3 | t | not run at 0.3 | -60.3/+0.8 | -29.0 | -20.4/+30.4 | discs |
| same, t = 3/4 | t | not run at 0.3 | -55.4/+7.0 | -20.5 | -27.1/+23.7 | discs |
| same, t = 0.9 | t | not run at 0.3 | -57.6/+4.8 | -10.4 | -42.8/+8.0 | discs |
| same, A^2 = t g_N^2 + (1-t) U^2 | t | -.21 -.12 -.04 +.01 +.04 | not scored | | | steeper than the action |
| **Ceiling**: laplace(Phi) - 4 pi G rho <= 4 pi G rho_w, else the action | rho_w = 3e5 (unit 126 Msun/kpc^3), FITTED | -.22 -.10 -.03 -.01 +.01 | -75.4/-13.0 | -12.6 | -69.8/-19.0 | discs, dwarfs |
| Law reads only the pull across the spin axis, k = 1 | none | +.25 +.18 +.13 +.12 +.11 | -105.3/-43.0 | -72.3 | +5.7/+56.5 | inner discs; wrong law outside a point mass; no axis without spin |
| same, k = 0.75 | k, FITTED | not run | -32.9/+29.5 | -9.3 | -16.9/+33.9 | same |
| Extra field remembers a smaller disc: size 0.85 | FITTED | not run | -68.5/-6.1 | -15.9 | -36.5/+14.3 | discs; a memory of Gyr leaves the field behind a moving galaxy |
| same, size 0.7 | FITTED | +.00 +.04 +.05 +.03 .00 | -75.2/-12.8 | -22.4 | -23.2/+27.6 | same |
| same, size and mass 0.85 | FITTED | not run | -67.0/-4.6 | -15.8 | -35.2/+15.6 | same |
| Screened repulsive field, -0.2, range 3 kpc / 10 kpc | two | -.17 -.11 -.04 -.02 .00 | -73.5 / -78.8 | -6.8 / -8.1 | -65.3 / -69.5 | discs; changes G inside the range |
| Screened attractive field, +0.3 | two | -.11 -.06 -.01 .00 +.01 | not scored | | | as above; light would not follow |
| Two laws in sequence (half and half; law, law, inverse; and others) | none | -.14 -.09 -.03 -.01 +.01 | not scored | | | same shape as the action; Kuzmin wall holds |
| a0 follows the potential, a0 (phi/phi_0)^p, p = +-1/4 | p, phi_0 | deficit grows, or excess grows | not scored | | | law outside a point mass changes; a0 would drift 2.4 times from 30 kpc to 1 Mpc |

"Inside" is over the round relation only. The shapes of the screened fields are for a range of one disc length. Without its three best galaxies the t = 3/4 companion scores -60.0, -22.6, -29.3, -76.9 (clean, inside, beyond, all).
All, over round / action: t = 1/2 -151.6/-118.8; 3/4 -68.6/-34.5; ceiling -9.6/+24.4.
## 3. The one new hole that opens: a companion field
E = Newton's energy - (a0^2 / 8 pi G) int h(A/a0) d3x. U is (pi/2) sqrt(-laplacian) of |phi_N|: the slope into a fourth space dimension of a harmonic field whose value here is Newton's potential. No length and no new field in our space.
- h is fixed by asking for the round law outside a point mass; recovered numerically to the accuracy of the grid, also at t = 0.
- It passes both walls. The Kuzmin wall fails because U is not harmonic. The virial number comes out 0.667 to 0.668 against 2/3 for every member (`w1_geo.py`).
- For t between 1/2 and 2/3 an ideal exponential disc at low acceleration has an even deficit of 3 to 5 per cent in ln V from 1 to 5 lengths, which a0 absorbs. **On an ideal disc it looks like the round relation; on real discs it does not.** The loss sits in gas-rich discs with flat gas profiles (UGC00731, UGC12732, UGC06446; `w1_who.py`).
- Price: inside a round body the law changes (ln g +0.37 at 0.3 core radii, -0.04 at 2, low acceleration, t = 3/4). Where g_N passes zero the extra pull grows as a0 (U/g_N)^(1-t).
- Vertical pull at 3 lengths, 0.3 lengths up, over Newton's: action 5.7, t = 3/4 5.2, t = 1/2 4.7.
- Light: a relativistic version was not built. Solar System: law of a single body unchanged by construction; Sun plus Galaxy not computed. Stability in time: not shown.
## 4. The ceiling, and the best rule
- The equation: div(mu grad Phi) = 4 pi G rho + laplace(p), p >= 0, p = 0 below the ceiling. For a round body it gives extra pull = min(law, 4 pi G rho_w r/3), checked to 0.001 except at the edge cell. This supplies an action for the capped round clouds that lane E4 lists without one, **for round bodies only**; around a disc it stays flat like the action's field, and it loses.
- **Best rule (not an equation):** companion t = 1/2 with weight 2, quasi-linear action with weight -1, then extra pull <= (4 pi/3) G rho_w R, rho_w = 3e5. Three chosen or fitted numbers; the rule allows one.

| test | clean | inside | beyond |
|---|---|---|---|
| as it stands | +23.7/+86.1 | +17.3/+24.7 | -5.2/+45.6 |
| without its three best | +3.1/+47.0 | +2.3/+14.0 | -13.8/+19.7 |
| gradient 0 | +17.8 | +12.0 | -5.1 |
| a0 canonical / alt | +12.9 / +21.1 | +12.7 / +18.0 | -6.6 / -5.3 |
| no ceiling / 5e5 / 1e6 | -177 / -2.9 / -88.7 | -95 / -6.0 / -71.8 | -5.9 / +0.8 / +0.5 |

- Other rules with a ceiling, clean: action 3e5 -59.1; t = 2/3 at 3e5 -7.4, 2e5 -9.4; t = 1/2 +8.2; t = 2/3 with weight 2 +16.9 (without the ceiling -104.8). All lose beyond.
- **Rule and equation differ:** for the action, the rule is up to 0.08 in ln V above the solved equation inside one length, and scores -59 against -75. A solved version of the best rule was not made.
- **Dwarfs** (arXiv:0908.2995, Table 1; stars at 2 Msun/Lsun, canonical, no external field; `w1_dwarfs.py`): at 3e5 Leo II gets 4.1 km/s (measured 6.6 +- 0.5), Leo I 7.2 (9.0 +- 0.4), Sculptor 6.2 (9.0 +- 0.2). They need 5.5e5 to 9.7e5. Draco would need 1.6e6, but the law alone already misses it. At the ceilings the dwarfs allow, the clean gain is gone.
- Also from a ceiling: no extra pull in wide binaries, and almost none in the Solar System.
## 5. Written at the galaxy's radii, on top of the ROUND relation (not the action), no field equation
| mechanism | clean | inside | beyond | why it falls |
|---|---|---|---|---|
| Pull of the tracer cloud's own field, 1e7 Msun; it follows from the deep law, no new law | +11.5/+73.9 | +8.3 | -1.6 | size 0.99 +- 0.64; cloud mass by hand; three galaxies give 15.7 |
| Pull averaged with a memory along the orbit, 30 / 100 Myr | -61.3 / -177.3 | -32.2 / -76.8 | -3.6 / -42.6 | planets' orbits are far shorter than the memory |
| Mass currents repel, scale 300 km/s | -4.0/+58.4 | -8.0 | +7.4/+58.2 | the Sun moves at about that speed through space: order-one preferred-frame effects |

Queued but not scored before the stop: currents attracting, gas and stars weighted apart, coupling to surface density, pointwise law in the layer, shear of the flow, whole-mass kernel (`w1_tab.py`; ideal shapes in `w1_tab_ideal.out`).
## 6. Closed by argument (by hand)
- Average over a ring, or over a circular orbit without direction: equals the value at the point in an axisymmetric disc. Radial swings of 10 km/s gas change it by about 1e-3.
- Rotation through the action's clock: the clock field is a gradient of a single-valued time, so it has no component around the disc.
- Momentum flux of the matter as a source: in a steady flow its divergence is -rho grad Phi, a term local in density (lane E2).
- Flow direction as preferred direction: the pull has no component along circular motion. Only the spin axis is left (section 2).
- Surface term without a length: G, a0 and surface density give no energy per area unless the potential itself enters, which makes its zero point matter.
- Mass term for the extra field: lensing to 1 Mpc wants a range above that, so the change inside a disc is below about 1e-3.
- Medium pushed out by the disc: the dark energy inside 20 kpc is about 3e6 Msun, too little to matter.
## 7. Proved, computed, open
- Proved by hand under stated assumptions: section 6; a unique static solution for the ceiling (convex energy, convex set); the round law outside a capped round body; the Kuzmin wall for sequences. Computed only: every shape, the companion's law and virial number, every score.
- Open, one sentence each. Companion: another scale-free kernel or combination could follow the round relation in gas-rich discs, not only in exponential ones. Ceiling: a companion energy with a ceiling has a formal action, but has not been solved or shown healthy. Tracer's own field: measured cloud masses would test it with nothing free.
- Prior art seen: arXiv:2002.07133 uses a fractional Laplacian in a linear theory with a length; arXiv:1311.2579 is the virial relation. No thorough search was made.
## 8. Shared tools
- `s39_fit` builds each galaxy's noise matrix from a curve with half of the FIRST table. Values of -2 ln L from builds with different first tables cannot be compared (shifts of 75 and more). `s39_try` always puts T first and is safe; changing the half to 0 or 1 moves the scores by 2 at most (`w1_white.py`).
- "Action over round" on the clean sample changed from -61.1 to -62.4 at about 21:11 to 21:14, when `s39_fit.py` was edited. Small, but older rows carry the old value.

Rerun, from this folder: `python3 w1_ideal.py`, `w1_ideal2.py`, `w1_geo.py`, `w1_kz.py`, `w1_cap.py`, `w1_dwarfs.py`; `python3 w1_score.py KEY`, `w1_tab.py KEY`, `w1_capscore.py 300000`, `w1_capview.py mix:geo50:2 300000`, `w1_break.py mix:geo50:2 300000`, `w1_best.py`.
