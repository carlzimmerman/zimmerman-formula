# DR4JM1 result: one per-pair model with a flat scale, an eccentricity law, hidden companions free per RUWE tercile and a gravity boost common to all terciles

**POST HOC. Information only. No weight for any registered label** (the registered DR4 wide-binary labels stay UNDECIDED on
both footings). Statistical errors only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Nothing is
adopted. Nothing here says the data confirm, support, rule out or close anything: the numbers are measurements and distances
from templates.

Criteria: `FROZEN_CRITERIA.md` (f9bd9def53, committed alone first). Departures D1-D5 in `DEPARTURES.md` (grid extended in
v_c and refined in k, alpha, A and f after first fits were seen; sky fits on a window; more Monte Carlo samples in the second
path); every departure discloses which numbers had been seen. Code and outputs: ed76ede1c2. No network; sample U only (23,308
pairs, 0.3-30 kAU, vtilde < 6, every pair d < 250 pc, asserted).

## The words (f free per RUWE tercile; twin b, the key twin, passes for every template on both footings)

| template | canonical | alt |
|---|---|---|
| TP6 (declared shape, gamma-hat 1.0725 / 1.09) | **UNDECIDED** | **UNDECIDED** |
| THAT (declared shape, gamma-hat 1.1375 / 1.1575) | **PREDICTED SIZE DISFAVOURED** | **PREDICTED SIZE DISFAVOURED** |
| G018t (G018 table, footing-free) | **UNDECIDED** | **UNDECIDED** |
| BL (bare law) | **PREDICTED SIZE DISFAVOURED** | **PREDICTED SIZE DISFAVOURED** |

No template reaches BOOST SEPARATED FROM COMPANIONS (z0 >= 3): z0 is 2.0-2.75 everywhere.

**Caveats that sit beside every word.** Twins (a), (c) and (d) FAILED on both footings (details below), the goodness of fit
fails for every fit (the data's Poisson deviance exceeds all 50 calibration skies, p < 0.02; the close-pair width q75/q25 sits
2.8 sigma above the model), and the independent second path FAILED (A = +0.42 against +0.53, -0.43 sigma; mark 0.2). The words
are the frozen rule's reading; the model does not describe the data fully.

## In plain words

Is there a boost? With one model fitted to every pair, carrying hidden companions whose share may differ between RUWE terciles,
a free eccentricity law and a free flat velocity scale, the boost amplitude comes out 2.0-2.75 sigma above zero for every
template: about half of TP6's predicted size (A = 0.53 canonical, 0.44 alt), a quarter of the declared shape at the registered
gamma-hat (THAT, A = 0.26), 0.94 of the G018 table, and 0.13-0.18 of the bare law. The full predicted sizes of THAT and the bare
law are 5-11 sigma away. Can it be told from companions? Better than in the binned r_b (DR4SR1's correlation was -0.97): here
corr(A, companion amplitude) is only +0.24 to +0.28 and companions-only mock skies do not read a boost (twin b: |z0| < 2 in 30 of
32 fits; the two others are G018t on one sky, +2.14, on both footings). But A trades against the flat scale k (corr -0.34 to -0.57), the one sky with both planted read A low
(0.54 for a planted 1, 2 sigma), and the model fits the data poorly, so a 2.5-sigma A is not a separated boost. The close-pair
offset is not explained by companions alone: a flat scale k = 1.038 +- 0.005 (99.7 % interval above 1.022) is needed on every
template, i.e. about a 4 % velocity (or mass / distance) scale excess present at all separations.

## Per template and footing (posterior median, +- the 68 % half-widths)

| template | A, f per tercile | z0 / z1 | A, f equal | corr(A,C) / corr(A,k) | LR0 (cal. p) | LR1 (cal. p) | grid shift |
|---|---|---|---|---|---|---|---|
| TP6 canonical | +0.53 +0.31/-0.21 | +2.57 / -1.49 | +0.36 +- 0.23 (z0 1.84) | +0.28 / -0.56 | 6.1 (0.14) | 1.7 (0.57) | -0.11 sigma |
| TP6 alt | +0.44 +0.25/-0.16 | +2.71 / -2.27 | +0.30 +- 0.20 (z0 1.78) | +0.26 / -0.52 | 6.4 (0.12) | 5.8 (0.06) | -0.13 |
| THAT canonical | +0.26 +0.14/-0.11 | +2.44 / -5.22 | +0.21 +- 0.12 (z0 1.71) | +0.27 / -0.51 | 6.6 (0.10) | 29.0 (< 0.02) | -0.22 |
| THAT alt | +0.26 +0.13/-0.10 | +2.68 / -5.64 | +0.19 +- 0.12 (z0 1.57) | +0.25 / -0.47 | 6.2 (0.04) | 39.7 (< 0.02) | +0.13 |
| G018t | +0.94 +0.42/-0.34 | +2.75 / -0.13 | +0.82 +- 0.38 (z0 2.09) | +0.24 / -0.34 | 8.2 (0.04) | 0.2 (0.90) | +0.02 |
| BL canonical | +0.18 +0.09/-0.09 | +2.07 / -9.51 | +0.11 +- 0.08 (z0 1.33) | +0.28 / -0.53 | 4.9 (0.14) | 103.9 (< 0.02) | +0.07 |
| BL alt | +0.13 +0.08/-0.06 | +1.98 / -11.23 | +0.08 +- 0.06 (z0 1.45) | +0.28 / -0.57 | 4.4 (0.06) | 163.3 (< 0.02) | -0.27 |

Grid shift = change of A when the spacing in k, A, alpha and f is doubled; under 0.2 sigma for 5 of 7 (THAT canonical -0.22,
BL alt -0.27 just over). C = (pair-weighted mean f) x v_c^2. Cal. p from 50 library skies each (floor 1/51).

What the RUWE lever arm buys: with f forced equal across terciles, A drops by a third and z0 to 1.3-2.1; the tercile split
(f = 0.019 / 0.039 / 0.128, cleanest to worst) is strongly preferred by the data and carries about half of the z0.

Nuisances (all templates alike): k = 1.038-1.040 +- 0.005; alpha = 1.33 +- 0.03 (split: 1.34 close, 1.32 wide); v_c = 0.57
(0.52-0.63) km/s per axis; f = 0.019 (0.017-0.022), 0.039 (0.032-0.043), 0.128 (0.120-0.136) per tercile; equal-f fit 0.067.
At A = 0 (TP6 run) k = 1.045, alpha 1.30, v_c 0.60, f = 0.019 / 0.041 / 0.125: companions at the fitted level do not remove the
need for k > 1.

Goodness of fit (TP6, 50 skies at the A-free fit): deviance 2,764 vs skies 2,282-2,620 (p < 0.02, every template); close
median vtilde z -0.7, close q75/q25 z +2.8 (canonical) / +2.7 (alt), close angle histogram p 0.02; wide median z -1.0, q75/q25
z +1.8, angle p 0.26-0.33. The model reproduces the medians but not the close-pair width and angle distribution together.

## Power (TP6, library skies at A = 1 with the fitted companions, k and alpha; 100 per size)

| sample | canonical: z0 >= 2 / >= 3 | alt: z0 >= 2 / >= 3 | median sigma_A can / alt |
|---|---|---|---|
| x 1 | 0.99 / 0.98 | 1.00 / 0.99 | 0.21 / 0.17 |
| x 2 | 1.00 / 0.99 | 1.00 / 1.00 | 0.14 / 0.12 |
| x 5 | 1.00 / 1.00 | 1.00 / 1.00 | 0.08 / 0.07 |

Inside this model a full TP6-size boost would be separated from zero at 3 sigma in about 98 % of skies of this size. These skies
are drawn from the fitted model itself, so they carry none of the misfit above; the A = 0 calibration skies read z0 >= 2 in 6 of
50 (canonical) and 4 of 50 (alt), so z0 runs somewhat heavier-tailed than Gaussian.

## Twins (genuine conditioned mock skies, seeds outside the library)

- (a) boost only (TP6, A = 1, no companions): A = 0.96 / 0.94 (recovered), but **FAIL**: the fit puts v_c at the grid floor
  (0.04 km/s) with large f (0.5 / 0.3 / 0.2). Companions with a negligible velocity are invisible, so f is unconstrained there
  (a badly set pass mark rather than a planted companion signal, but frozen).
- (b) KEY, companions only at the data's A = 0 level, 4 skies x 4 templates per footing: **PASS** for all 8 template-footings
  (|z0| < 1.5 in 30 of 32 fits; G018t on sky 4: +2.14 on both footings, at most one per template allowed).
- (c) both (TP6 A = 1 + companions): **FAIL**: A = 0.54 +- 0.23 / 0.55 +- 0.19 (2.0 / 2.4 sigma low), k 1.063 against a planted
  1.045, v_c 0.72 against 0.60, f lower. One sky (same seed for both footings): a fluke cannot be told from a bias toward low A
  when both are present; the data's A may be read low by the same trade with k.
- (d) mutation (angle reversed in cells with vtilde > 1): **FAIL**: deviance 2,331 / 2,383 against calibration 2,423 +- 55; the
  deviance does not catch this mutation.
- (e) alpha = 1.8 planted: **PASS** (1.807 +- 0.038).
- Second path (independent code, multilinear interpolation, Monte Carlo over 600,000 samples, ESS 1,981): A = +0.42 (0.21-0.64)
  against the main +0.53 +- 0.26: -0.43 sigma, **FAIL** (24,000-sample first run: +0.43, ESS 89). Both read 2.0-2.6 sigma above 0.

## Information rows (TP6, D1 A grid)

| row | n | A canonical | A alt |
|---|---|---|---|
| registered catalogue (2-30 kAU, registered cuts) | 7,416 | +0.51 +0.44/-0.48 (z0 1.06) | +0.41 +0.34/-0.37 (z0 1.11) |
| theta >= 4 arcsec | 18,481 | +0.65 +0.29/-0.20 (z0 3.19) | +0.56 +0.21/-0.21 (z0 2.71) |

## What could not be done or is weak

The model misfits the close-pair width and angles (deviance p < 0.02); twins a, c, d and the second path fail; z0 is slightly
heavier-tailed than Gaussian in the A = 0 skies; the calibration and power skies use f step 0.025 and a window in alpha and v_c
(D3, D4; no window-edge hits); the library is shared by both paths. Companions are modelled as a Gaussian velocity kick only
(no photocentre or mass effects).
