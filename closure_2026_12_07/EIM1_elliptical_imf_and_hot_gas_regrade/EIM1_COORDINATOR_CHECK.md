# EIM1 coordinator check (POST RESULT; committed alone; changes no word)

Written by the coordinating session after the lane's result (d5510ef7a9). The frozen word stays **NOT EVALUABLE on both
footings**. G10d stays **FAILS** (+0.210 / +0.189, Kroupa) until the owner decides. Everything below is INFORMATION.
Canonical / alt, never pooled. kappa = 1/2 FITTED. Adopts nothing.

## 1. Independent recompute: every row reproduced

`eim1_coordinator_recheck.py` (own code; imports neither `eim1.py` nor `qx18.py`; reads only the frozen
`eim1_inputs.csv` and QX18's data table) gives, output in `eim1_coordinator_recheck.out`:

| row | D canonical | D alt | canonical at 2 / 4 / 8 Re |
|---|---|---|---|
| Kroupa (QX18) | +0.2099 | +0.1888 | +0.081 / +0.206 / +0.342 |
| Salpeter (QX18) | +0.0711 | +0.0528 | -0.076 / +0.067 / +0.222 |
| G | +0.0836 | +0.0650 | -0.061 / +0.079 / +0.233 |
| C | +0.1422 | +0.1224 | -0.001 / +0.140 / +0.288 |
| G + gas (graded) | +0.0547 | +0.0365 | -0.071 / +0.056 / +0.179 |
| C + gas (graded) | +0.1105 | +0.0913 | -0.012 / +0.115 / +0.228 |

These agree with RESULT.md to the printed digits.

## 2. Spot-check of the looked-up inputs (public arXiv pages, anonymous)

- arXiv:2606.24032 (MASSIVE XXI) Table 3: the three alpha values and the three gradients match `eim1_inputs.csv`
  exactly. The same table also lists a K-band alpha inside Re of 1.40 +- 0.11 (NGC 4472), 1.38 +- 0.15 (NGC 4649) and
  1.49 +- 0.16 (NGC 6482). The frozen rule used the r-band value inside Re/2; the K-band values are printed here beside
  it, not graded. The source says its gradients hold only over the measured radial range; the lane holds alpha flat
  beyond it, as frozen.
- arXiv:1611.09859 (van Dokkum et al. 2017): NGC 1407 central 3.29 matches; the abstract's mean profile falls to about
  1.1 beyond 0.4 Re. This read was at summary level, not word for word.

## 3. Flag: the hot-gas column is probably ten times too high

Babyk et al. 2018 (arXiv:1803.00020) Table 3 was read by the lane as rho_0 in 1e-24 g/cm^3 and M_g in 1e11 M_sun. Read
that way:

- the gas fraction M_g / M_total comes out 3.7 % (NGC 4472) and 6 % (NGC 720), while the paper's own abstract gives gas
  fractions of "0.1-1.0%";
- the electron density of NGC 4472 at 1 kpc comes out 0.73 cm^-3. The coordinator's recollection of published
  deprojections is about 0.07 to 0.1 (a recollection, not looked up).

Both point to one power of ten in both columns. The lane's own consistency check (integrating rho_0 reproduces M_g)
cannot see a factor common to both. **Not resolved**: the table header in the PDF was not read word for word.

With the gas divided by ten (information, canonical / alt):

| row | D | canonical at 2 / 4 / 8 Re |
|---|---|---|
| G + gas/10 | +0.0805 / +0.0619 | -0.062 / +0.077 / +0.227 |
| C + gas/10 | +0.1388 / +0.1190 | -0.002 / +0.138 / +0.281 |

So on the lower gas reading the gas moves D by 0.003, not 0.03, and row C canonical sits 0.011 below the 0.15 line
with a galaxy-to-galaxy error of 0.084. The frozen gas-sign control bites even less.

## 4. What the rows say by radius

- At 2 Re, rows G and C (with or without gas) read -0.07 to 0.00 canonical and -0.08 to -0.01 alt: on the law.
- At 8 Re they read +0.18 to +0.29 canonical and +0.15 to +0.26 alt, above the 0.15 line in every row on both
  footings (the lowest is G + gas on alt at the as-read gas, +0.153).
- The growth from 2 Re to 8 Re is +0.24 to +0.29 dex canonical in every row (+0.26 with Kroupa). Measured stellar mass
  functions lower the mean by lowering all three radii together; they do not remove the outward growth.

## 5. Limits

- Three of seven galaxies (NGC 720, 4125, 4261) have no measurement and keep alpha = 1 (departure 1). NGC 720 has the
  largest offset of all (row C: +0.51 canonical) and is one of the three.
- Row C per galaxy, canonical: 720 +0.51, 1407 +0.06, 4125 -0.02, 4261 +0.01, 4472 +0.28, 4649 +0.28, 6482 -0.13.
- M_obs is Humphrey et al.'s best-fit NFW + stars model, as in QX18; its own stellar mass-to-light ratio is not
  re-fitted for a heavier mass function.
- NOT BLIND. No word is changed by this file.
