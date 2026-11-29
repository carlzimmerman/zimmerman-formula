# LFL1 RESULT: the like-for-like Milky Way test is built; on DR3 it reads LEVEL, and inside 27 kpc it cannot come out for form B

Run 2026-11-28, after the criteria (a191b4f001, committed alone) and before any Gaia DR4 byte exists. No measurement is
reported: the checks are synthetic or use DR3-era curves, NON-SCORING. kappa = 1/2 FITTED; footings never pooled; not
theory closed. Nothing here says the data favour the framework.

## 1. The checks

- **K1 PASS.** The lane's copy of the seal note's halo functions reproduces all 36 deposited numbers (12 rows) with a
  largest relative difference of 0.00e+00.
- **K2 PASS.** Form B's and the fitted NFW's chi-squared for the two DR3-era curves equal MWB1's stored rehearsal
  (largest relative difference 0.00e+00).
- **K3 PASS.** A curve equal to form B never reads PREDICTED HALO PREFERRED; a curve equal to the predicted halo never
  reads FORM B PREFERRED (10 cases).
- **MUTATE 1 DETECTED** (the two models exchanged in the label step: six K3 cases read FORM B PREFERRED for a halo
  truth). **MUTATE 2 DETECTED** (masses doubled: K1's largest relative difference 8.97).
- **Lean:** `LFL1.lean`, 9 theorems, exit 0, no sorry; twin, 9 of 9 fail.

## 2. DR3 rehearsal (NON-SCORING; MWB1's encoding of each curve)

| curve, footing | chi2 form B | chi2 predicted halo, M200 0.85 / 1.01 / 1.17 / 1.38e12 | Delta | label | fitted NFW (two parameters fitted to DR3) |
|---|---|---|---|---|---|
| Ou+24, canonical, 37 points | 8.29 | 9.60 / 8.21 / 7.89 / 8.52 | -0.40 | LEVEL | 6.62 |
| Ou+24, alt | 7.91 | 9.60 / 8.21 / 7.89 / 8.52 | -0.02 | LEVEL | 6.62 |
| Eilers+19, canonical, 38 points | 8.57 | 9.95 / 8.35 / 7.94 / 8.60 | -0.63 | LEVEL | 7.22 |
| Eilers+19, alt | 8.82 | 9.95 / 8.35 / 7.94 / 8.60 | -0.88 | LEVEL | 7.22 |

The scalar rows at R0 and at 20 kpc read LEVEL on both curves and footings. With MWB1's errors every model fits.

## 3. What the test can and cannot say (required precision, 37 radii from 6 to 27 kpc)

| truth | reading the test can reach | per-point error needed |
|---|---|---|
| form B, canonical | FORM B PREFERRED: **NOT SEPARABLE** (Delta reaches 6.6 as the error goes to zero) | none suffices |
| form B, alt | FORM B PREFERRED: **NOT SEPARABLE** (Delta reaches 2.6) | none suffices |
| predicted halo 0.85e12 | PREDICTED HALO PREFERRED | canonical: NOT SEPARABLE (8.5); alt: 2.85 % |
| predicted halo 1.01e12 | PREDICTED HALO PREFERRED | canonical 2.34 %; alt 1.31 % |
| predicted halo 1.17e12 | PREDICTED HALO PREFERRED | canonical 4.21 %; alt: NOT SEPARABLE (4.1) |
| predicted halo 1.38e12 | PREDICTED HALO PREFERRED | canonical 7.55 %; alt 0.88 % |

**Stated plainly.** Inside 27 kpc the test can read LEVEL or PREDICTED HALO PREFERRED. It cannot read FORM B
PREFERRED: the predicted halo, free to take the best of four masses, reproduces form B's curve to within the 2 % model
floor. On this ground form B's best outcome is a tie.

**What the tie means, also stated plainly.** With 1 % errors and no noise, form B canonical is matched by the halo of
0.85e12 (Delta +5.27; the reverse comparison -6.78), and form B alt by the halo of 1.17e12 (Delta +2.06; the reverse
-3.24). Form B has no halo parameter. Its two footings give, from the acceleration scale alone, the rotation curves of
predicted haloes at the low edge (canonical) and at the centre (alt) of the measured range of the Milky Way's mass.
This is a property of the two models; no data enter it.

## 4. The bands (km/s)

| radius | form B canonical | form B alt | predicted halo (five s, four masses) | fitted NFW (information) |
|---|---|---|---|---|
| R0 | 217.6 to 234.7 | 222.9 to 240.0 | 228.7 to 251.2 | 233.9 to 234.6 |
| 20 kpc | 193.9 to 204.8 | 200.9 to 212.0 | 198.6 to 219.1 | 207.2 to 207.3 |
| 30 kpc | 184.7 to 193.8 | 192.1 to 201.5 | 184.8 to 206.0 | 191.7 to 194.0 |
| 40 kpc | 179.4 to 188.0 | 187.0 to 195.9 | 176.1 to 198.3 | 180.2 to 184.5 |
| 50 kpc | 176.1 to 184.5 | 183.8 to 192.4 | 169.7 to 192.6 | 171.0 to 176.9 |
| 60 kpc | 173.9 to 182.1 | 181.6 to 190.1 | 164.4 to 187.9 | 163.6 to 170.5 |

From 40 to 60 kpc the predicted halo's band contains form B canonical's band (at 30 kpc all but 0.1 km/s of it). It
contains form B alt's band from 30 to 50 kpc and all but the top 2.2 km/s of it at 60 kpc. The fitted NFW's band lies
below form B alt's from 40 kpc outward and below form B canonical's at 60 kpc. So a sealed "FRAMEWORK-SUPPORTED vs the
NFW fitted to DR3" out there would be a preference over the fitted halo only; LFL1's row beside it reads LEVEL
wherever the measured value lies inside the predicted halo's band.

## 5. Files

`lfl1_score.py`; `lfl1_checks.out`, `lfl1_checks_MUTATE1.out`, `lfl1_checks_MUTATE2.out`; `lfl1_dr3_rehearsal.out`
and `.json`; `LFL1.lean`, `LFL1_MUTATE.lean`, `compile.txt`, `compile_MUTATE.txt`.
