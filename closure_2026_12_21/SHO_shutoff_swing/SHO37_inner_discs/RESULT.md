NOT DECIDED on both footings. A = +0.03 +- 0.18 (stat) canonical, A = +0.05 +- 0.16 (stat) alt (never pooled; A = 1 is the full disc field, A = 0 the round relation); the systematics are larger, about 0.5

Information only. No gate word moves, no kappa trial, kappa = 1/2 stays FITTED. Not blind (PLAN.md). No Lean: a measurement, no theorem.
**Neither SHO23's reading nor the published one is robust.** The whole sample lies near the round relation, 5 sigma (statistical) from the full field, but the sign turns with the radii used, and one unlisted property of the data, the beam, moves A by as much as the question is about.

## 1. The word

A10 asks for the same sign at 3 sigma or more in every line. Sign and distance are those of A - 1/2 (PLAN 3). The published-type estimator lies on the other side, and only 2 of 10 own lines reach 3 sigma with a0 free (one of them exactly on the line).

| own estimator | galaxies | A, a0 free | A, canonical a0 | A, alt a0 | sigma from 1/2 (free, canonical, alt) |
|---|---|---|---|---|---|
| **whole sample** | 153 | **+0.03 +- 0.18** | **+0.03 +- 0.18** | **+0.05 +- 0.16** | -2.7, -2.7, -2.8 |
| gas-rich | 66 | +0.03 +- 0.22 | +0.10 +- 0.23 | +0.15 +- 0.21 | -2.1, -1.8, -1.6 |
| star-dominated | 87 | -0.02 +- 0.24 | -0.02 +- 0.25 | -0.02 +- 0.24 | -2.2, -2.1, -2.2 |
| high surface brightness | 76 | -0.17 +- 0.24 | -0.20 +- 0.26 | -0.17 +- 0.25 | -2.8, -2.7, -2.7 |
| low surface brightness | 77 | +0.10 +- 0.21 | +0.17 +- 0.20 | +0.20 +- 0.20 | -1.9, -1.6, -1.5 |
| inner points removed | 151 | -0.52 +- 0.18 | -0.52 +- 0.18 | -0.47 +- 0.18 | -5.9, -5.9, -5.6 |
| mass-to-light prior 0.05 dex | 153 | -0.02 +- 0.18 | -0.02 +- 0.18 | +0.00 +- 0.16 | -3.0, -3.0, -3.1 |
| mass-to-light prior 0.20 dex | 153 | +0.12 +- 0.16 | +0.12 +- 0.16 | +0.15 +- 0.15 | -2.3, -2.3, -2.3 |
| external field on | 153 | +0.03 +- 0.19 | +0.03 +- 0.18 | +0.05 +- 0.16 | -2.5, -2.7, -2.8 |
| barred galaxies removed (37; S4G knows 70 of the 153) | 116 | +0.10 +- 0.20 | +0.08 +- 0.20 | +0.10 +- 0.19 | -2.0, -2.1, -2.1 |

| published-type estimator (a0 = 1.2e-10, no footing) | A | sigma from 1/2 |
|---|---|---|
| published settings | +0.79 +- 0.73 | +0.4 |
| same, inner compared with the outer part of the SAME galaxy (93 galaxies) | +0.72 +- 0.29 | +0.8 |
| its seven splits | -0.26 to +1.52, errors 0.57 to 1.45 | -0.7 to +0.9 |

By type, a0 free: S0 to Sbc -0.70 +- 0.32, Sc to Sd 0.00 +- 0.30, Sdm to BCD +0.15 +- 0.25. Other cuts: quality 1 -0.30 +- 0.21, no bulge +0.10 +- 0.19, ladder distances only +0.88 +- 0.26 (44 galaxies),
inclination 40 to 80 deg +0.10 +- 0.20. Per galaxy: `per_galaxy.csv`; the field fits better in 65 of 153. Dropping the ten galaxies most against the field gives +0.42, the ten most for it -0.27.

## 2. Is SHO23's sign reproduced?

Yes, with less weight.
- With SHO23's choices (e_V/V <= 0.10, independent points, 5 % floor): -2 ln L field minus round = +467 (SHO23: +506).
- With all points and correlated noise: +153 +- 61, 2.5 sigma.
- SHO23's cut on the observed e_V/V removes the points that speak for the field: A goes from +0.03 to -0.45. On mocks the same cut moves A by only -0.07 (round) and -0.13 (field), so most of this is in the data, not in the arithmetic of the cut.
- SHO23's reading "mostly inside two disc lengths" does not hold here. Inside two lengths alone A = **+0.67 +- 0.21**; beyond two lengths alone A = **-0.97 +- 0.21**.

## 3. What the curves do (mean ln V minus round relation, nuisances fitted; written after the result)

| radius in disc lengths | 0 to 0.5 | 0.5 to 1 | 1 to 1.5 | 1.5 to 2 | 2 to 3 | 3 to 4 | 4 to 6 |
|---|---|---|---|---|---|---|---|
| data | -0.159 | -0.067 | -0.025 | 0.000 | +0.004 | +0.002 | +0.005 |
| error | 0.030 | 0.021 | 0.016 | 0.013 | 0.010 | 0.009 | 0.011 |
| full field predicts | -0.130 | -0.098 | -0.072 | -0.053 | -0.035 | -0.020 | -0.011 |
| data, smearing by half the proxy beam undone | -0.031 | -0.009 | -0.001 | +0.010 | +0.005 | -0.002 | -0.002 |

- The speeds do fall below the round relation, but only inside about one disc length. The field equation wants the deficit to fade slowly, out to three lengths. The data show no deficit from 1.5 lengths outwards.
- A drop confined to the centre is what a finite beam makes. Undoing half the proxy beam (median +1.3 % in speed inside one length) removes nearly all of it. This is a calculation with an assumed beam, not a measurement.
- Predicted and measured shapes differ, so A is an average over a misfit. The real error (0.18) is 2.4 times that of mocks with the same noise (0.075): galaxies differ by more than the model allows.

## 4. Why the published result differs

1. **It asks another question.** "Inner lies below outer" is true (here -0.039 +- 0.014 dex; published -0.021) and is read as the field. It is not a test of field against round relation. The deficit inside one length answers it; the missing deficit
   at 1.5 to 3 lengths, which counts against the field, does not enter a comparison of two medians.
2. **The round relation passes the same test partly.** Put through the procedure with quoted errors and scatter, it gives -0.022 dex on average, the field -0.043. The data lie nearer the field, by less than one sigma of A.
3. **Independent points.** Resampling whole galaxies gives 2.7 sigma for the difference where the paper has 5 (medians) or 6.9 (equation 6). On 48 mocks the published-type estimator names the kind correctly in only 30; A scatters by 2 to 3.5.

**The single choice that flips the sign:** the radii. The own estimator restricted to R < 2 disc lengths moves from +0.03 to +0.67. No other single change towards the published settings does it (a0, H0, nuisances off,
independent noise, external field: -0.25 to +0.28). Full list: METHOD_COMPARISON.md.

## 5. Systematics (shift of A, own estimator, a0 free)

| item | shift | sign |
|---|---|---|
| **beam smearing undone** (quarter, half, full proxy beam) | **-0.23, -0.45, -0.78** | smearing fakes the field |
| mass-to-light gradient 0.1 dex per disc length, higher inside / lower inside | +0.30 / -0.30 | either way |
| quasi-linear in place of non-linear equation | -0.13 | |
| star thickness x2 / x0.5 | -0.08 / +0.05 | |
| molecular gas, 7 % of the stars, following them | +0.08 | |
| gas x1.07; gas thickness x2 / x0.5; gas rings unsmoothed | -0.05; -0.05 / +0.03; -0.05 | |
| pressure support 8 km/s; law shape (usual relation) | -0.03; -0.03 | |
| streaming motion 7 % inside two lengths, random phase | -0.01, scatter 0.02 | |
| gas beyond the data; errors symmetric in ln V in place of V | 0.00 | |

(The grid of A has steps of 0.025; smaller shifts are not resolved.) Half beam and gradient together: 0.54, three times the statistical error. Inside two lengths alone, undoing half the proxy beam moves A from +0.67 to -0.10 +- 0.18.
The external field changes T itself by at most 0.0094 dex (five galaxies, median 0.0001). Bars matter only as random streaming here; a bar's mass and a preferred bar angle were not modelled.

## 6. Controls

- **Field tables:** own solver on a cylindrical grid, five galaxies: median difference 0.0001 dex, 95th percentile 0.0007. PASS.
- **Sealed mocks:** 24 of 24 kinds right, mean A +0.98 (field) and -0.02 (round); second sealed set with the noise of the real curves again 24 of 24, +1.07 and +0.03. PASS. SHO23's direct-solution mocks: +0.99. PASS.
- **Mutation** (sign of the pattern reversed): 14 of 24, mean A -0.99 for field mocks. FAIL, as it must.
- **Published-type estimator:** 15 of 24 and 15 of 24: does not tell the kinds apart. A10's mock condition is met by the own estimator only. It was corrected after its first real number was seen (DEPARTURES.md, item 1).

## 7. What the word means

- **For the adopted action (a field equation):** not refuted and not supported by inner SPARC discs. Taken at face value A = 1 is 5 sigma away, and the largest known bias (smearing) hides even more tension; a mass-to-light gradient rising inwards works
  the other way. SHO23's caution on its whole-sample kappa stands. The published 6.9 sigma may not be cited as support for the field equation.
- **For a law acting along the orbit:** compatible (A = 0), but not favoured by the frozen rule; the deficit inside one length must then be smearing or non-circular motion, which is plausible and unproven.
- **What would settle it:** curves with a listed beam well below a quarter of the disc length and 2 % speeds between 0.5 and 3 disc lengths, in gas-rich, low-surface-brightness discs (prediction there: 5 to 10 % in speed at 0.5 to 2 lengths). Best are fits
  made on the data cubes, where the beam is in the model, or resolved H-alpha or CO curves joined to HI. With colour profiles, to bound the mass-to-light gradient. The zone 1.5 to 3 lengths matters most: smearing is small there and the field still
  asks for 3 to 5 %. A cheap first step: the beam of each SPARC source paper, to replace the proxy.

## 8. Files

PLAN.md, DEPARTURES.md, METHOD_COMPARISON.md, run_all.sh, run_mocks.sh; s37_core.py, s37_pub.py, s37_smear.py (estimators); s37_solver.py, s37_real.py, s37_pubreal.py, s37_mocks.py, s37_after.py with .out (mutation: s37_mocks_MUTATE.out);
s37_real.json, s37_pub.json, s37_after.json, per_galaxy.csv, turn_proxy.json, sealed mock files; firstrun/.
