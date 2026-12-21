kappa = 0.494 +- 0.042 (stat) +- 0.081 (sys) canonical; kappa = 0.409 +- 0.035 (stat) +- 0.067 (sys) alt (never pooled). Warning: the whole sample fits WORSE with the true disc field (section 3)

Information only. No gate word moves; kappa = 1/2 stays FITTED. The value lies on 1/2 by luck of the moment: the error is 18.5 %, and section 3 shows that the
route that carries it is not in order. All planned controls passed. PLAN.md was written before any a0 of this lane; changes are in DEPARTURES.md.

## 1. Values (H0 = 67.4, Omega_L = 0.6847, adopted law mu = x/(1+x))

| footing | kappa | total error | 68 % | 95 % | 1/2 |
|---|---|---|---|---|---|
| canonical | 0.494 | 0.092 (18.5 %) | 0.411 to 0.595 | 0.344 to 0.711 | inside both, +0.06 sigma |
| alt | 0.409 | 0.076 (18.5 %) | 0.340 to 0.492 | 0.285 to 0.588 | inside 95 % only, +1.08 sigma |

| route | round relation, SHO15 | round, same points | true disc field | change | stat | sys |
|---|---|---|---|---|---|---|
| (a) gas-dominated, outer points, 40 galaxies, 246 points | 0.499 / 0.413 | 0.489 / 0.405 | **0.522 / 0.432** | +6.8 % | 11.7 % | 27.4 % |
| (b) whole sample with nuisances, 149 galaxies, 2607 points | 0.548 / 0.453 | 0.544 / 0.450 | **0.494 / 0.409** | -9.2 % | 8.5 % | 16.5 % |

(canonical / alt.) a0 is 9.77e-11 and 9.26e-11 m/s^2. The routes differ by 0.31 sigma. The planned minimum-variance rule gives route (a) weight 0, so the final value is route (b).
The total is not smaller than SHO15's 16.4 %, because "ladder against flow" is now in the budget; without it, 16.7 %. If route (b) is not trusted to pull back a common mass-to-light error
(planned beside): 0.502 / 0.416 with 25.7 %.

## 2. Field and solver

- **Equation.** The adopted action gives the non-linear Poisson equation div[mu(|grad Phi|/a0) grad Phi] = 4 pi G rho (QX17 RESULT, static weak limit). It was solved in full for each of 153
  galaxies, stars, gas and bulge separate, at 25 pairs of mass-to-light and a0. The quasi-linear equation was solved too: it changes kappa by 0.2 % (a) and 0.3 % (b).
- **Point mass** 1.8e-3, **Plummer** 7.6e-4, **zero-thickness Kuzmin disc** against its closed form 7.6e-4 at most, both equations. On the doubled grid 3.5e-4, 1.9e-4, 3.0e-4. The round relation is
  wrong by 21 to 46 % in g on the same Kuzmin discs. With a wrong mu in the solver 8 of these tests fail.
- Residuals at most 1.0e-6. Grid doubling on 12 galaxies: median 0.0002, 95th percentile 0.006 dex. Interpolation: below 0.0002 dex. The record's QX8 tables, other code: median difference 0.0009 dex.
- **Correction to the pull**, dex: median -0.013, 5 to 95 per cent -0.13 to +0.005. For exponential discs the circular speed falls by 11 to 18 % at half a disc length and 3 to 4 % at two
  lengths in shallow (faint) discs, 2 to 3 % and 1 % in bright ones; beyond four lengths it rises by up to 1 % (table in `sho23_solver_test.out`).
- 112 of 3168 points dropped by the planned rule (disc centres).

## 3. The disc field does not improve the fit (found after the result)

The mocks say what to expect if the law and the disc field were both right. The real whole sample does something else (`sho23_after.out`):

| | mocks made with the disc field | real data |
|---|---|---|
| shift of ln a0, route (a) | +0.064 | +0.065 |
| shift of ln a0, route (b) | -0.024 (scatter 0.008) | -0.096 +- 0.021 |
| -2 ln L, disc minus round, route (b) | -308 (scatter 52) | **+506** (+- 120 by resampling galaxies) |
| ln a0, inside minus outside two disc lengths, disc field | -0.025 (scatter 0.053) | **+0.362** |

- With the true field the whole sample gives kappa 0.711 inside two disc lengths and 0.495 outside; with the round relation 0.550 and 0.526. One a0 fits both parts only in the round relation.
- The fit pays by raising the disc mass-to-light by half a prior width on average, and that is what lowers a0. With the mass-to-light held near 0.5 per galaxy the field changes nothing (0.683 to 0.677).
- The likelihood treats points of a galaxy as independent, so 506 overstates the significance; the comparison with the mocks, whose noise is correlated, does not share that weakness.
- **Reading.** Either the inner curves or mass models carry an error the budget lacks (non-circular motion, smearing, pressure), or the inner discs follow the round relation more closely than the
  adopted action's field. This lane cannot tell which. QX8 saw the same sign (scatter 0.0541 to 0.0560 dex).
- The most solid number is therefore route (a): the correction there is small, behaves as the mocks say, and gives 0.522 / 0.432 with 30 % error.

## 4. Budget (shift of kappa in per cent; the final value uses column b)

| item | a | b | total without it |
|---|---|---|---|
| error model (weights or floor) | -16.6 | -9.8 | 15.7 |
| distance method (ladder only) | +11.8 | +7.9 | 16.7 |
| distance scale 3 % | -6.7 | -5.0 | 17.8 |
| pressure support | +10.3 | +4.8 | 17.9 |
| gas flux 7 % | -6.5 | -4.2 | 18.0 |
| law shape | +0.4 | -3.2 | 18.2 |
| gas beyond the last point | +4.8 | +3.2 | 18.2 |
| inclination | -7.5 | -3.1 | 18.2 |
| helium and metals | -3.5 | -2.5 | 18.3 |
| star thickness | -0.2 | +1.8 | 18.4 |
| gas rings unsmoothed | -1.1 | +1.6 | 18.4 |
| stellar mass-to-light 20 % | -6.0 | -1.4 | 18.5 |
| external field | +2.3 | +1.3 | 18.5 |
| quality cut | +1.4 | -1.1 | 18.5 |
| molecular gas 7 % | -2.1 | -0.6 | 18.5 |
| quasi-linear equation | +0.2 | -0.3 | 18.5 |
| gas thickness | -0.5 | 0.0 | 18.5 |
| statistical | 11.7 | 8.5 | 16.5 |

What is left of the disc-geometry error is 4.0 % (SHO15: 7.3 %). The largest error left is the error model: how much weight single points and galaxies get. It grew with the disc field (+1.8 to -9.8 % in b).
All one-sided effects together: 0.561 (a), 0.511 (b). H0 = 73 throughout: 0.471 / 0.390.

## 5. Ladder against flow

| | gap of ln a0 | chance by relabelling | kappa canonical, ladder and flow |
|---|---|---|---|
| (a) round | +0.478 +- 0.210 | 4.4 % | |
| (a) disc | +0.468 +- 0.209 | 5.1 % | 0.587, 0.368 |
| (b) round | +0.081 +- 0.184 | 67 % | |
| (b) disc | +0.188 +- 0.186 | 35 % | 0.535, 0.447 |

- It survives the disc correction in route (a), at 2.2 sigma. In route (b) it is 1.0 sigma. It is not established.
- **A handful?** Not by the planned rule, narrowly: three removals leave 0.213 against an error of 0.209; four (UGC07125, NGC2915, NGC3109, UGC08286) leave 0.143. The removal picks the worst
  galaxies on purpose; 24 % of random splits of that size shrink as much, so this split is no more fragile than chance ones.
- Depth does not explain it (median gN 4.4e-12 and 4.5e-12). Flow distances shorter by 19 % (a) or 13 % (b) would close it; their quoted errors are 30 % (median) each. It is in the budget in full.

## 6. Mocks

36 mocks, direct solutions, three hidden a0 (1.242, 1.265, 0.817e-10), hash of the sealed file printed before the analysis. Pooled shift of ln a0: (a) +0.002 +- 0.013, (b) -0.015 +- 0.007, that is
0.02 and 0.18 of the statistical error (limit 0.33). Per hidden value: up to 0.028 (a) and 0.029 (b). Mutations: round relation caught in route (a) (0.53) but not in (b) (0.10); helium dropped caught in both (2.2, 1.6).
Mocks scatter by 7.8 and 4.4 %, less than the real resampling errors, which are used.

## 7. Closed forms on record

| form | canonical | alt |
|---|---|---|
| 0.505 | +0.11 sigma, inside 68 % | +1.14, inside 95 % |
| 0.55 | +0.58, inside 68 % | +1.60, inside 95 % |
| 0.59 | +0.96, inside 68 % | +1.98, just outside 95 % |
| 0.713 | +1.98, on the edge, just outside 95 % | +3.00, outside |
| 0.756 | +2.29, outside 95 % | +3.32, outside |

Agreement with any of them, 1/2 included, is not evidence: the 68 % window holds 8 % and the 95 % window 16 to 17 % of 1179 simple closed forms. Disagreement is weak too: the inner discs alone
give 0.711, and with the 25.7 % error 0.713 is well inside 95 % (canonical). No form is confirmed or excluded.

## 8. Lean

SHO23.lean, eight theorems, exit 0, standard axioms: `len_scale`, `flux_scale` and `correction_scale` (masses and a0 times one factor leave the correction unchanged), `nu_pos`, `nu_inverts`,
`flux_newton` (nu g_N carries the Newtonian flux), `kuzmin_len`, `round_overstates` (with a vertical pull present, the round relation gives too much). In SHO23_MUTATE.lean each of the eight altered copies fails.
Not certified: that the Kuzmin field is curl-free (pen and paper, one line), the solver, the measured a0.

## 9. Files

PLAN.md, DEPARTURES.md, run_all.sh; sho23_solver.py, sho23_solver_test.py, sho23_field.py (tables/), sho23_core.py, sho23_fit.py (sho23_fit.json, bootstrap.npz), sho23_mocks.py (sealed file, speeds, fits),
sho23.py, sho23_after.py, each with .out and, where a control exists, _MUTATE.out; SHO23.lean, SHO23_MUTATE.lean, compile.txt, compile_MUTATE.txt.
