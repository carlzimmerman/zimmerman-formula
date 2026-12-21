kappa = 0.533 +- 0.039 (stat) +- 0.078 (sys) canonical; kappa = 0.441 +- 0.032 (stat) +- 0.065 (sys) alt (never pooled)

Information only. No gate word moves; kappa = 1/2 stays FITTED, and agreement with 1/2 is not evidence for a derivation.
The plan was written before any a0 of this lane; one planned control failed and its cause was fixed afterwards (DEPARTURES.md, item 1).

## 1. Final windows (H0 = 67.4, Omega_L = 0.6847, adopted law mu = x/(1+x))

| footing | kappa | total error | 68 % | 95 % | 1/2 |
|---|---|---|---|---|---|
| canonical (dark-energy density) | 0.533 | 0.087 (16.4 %) | 0.452 to 0.628 | 0.386 to 0.735 | inside both, 0.39 sigma below the value |
| alt (critical density) | 0.441 | 0.072 (16.4 %) | 0.374 to 0.519 | 0.320 to 0.608 | inside both, 0.77 sigma above the value |

a0 = 9.98e-11 m/s^2 for both; only the density differs (factor sqrt(0.6847) = 0.827).

**Treat 16 % as the low end of the error.** Two parts of it lean on the method:
- Disc geometry has opposite signs in the two routes and partly cancels. With one sign the total is 19.5 % (value 0.542 canonical).
- Route B lets each galaxy's mass-to-light move, and the assumed law then pulls a common shift back: 20 % more stellar mass
  moves it by only 1.4 %. With one fixed mass-to-light for all, the same step moves kappa by 18 to 19 %. If that pull-back is not trusted the total
  is 21.5 %: canonical 0.53, 68 per cent 0.42 to 0.65; alt 0.44, 0.35 to 0.54. (Computed after the result, not the final number.)

## 2. Why the old values differ

Most of the spread is choices, not data: nearly all use the same SPARC galaxies. Values are canonical; "chain" = reproduced in `sho15_old.out` by
switching one setting at a time, "read" = from the script or its output.

| row | value | sample, estimator | law | mass-to-light | flow distances | why it sits there |
|---|---|---|---|---|---|---|
| K159 | 0.459 | 175 galaxies, least squares in log g | usual | disc free 0.05 to 1.5 per galaxy, no prior | H0 = 73 | the free mass-to-light takes up part of the pull (chain: 0.452; fixed at 0.5: 0.577). Alt 0.381 is the same a0 |
| K004 | 0.575 | same data, profile likelihood, a0 = 1.077e-10 | sqrt(1 + 1/y) | free per galaxy | 73 | the law alone: K159 with this law gives 0.577 (chain) |
| K190 | none in the register | cites the same profile likelihood as K004 | same | same | 73 | not independent of K004 |
| K019 | 0.47 | gas and star classes fitted apart | usual | 0.5, star class 0.5 to 0.9 | 73 | classes give 0.457 and 0.666 at 0.5; they meet near 0.46 to 0.48 once the star class has 0.6 (read; 0.47 is not printed) |
| K042 | 0.67 | 153 galaxies | sqrt(1 + 1/y) | 0.56 fixed | 73 | a0 = 1.248e-10 (read); the usual law there gives 0.53 (chain) |
| K368 | 0.374, 0.413 +- 0.095 | 27 gas-dominated galaxies, line g^2 - gN^2 = a0 gN | sqrt(1 + 1/y) | 0.5 | 73 | point weights let a few galaxies decide: one value per galaxy gives 0.544, ladder distances only 0.539 (chain; record 0.537) |
| K406 | 0.465 +- 0.076 | Tully-Fisher intercept, deep part | none in the limit, a correction at finite depth | 0.70 | 73 | high mass-to-light; 0.5 would raise the plain intercept by about a fifth (chain) |
| K483 | 0.530 | weighted mean of 0.551 (shape only) and K406 | mixed | mixed | 73 | arithmetic, no new data |
| K558-A | 0.450 +- 0.073 | K406 | as K406 | 0.70 | 67.4 | K406 with consistent distances |
| K558-B | 0.58 +- 0.18 | shape of the relation, free vertical offset | usual | 0.6, bulge 0.7 | 67.4 | set by the bulge mass-to-light |
| K558-C | 0.43 +- 0.08 | profile likelihood | usual; the sqrt law gives 0.539 | free per galaxy | 67.4 | as K159 with consistent distances (chain: 0.413) |
| K188 | no value | statement of the empirical case | | | | nothing to compare |
| SHO7 | 0.551 (alt 0.456) | 149 galaxies, nuisances integrated out | usual family, shape free | 0.5 +- 0.1 dex per galaxy | 73 | distances not made consistent with rho; doing so gives 0.535 |
| criteria | 0.59 +- 0.12 | no script | | | | see below |

**Density:** all canonical values above use the dark-energy density with H0 = 67.4, so it is not a cause of the spread (alt values are 0.83 times them).
**Size of each choice** (chain 1): mass-to-light 0.5 to 0.6 to 0.7 gives 0.560, 0.459, 0.382; the law up to 28 %; flow distances at 73 in place of 67.4 raise
kappa by 9 to 13 %; the errV cut by 6 %.
**0.59 +- 0.12:** no file on record derives it. The arithmetic fits a0 = 1.10e-10, the centre of nine published and own fits (K099, 0.588), with the
published 20 % mass-to-light systematic (0.118). This is an inference. K099 itself gives 12 %, that is +- 0.07. The centre is high because those fits use H0 = 73 distances with a
density at 67.4. K504 (ten gas-dominated galaxies on ladder distances) also gives 0.59.

## 3. This measurement

| route | galaxies, points | a0 (m/s^2) | canonical | alt | stat | sys |
|---|---|---|---|---|---|---|
| A: outer points of gas-dominated galaxies, no nuisance fitted | 41, 257 | 9.34e-11 | 0.499 | 0.413 | 11.3 % | 28.6 % |
| B: whole relation, four nuisances per galaxy integrated out | 149, 2700 | 1.03e-10 | 0.548 | 0.453 | 7.7 % | 18.2 % |

They differ by 0.25 sigma. They share galaxies (correlation of the statistical errors 0.37, measured with a common resampling), so they are two methods,
not two data sets. Weight of A by minimum variance: 0.30.

Shift of kappa in per cent (J: size is a judgement; one-sided: the tables leave the effect out, the full shift counts, the centre is not moved):

| item | A | B | combined | total error without it |
|---|---|---|---|---|
| disc geometry against the round relation (one-sided, formula exact only for a Kuzmin disc) | +10.8 | -15.0 | -7.3 | 12.8 |
| pressure support, 8 km/s (one-sided, J) | +10.1 | +4.8 | +6.4 | 15.1 |
| distance scale, 3 % (J) | -6.7 | -5.1 | -5.5 | 15.4 |
| gas flux scale, 7 % (J) | -6.5 | -4.3 | -4.9 | 15.6 |
| error model (weights or floor) | -20.3 | +1.8 | -4.8 | 15.3 |
| inclination, common third of the quoted error (J) | -6.6 | -3.3 | -4.3 | 15.8 |
| stellar mass-to-light, 20 % (J) | -5.9 | -1.4 | -2.7 | 16.2 |
| helium and metals 1.33 to 1.38 (one-sided) | -3.4 | -2.3 | -2.6 | 16.2 |
| law shape, usual relation | +0.3 | -3.3 | -2.2 | 16.2 |
| external field 0.03 a0 (one-sided, J) | +2.2 | +1.6 | +1.8 | 16.3 |
| quality cut | +1.5 | -2.2 | -1.1 | 16.4 |
| molecular gas, 7 % of the stars (one-sided) | -2.1 | -0.4 | -0.9 | 16.4 |
| statistical | 11.3 | 7.7 | 7.4 | 14.7 |

All one-sided effects applied together: 0.519 canonical, 0.430 alt.

**Single improvement that shrinks the error most:** the true disc field for each galaxy in place of the round relation (16.4 to 12.8 %). It needs a
field solver, not new data. More galaxies alone would reach 14.7 % at best. On the cautious reading of section 1, the stellar mass-to-light scale matters as much.

**Weak spots seen beside the result (kappa canonical, A and B):**
- Route A splits by distance method: ladder 0.567 (16 galaxies), Hubble flow 0.343 (23). Route B: 0.569 and 0.524. Nearby dwarfs have poor flow
  distances. The split is not an item of the budget.
- Quality 1 only: 0.563 and 0.594. No bulges: 0.499 and 0.488. Cuts of route A: 0.476 to 0.499.
- LITTLE THINGS curves in place of SPARC's for three dwarfs: 0.500 against 0.499.

## 4. H0

Fixed a0: kappa goes as 1/H0. In the deep limit a0 goes as 1/D^2 and flow distances as 1/H0, so kappa goes as H0^+1 for flow and H0^-1 for ladder distances
(Lean: `flow`, `ladder`, `mixed`). Measured powers:

| sample | A | B |
|---|---|---|
| flow | +1.29 (points not fully deep, so a0 falls faster than 1/D^2) | +0.23 (fitted distances take up most of the shift) |
| ladder | -1.00 | -1.00 |
| all | -0.27 | -0.59 |

At H0 = 73 throughout: 0.512 canonical, 0.424 alt.

## 5. Closed forms by chance

In a fixed set of 1179 closed forms, 10.0 % fall in the old window 0.47 to 0.71. New 68 per cent windows: 7.1 % (canonical), 7.5 % (alt), so the criteria's "1 in 7"
becomes about 1 in 10. The 95 per cent windows hold 14.9 % and 13.9 %: about 1 in 5. The measurement cannot tell 1/2 from its neighbours.

## 6. Controls

- Mocks, 100 at each of a0 = 0.9e-10 and 1.2e-10: route A off by 0.04 to 0.07, route B by 0.16 of the statistical error (limit 0.33). As planned, route B
  first failed with 0.36 and 0.37.
- The mocks scatter less than the resampled data (A 7 to 8 % against 11.3, B 4 % against 7.7): real galaxies differ by more than the quoted errors. The larger, resampled error is used.
- Mutations: helium factor dropped (+0.14 to +0.26 in ln a0) and critical density read as dark-energy density: all five tests fail, as they must.
- Route B's likelihood equals SHO7's code at a common setting; route A's median agrees with direct inversion a0 = g^2/gN - g (0.407 both).

## 7. Lean

SHO15.lean, nine theorems, standard axioms only, exit 0: `unit_closed` (G drops out), `footings`, `ladder`, `deep_distance`, `flow`, `mixed`, `law_inverse`,
`canonical_value` (1.8720e-10 to 1.8721e-10), `alt_value` (2.2623e-10 to 2.2625e-10). In SHO15_MUTATE.lean all nine altered copies fail to compile.
Lean certifies the unit chain and the scaling, not the measured a0.

## 8. Files

PLAN.md, DEPARTURES.md, run_all.sh; sho15_core.py, sho15_fit.py (sho15_fit.json, bootstrap.npz), sho15_mocks.py, sho15_old.py, sho15.py with .out and _MUTATE.out;
sho15_fit_firstrun.json and sho15_mocks_firstrun.out (planned version); SHO15.lean, SHO15_MUTATE.lean, compile.txt, compile_MUTATE.txt.
