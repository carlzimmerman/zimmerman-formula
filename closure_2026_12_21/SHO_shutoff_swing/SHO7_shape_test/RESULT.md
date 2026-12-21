R1-UNDECIDED on both footings (F2 the same; the families disagree: F3 fails, F4 fails by the frozen rule and is undecided once the 0.05 dex limit on systematics applies)

Information only. No gate word moves. kappa = 1/2 stays FITTED and nothing here derives it. PLAN.md was written before any
fit. One fitting error was found and fixed after the first result was seen; no word changed (DEPARTURES.md, item 1).

## 1. Primary test (F1: nu = 1 + a/(e^(a sqrt s) - 1))

149 SPARC galaxies, 2700 points, raw mass models; mass-to-light, distance and inclination integrated out per galaxy.

| | value | statistical | systematic |
|---|---|---|---|
| a | 1.054 | 0.191 | 0.297 |
| log10 a0 | -9.986 (a0 = 1.03e-10 m/s^2) | 0.038 | 0.018 |

T = log10[a0/(c sqrt(G rho))] - log10[sqrt(30/pi^3) a^(3/2)]; zero if R1 holds. Footings are never pooled.

| footing | kappa from a0 | kappa from a | T (dex) | stat | sys | sigma_T | T/sigma_T | word |
|---|---|---|---|---|---|---|---|---|
| canonical | 0.551 | 1.065 | -0.286 | 0.112 | 0.151 | 0.188 | 1.5 | R1-UNDECIDED |
| alt | 0.456 | 1.065 | -0.368 | 0.112 | 0.151 | 0.188 | 2.0 (1.96) | R1-UNDECIDED |

The systematic part is mass-to-light (0.143) and error floor (0.050). It is above the 0.05 dex limit, so the word is
UNDECIDED whatever T is. The frozen rule alone gives the same word. The statistical part alone is also above 0.05, so
SPARC could not have returned HOLDS with this method.
The central value leans against R1: the shape asks for a kappa about twice the measured one. On statistics alone the lean is
2.6 (canonical) and 3.3 sigma (alt); T is above zero in 0.95 and 0.20 per cent of the resamples.
R1 at the measured a0 needs a = 0.68 (canonical) or 0.60 (alt).

## 2. What moves the result (T canonical; subtract 0.082 for alt)

| change | a | log10 a0 | T |
|---|---|---|---|
| baseline: centre 0.5, fitted floor (4.6 per cent of V) | 1.054 | -9.986 | -0.286 |
| mass-to-light centre 0.6 | 1.336 | -9.975 | -0.429 |
| floor 5 km/s | 0.997 | -10.000 | -0.263 |
| no floor | 0.960 | -9.997 | -0.236 |
| the 31 bulge galaxies removed | 1.200 | -10.013 | -0.397 |
| bulge galaxies only | 0.887 | -9.872 | -0.059 |
| quality 1 only (93 galaxies) | 0.797 | -9.958 | -0.075 |
| flow distances at H0 = 67.4 | 1.078 | -9.999 | -0.313 |
| R below 1 kpc removed | 1.025 | -9.991 | -0.273 |
| profile in place of marginal likelihood | 1.059 | -9.987 | -0.289 |
| one galaxy left out, largest shift (UGC06787) | | | +0.045 |

**Degeneracy.** a follows the mass-to-light centre: 0.64 at 0.40, 0.87 at 0.45, 1.05 at 0.50, 1.34 at 0.60, 1.58 at 0.70, while
log a0 stays within 0.03 dex. At centre 0.40 R1 would hold (T = +0.04); at 0.60 it is off by -0.43. With the centre free the
fit gives centre 0.557 +- 0.046, a = 1.22 +- 0.26, log a0 = -9.979 +- 0.036, T = -0.375 +- 0.123 (canonical), -0.457 +- 0.123
(alt), statistical only. Correlations: a with log a0 +0.39, a with centre +0.51, log a0 with centre -0.08. That free centre
leans on the family being right, so it is not used for the word.

## 3. Second families (same test; reported beside the primary)

| family | shape (stat, sys) | log10 a0 | T canonical / alt | sigma_T | word | -2lnL minus F1 |
|---|---|---|---|---|---|---|
| F2 | d = 1.05 (0.12, 0.20) | -9.981 | -0.312 / -0.395 | 0.244 | UNDECIDED | -0.4 +- 2.2 |
| F3 | n = 1.10 (0.12, 0.25) | -9.960 | kappa = 0, T infinite; n = 2 is 3.3 sigma away | - | FAILS | +13.4 +- 10.7 |
| F4 | X = 5.3 (1.0, 1.3) | -10.003 | -0.581 / -0.663 | 0.118 | UNDECIDED (frozen rule alone: FAILS) | -24.5 +- 17.3 |

- The data do not tell the families apart: the largest difference is 1.4 times its galaxy-to-galaxy error.
- F3 fails because a power tail with n near 1 makes Delta infinite, so the reading gives kappa = 0.
- F4 is not a detection of an end of the law at 5 a0. Its bootstrap has a long tail: 2.0 per cent of the resamples run to the
  edge of the grid (no end seen) and 2.3 per cent have X above 50.
- Equally good curves near s = 1 imply kappa of 0, 1.1 or 2.0. The rotation curves fix the shape near a0; kappa
  depends on the tail, which comes from the assumed form. This limits the test more than the error bars do.

## 4. Shape-free upper bound

1 - mu is above zero by 2 sigma, mass-to-light shift included, up to g = 2.5e-10 m/s^2, x_max = 2.4.

| mass-to-light centre | Delta(x < x_max) | kappa at most | 95 per cent |
|---|---|---|---|
| 0.5 | 2.51 +- 0.20 | 3.16 | 3.39 |
| 0.6 | 1.86 +- 0.23 | 3.68 | 4.14 |

So kappa < 4.1 at the weaker centre. The bound is true but far above the window 0.47 to 0.71. Points were binned in the observed
pull, which pushes 1 - mu up a little; the simple law gives Delta = 2.4 to the same x.

## 5. Checks

- **Mocks** (100 each; a = 1 and a = 0.637; white and radius-correlated noise): a and log a0 recovered within 1 single-mock
  sigma in all four. A small bias is resolved: log a0 low by 0.009 to 0.013 dex, a high by 0.02 to 0.03, T low by 0.02 to 0.03.
  It is not corrected for; removing it would bring T nearer zero, to about -0.26 (canonical).
- **Bootstrap error** matches the mock scatter within 12 per cent. The real statistical error is somewhat larger than in the
  correlated-noise mocks and 2.5 times the error found by treating points as independent. Monte Carlo error on sigma: about 2 per cent.
- **Mutation:** exponent 1/2 in R1 moves T by -0.21 dex on mocks where R1 is true, 4.7 to 7.9 single-mock sigma; caught.
- **Independent route:** medians in bins of baryonic pull, bias removed with mocks, give a = 0.73 +- 0.22,
  log a0 = -9.968 +- 0.043, T = -0.03 (canonical). It agrees with the main fit within 2 combined sigma, yet its central value sits on R1.
  This is one more sign that the central T depends on the method.
- Nuisance minima agree with scipy and with 20 random starts; the Laplace integral agrees with sampling within 0.3 in -2lnL.
- Not in the budget: the exact disc field in place of the algebraic relation, external fields, non-circular motion,
  mass-to-light gradients.

## 6. What the words would and would not mean

- UNDECIDED: SPARC with these priors neither supports nor excludes R1. It is not a near-pass.
- HOLDS would have replaced one measured number (kappa) by another (a), with nothing fixing a. It would not derive 1/2.
- FAILS would have excluded the offset reading together with this one family, not the reading itself, since the tail is assumed.
- What would decide it: the mass-to-light centre known to better than 7 per cent (a shift of 0.1 moves T by 0.143 dex, so
  0.035 already uses the whole 0.05) and a statistical error cut by more than half.

## 7. Derivation, with Lean theorem names

Lean certifies that the conclusions follow from the premises, not the premises. 32 theorems and lemmas, standard axioms only.

1. Premise (law): x = s nu(s), nu = 1 + a/(e^(a sqrt s) - 1), 0 < a <= 2. [`f_is_law`]
2. Int y^3/(e^(ay) - 1) dy = pi^4/(15 a^4), hence Delta = 4 pi^4/(15 a^3). [`bose_integral`, `Delta_thermal`, copied from SHO3;
   such a mu exists: `mu_exists`]
3. sqrt(8 pi/Delta) = sqrt(30/pi^3) a^(3/2). [`kappa_family`]
4. Premise (offset reading, P1 and P2): rho c^2 = a0^2 Delta/(8 pi G). Then R1. [`R1_from_reading`]
5. The right side of R1 rises strictly with a; at fixed rho, a and a0 determine each other; a^3 = k^2 pi^3/30 with
   k = a0/(c sqrt(G rho)). [`R1_strictMono`, `R1_one_to_one`, `R1_inverse`]
6. nu(s) - 1/sqrt s tends to 1 - a/2 as s goes to 0, so a is visible in the shape. [`small_s`]

SHO7_MUTATE.lean keeps the true file and adds one altered copy of each of the ten main theorems; all ten fail.
Not certified: every number taken from data, and Delta for F2, F3, F4 (numerical integration).

## 8. Files

PLAN.md, DEPARTURES.md, run_all.sh; sho7_core.py, sho7_mocks.py, sho7_fit.py, sho7.py, sho7_check.py with .out files;
sho7_MUTATE.out, sho7_mocks_MUTATE.out; sho7_results.json (all numbers, data checksums), mocks.json, fit_raw.json,
bootstrap_draws.npz; SHO7.lean, SHO7_MUTATE.lean, compile.txt, compile_MUTATE.txt.
