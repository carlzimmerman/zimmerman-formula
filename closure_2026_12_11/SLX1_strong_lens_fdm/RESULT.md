# SLX1 RESULT: form B's dark fraction inside the Einstein radius of 70 SLACS lenses

Criteria `FROZEN_CRITERIA.md` (commit 454be97b04, alone, before any number). Carl's decision (2026-12-11). Information
only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. No network; the
table read is the record's committed Auger+2009 SLACS IX table (SHA-256 matches the frozen value). No departures from
the criteria.

## Words (primary band V; I beside)

| cell | word |
|---|---|
| canonical, Chabrier | **UNDER-PREDICTS** (by 33.5 points of f_DM; M_pred/M_E 0.54) |
| alt, Chabrier | **UNDER-PREDICTS** (by 30.9 points; M_pred/M_E 0.56) |
| canonical, Salpeter | **FORM B MATCHES SLACS M(<R_E) (Salpeter)**, BAND-SENSITIVE: I gives UNDER-PREDICTS |
| alt, Salpeter | **FORM B MATCHES SLACS M(<R_E) (Salpeter)**, BAND-SENSITIVE: I gives UNDER-PREDICTS |

The Salpeter match sits on the line: median pull -0.95 (canonical) and -0.73 (alt) against the frozen bound 1, with
the bootstrap interval of the canonical median [-1.12, -0.58] crossing it; with I-band radii the pull is -1.21 / -1.04
and the word is UNDER. The match comes from Auger's per-lens errors on f_* (median 0.13 at Salpeter, 0.075 at
Chabrier), not from a small offset: form B still gives only 0.86 / 0.88 of the Einstein mass at Salpeter. Lenses
within 2 sigma: 83% / 89% at Salpeter, 13% / 16% at Chabrier (canonical / alt).

## Numbers (V; per lens, medians with 16-84 percentiles)

| cell | f_DM predicted (cylinder) | f_DM from lens data (1 - f_*) | median Delta f | M_pred / M_E | pull z median [95% boot] (16-84) | boost B | g_N(R_E)/a0 |
|---|---|---|---|---|---|---|---|
| canonical Chabrier | 25.2% (21.0-29.8) | 60.5% (50.0-67.0) | -33.5 | 0.537 (0.459-0.654) | -4.32 [-5.14, -3.85] (-6.54/-2.27) | 1.337 | 5.6 |
| alt Chabrier | 28.0% (23.5-32.8) | 60.5% | -30.9 | 0.559 (0.477-0.673) | -3.96 [-4.74, -3.50] (-6.06/-2.08) | 1.389 | 4.6 |
| canonical Salpeter | 17.7% (14.6-21.9) | 31.0% (10.0-41.0) | -11.2 | 0.857 (0.726-1.079) | -0.95 [-1.12, -0.58] (-2.03/+0.31) | 1.216 | 10.0 |
| alt Salpeter | 20.0% (16.6-24.5) | 31.0% | -8.7 | 0.884 (0.748-1.101) | -0.73 [-0.95, -0.42] (-1.80/+0.43) | 1.250 | 8.3 |

I band (beside): f_pred 22.2 / 24.8% Chabrier, 15.4 / 17.5% Salpeter (canonical / alt); pulls -5.06 / -4.74, -1.21 / -1.04.

## What the brief's rough estimate missed

The local 3-D reading 1 - 1/nu_B(g_N(R_E)/a0) gives 8.4% (Salpeter) and 13.4% (Chabrier) canonical: close to the
~9% rough estimate. It is not the lensing quantity. Projected along the line of sight, the cylinder collects phantom
mass from large radii, where nu_B is large, and the predicted dark fraction roughly doubles (17.7% / 25.2%). For the
brief's own galaxy (M* = 3e11 Msun, R_E = 5 kpc), canonical: cylinder f = 21.5 / 24.7 / 28.7% for R_e = 5 / 7 / 10 kpc
(local 3-D 10.7 / 12.9 / 16.0%); alt 24.1 / 27.4 / 31.6%.

## The quotable line (canonical and alt kept apart)

Form B (law on the stars, no external field, de Vaucouleurs stars, lensing mass projected along the line of sight)
predicts f_DM(<R_E) = 25% (16-84 percentile 21-30%) for the 70 SLACS lenses of Auger et al. 2009 with their Chabrier
stellar masses (28%, 24-33% on the alt footing), against 60% (50-67%) from the lens data; with Salpeter stellar masses
it predicts 18% (15-22%) (alt 20%), against 31% (10-41%). Form B needs a stellar mass at or above Salpeter to make up
an Einstein mass; at Chabrier it supplies about 54-56% of it.

## Checks

| check | result |
|---|---|
| K0a geometry | M_E from R_E, z_l, z_s, Auger's cosmology vs table: median +0.0008 dex, scatter 0.0032 dex: PASS |
| K0b Newton | nu = 1: max abs(B - 1) = 0, f_pred = 0 in every lens: PASS |
| K0c projection | projected Prugniel-Simien / exact Sersic at R/R_e 0.3, 0.6, 1, 2: 1.0050, 1.0013, 0.9998, 0.9988: PASS |
| K0d code control | h53's kernel and a0: Salpeter kappa_bar 0.8246 / 0.7938 / 0.8542 / 0.8124 vs committed 0.825 / 0.794 / 0.854 / 0.812: PASS |
| MUTATE nu_B -> 2 nu_B | every word changes (Chabrier UNDER -> MATCHES, Salpeter MATCHES -> OVER, both footings); median f_pred 62.7 / 64.0 / 58.9 / 60.0% >= 50% in every cell: BITES |
| Lean (`slx1_axioms.out`) | 10 theorems (nuB_law, nuB_gt_one, nuB_antitone, fDM_mem, fDM_mono, fDM_nuB_antitone, fDM_one, fDM_double, pull_identity, half_lt_sqrt), standard axioms only, 0 sorry, 0 errors / warnings; built standalone (lean -R), lakefile not edited |
| Lean twin (`slx1_mutate_lean.out`) | planted claims (f rises with y; nu_B < 1) fail: exit 1, 2 errors |
| peak RSS | 0.10 GB |

## Beside rows (no word)

| row | canonical Chab | canonical Salp | alt Chab | alt Salp |
|---|---|---|---|---|
| B3 gas bracket (M_b = M* (1 + 10^(-0.69 log M* + 6.63)), distributed like the stars) | 24.2% | 17.3% | 26.9% | 19.5% |
| B4 line of sight to 20 Mpc | 25.2% | 17.8% | 28.0% | 20.0% |
| B6 the same lenses under nu_RAR (h53's kernel), frozen a0 | 22.5% | 14.4% | 25.5% | 16.8% |
| B2 fully model-based M_pred/M_E (my light fraction, not Auger's f_*) | 0.487 | 0.784 | 0.507 | 0.807 |

B2 differs from the primary because a de Vaucouleurs light fraction inside R_E does not reproduce Auger's to better
than ~10% (h53 validation B); the primary takes the stellar mass inside R_E from Auger's measured f_*.

## Limits, stated against interest and for

- No external field: any external field lowers the phantom, so the predicted f_DM is an upper value on this model.
- No cold-dark-energy charge inside R_E (rule 6: the law unscaled inside). If a charge sat inside R_E it would add.
- Spherical stars with one Sersic index; the lenses' own ellipticity and any colour gradient are not modelled. The V/I
  difference (2-3 points in f) is the size of that systematic here.
- Auger's f_* and its error carry his stellar-population modelling; the per-lens pull is only as good as that error.
- Same equation as h53 / CFG33 with form B's kernel; the record's earlier SLACS lines (B7, A70-A85) used other kernels
  and other estimators and are not re-graded here.

## Files

`slx1.py` (grader), `slx1.out` / `slx1.json` (main), `slx1_MUTATE.out` / `slx1_MUTATE.json`, `SLX1.lean`,
`mutate/SLX1_MUTATE.lean`, `build_slx1.sh`, `slx1_axioms.out`, `slx1_mutate_lean.out`.
