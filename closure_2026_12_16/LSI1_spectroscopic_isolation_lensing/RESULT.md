# LSI1 RESULT: form B's lensing profile around spectroscopically isolated DESI lenses on KiDS-Legacy

Criteria: FROZEN_CRITERIA.md (origin 0cecf2a6ed, committed alone first). Departures D1-D4 in DEPARTURES.md, each written
before the numbers it touches. One grade, no re-run. Information for Carl's decision on G11a; changes no gate word.

## The word (frozen rule, per footing, never pooled)

| footing | frozen word | would-be word without the failed control |
|---|---|---|
| canonical | **NOT EVALUABLE** | FAILS WITH SPECTROSCOPIC ISOLATION |
| alt | **NOT EVALUABLE** | FAILS WITH SPECTROSCOPIC ISOLATION |

NOT EVALUABLE because control K3 fails: the PHOTO twin (the same lenses re-selected on redshifts given KiDS-like errors)
does not raise the 0.5-1.1 Mpc signal (paired jackknife -0.94 sigma, line >= +2). The lane could not see the effect it was
built to remove, so it cannot say whether removing it helps form B.

G11a's frozen word for form B is unchanged: FAILS.

## The numbers

ISO1: 13,867 DESI DR1 BGS centrals with source pairs (1-Mpc spectroscopic veto, 8.5 <= log M* < 11.0, matched to KiDS
bright). A = data / model per radius group; * outside 2 sigma.

| canonical | 0.08-0.13 Mpc | 0.15-0.25 | 0.28-0.45 | 0.5-1.1 | 1.3-2.7 | chi^2 | p |
|---|---|---|---|---|---|---|---|
| D-ABS | 0.749 +- 0.287 | 1.000 +- 0.278 | 0.516 +- 0.271 | -0.160 +- 0.287 * | -1.640 +- 0.663 * | 85.3 / 48 | 0.0007 |
| D-SHAPE (inner-anchored) | | | 0.687 +- 0.248 | -0.017 +- 0.266 * | -0.818 +- 0.590 * | 56.2 / 32 | 0.005 |

Alt reads the same within 0.06 in every cell (D-ABS 0.5-1.1 Mpc -0.158 +- 0.285; chi^2 86.1, p 0.0006).

**Headline (0.5-1.1 Mpc, data / model):** ISO1 -0.16 +- 0.29 here, against 1.217 / 1.209 for KLG1's photo-z host-free
lenses on the same shear. The sign of the miss has flipped: KLG1's data sat 22 % ABOVE form B; around these lenses
the measured outer signal is far BELOW it. The inner groups (0.08-0.45 Mpc) agree with form B within 2 sigma.

Fragility: variants m and p and the per-group jackknife covariance (F2) all fail the same way. ISO2 (2-Mpc veto, 4,964
lenses, information): 0.5-1.1 Mpc A -0.75 +- 0.42. PHOTO (17,403 lenses): -0.21 +- 0.26.

## Controls

| control | result |
|---|---|
| K0 estimator reproduction | PASS: the LSI1 staging path with KLG1's inputs reproduces klg1_perlens_LEGACY.npz exactly (max rel 0) on every HF230 lens and every random |
| K1 lens count | PASS: 13,867 >= 5,000 |
| K2 cross shear | PASS: chi^2 59.8 / 48, p 0.118 |
| **K3 PHOTO twin bites** | **FAIL**: pooled 0.5-1.1 Mpc ESD ISO1 -0.70, PHOTO -1.05 Msun/pc^2, -0.94 sigma |
| K4 model reproduction | PASS: patched harness = unpatched on HF230 to 0 relative; KLG1's Legacy CENTRAL chi^2 reproduced to 0 |
| MUTATE | PASS, but it bites trivially: the measured groups already fail, so multiplying by 10^0.185 cannot rescue them |
| Lean | LSI1.lean exit 0 (12 theorems: the failing groups on both forms, power, K3 below its line, K2); LSI1_MUTATE.lean exit 1, 12 errors |

## Why the outer signal is near zero (diagnostic, after the grade; diag_signal.py / .out)

Lens-only tangential ESD pooled over mass bins (Msun/pc^2), no random subtraction:

| R (Mpc) | 0.55 | 0.75 | 1.02 | 1.39 | 1.89 | 2.57 |
|---|---|---|---|---|---|---|
| ISO1 (DESI, spectroscopic isolation) | 0.97 | -0.02 | -0.61 | -0.05 | -0.38 | -0.30 |
| PHOTO twin | 0.96 | -0.00 | -0.48 | -0.57 | -0.73 | -0.59 |
| KLG1 HF230 (KiDS bright, photo-z isolation) | 5.41 | 4.41 | 2.46 | 1.62 | 0.65 | 0.24 |
| random points around ISO1 | 0.95 | 0.43 | 0.44 | 1.49 | 0.47 | 0.55 |

- Around these lenses the raw outer signal is consistent with zero, the same size as the random-point offset (0.4-1.5).
  Subtracting the randoms (the frozen D-ABS form) drives it negative. The outer measurement sits at the shear's additive
  systematics floor, so it cannot separate physics from systematics.
- The near-zero outer signal holds for the PHOTO twin as well, which is why K3 fails: on this sample the contamination
  Li et al. describe does not show up when only redshift errors are added. The twin here is weaker than theirs: it
  re-runs this lane's 1-Mpc, half-mass veto, while Mistele et al.'s photo-z selection used 3-4 Mpc and a tenth of the
  lens mass. 41 % of PHOTO lenses fail the spectroscopic veto (Li et al. report about 3 in 4 for theirs).
- The two samples also differ beyond isolation: ISO1's median z is 0.18 (KLG1 0.32), its masses are DESI's LOGMSTAR
  rather than KiDS LePhare, and its lenses are DESI group centrals. The lane does not separate these.

## Scope and limits

- Half the DESI candidates fall outside KiDS bright-sample coverage (D2, D4), so ISO1 is 13,867, not the scout's 50,091.
- Information rows not run: Li et al.'s NFW inner-fit prediction and LFX1's LCDM chain.
- What this lane does and does not show: it does not rescue G11a (the 0.5-1.1 Mpc group does not move toward 1; it
  overshoots far below), and it does not add a clean fail either (K3). The robust part is the inner agreement and the
  contrast with KLG1: the same shear, the same estimator, the same model give 1.22 around photo-z-isolated KiDS lenses
  and about 0 around spectroscopically isolated DESI centrals.

kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy is a gravitating field component, never a
particle. Adopts nothing; changes no gate word.
