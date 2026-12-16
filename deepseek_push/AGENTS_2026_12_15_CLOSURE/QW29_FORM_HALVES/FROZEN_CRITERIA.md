# QW29_FORM_HALVES — FROZEN CRITERIA

Committed alone, before any script, harness or number exists in this folder. Never edited after
the commit; changes go in DEPARTURES.md.

## Why

QW24–QW28 left one lead: a group's satellite quiescent fraction s_q predicts form B's
velocity-dispersion residual at fixed (M_ap, N), surviving every control (gas, M/L, finder,
aperture, central split, phase space, structure, local environment, tracer velocity bias);
QW27 Model E: +0.0543 dex per SD, SE 0.0037, z +14.63, full sample. QW19 showed a trained-on-A
lasso carries to the untouched half B (z +27.1, R^2_B 0.078).

The step from correlation to a law form: write the one-parameter second-argument form down,
fit it on one half of the sky, and validate the fit on the other untouched half.

## The form

**sigma_law^4 = (4/81) G M_ap a0 x 10^(4 beta z(s_q))**  — i.e. the residual is
r_fw = beta z(s_q) + controls, with the step's size equal to an effective a0 raised by a factor
10^(4 beta) per SD of s_q.

## Halves (QW18/QW19's own split)

HEALPix nside 8, group-centre pixel: **A = pixel % 2 == 0, B = pixel % 2 == 1** over the
9,855 kept rows. Every z-score (s_q, lgR, zc, cd, gap, gr, F10, F11) is standardised with the
mean and SD of the **half-A rows of Model E only**, and those same numbers are applied to both
halves (no leakage from B).

## Models

CTL = [lM = log10 M_ap, lM^2, N_ap, log10 N_ap].
Design X = [CTL, z(lgR), z(lgR)^2, z(zc), z(cd), z(gap), z(gr), z(s_q), z(F10), z(F11)]
(QW27's Model E). Rows: the QW27 Model E rows (regime cut, all covariates finite).

- **Model E_A**: fit on half A only; beta_A = coefficient on z(s_q), SE_A by HEALPix-pixel
  delete-one jackknife within A; z_A = beta_A / SE_A.
- **Model E_B**: the same design on half B only (A-standardised z); beta_B, SE_B (jackknife
  within B); z_B.
- **Consistency**: z_diff = (beta_A - beta_B) / sqrt(SE_A^2 + SE_B^2).
- **Held-out law-form check**: p_B = the Model E_A prediction (all A coefficients) on the B
  rows; e_B = r_fw,B - p_B; regress e_B on z(s_q) on B: s_hold and its pixel-jackknife z
  (z_hold) — zero if the form is right.
- **R^2 on B**: 1 - var(e_B)/var(r_fw,B) (E_A coefficients), and with E_B refitted on B;
  form B alone is R^2 = 0 by construction (residual defined against it).

## Words (per footing)

- **FORM-REPLICATES**: beta_A >= 5 (positive), beta_B >= 5 (positive), z_diff < 2, and
  |z_hold| < 2.
- **FORM-SHIFTS**: z_diff >= 2 or |z_hold| >= 2 (the halves disagree).
- **FORM-LANDING**: otherwise (a half below 5 and consistent).
- **VOID**: a control fails.

The lane word is the canonical and the alt word reported as they are; never pooled.

## Controls (canonical footing for the graded checks)

- **K0.** Full-sample QW27 Model E reprint: +0.0543 / 0.0037 / z +14.63 / n 9854. Else VOID.
- **K1.** Permute z(s_q) 200 times (default_rng(29)) inside Model E_A on half A: z >= 5 in
  0/200 and z >= 3 in <= 10/200. Else VOID.
- **T1 twin (must bite).** On half A: w = unit-SD residual of z(lgR) after OLS on
  [1, CTL, z(s_q)] on the Model E_A rows; r_twin = r_fw - beta_A z(s_q) + 0.0730 w; fit Model E_A
  with its lgR column replaced by w: must give |z(s_q)| < 2 and z(w) >= 5.

## Printed only

- n_A, n_B; beta_A, SE_A, z_A; beta_B, SE_B, z_B; z_diff; s_hold, z_hold; R^2_B (E_A
  coefficients; E_B refit; form B = 0);
- the A and B coefficient vectors;
- the same with F4 in place of s_q;
- also the full-sample Model E numbers for reference (already K0).

## Reading

Information only. Adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED;
footings never pooled.
