# QW31_FORMSHAPE — FROZEN CRITERIA

Committed alone, before any script, harness or number exists in this folder. Never edited after
the commit; changes go in DEPARTURES.md.

## Why

QW29 (FORM-REPLICATES) validated the one-parameter form with the linear z(s_q) term out of half.
This lane asks a narrower question: is the **shape** of the s_q dependence right — linear in
s_q, or does another transform of s_q predict the untouched half better? Compute-only, same
9,855 kept groups, same pipeline.

## Design

- Sample: the QW21 pipeline's 9,855 kept rows; residual r (form B) and Model E controls exactly
  as QW27/QW29: CTL = [lM = log10 M_ap, lM^2, N, log10 N] + z(lgR), z(lgR)^2, z(zc), z(cd),
  z(gap), z(gr), z(F10), z(F11).
- Halves: HEALPix nside 8 pixel parity (A = even, B = odd). Every standardisation (covariates
  and the transforms) uses the half-A Model E rows only (mEA), applied to both halves.
- For each shape T(s_q), fit on half A (OLS) and predict half B. R^2_B(T) =
  1 - var(r_B - p_B)/var(r_B) with p_B the A-coefficient prediction. R^2_A printed too.

## Candidate shapes (applied to s_q, then standardised on mEA)

 1. **linear**: s_q  (the QW29 baseline)
 2. **logit**: log((s_q + 0.01)/(1 - s_q + 0.01))
 3. **sqrt**: sqrt(s_q)
 4. **square**: s_q^2
 5. **step**: I(s_q > median_A)
 6. **hinge (2 params)**: s_q and max(0, s_q - median_A)
 7. **deciles**: nine indicator columns I(s_q > q_i), i = 1..9, q_i the half-A decile cut points

## Word

- **FORM-LINEAR-ADEQUATE**: no alternative has R^2_B > R^2_B(linear) + 0.003.
- **FORM-NONLINEAR-BETTER**: some alternative has R^2_B > R^2_B(linear) + 0.003 (the best
  alternative is named).
- **VOID**: a control fails.

## Controls (canonical footing)

- **K0.** The linear baseline half-A fit must reproduce QW29: beta_A +0.0494, SE 0.0050,
  z +9.81; half B beta_B +0.0607, SE 0.0055, z +11.10; held-out R^2_B 0.2304 (within 2e-3).
  Else VOID.
- **T1 planted step twin (must bite).** On the same rows: y_twin = r - 0.0543 z(s_q) + 0.0543
  z(step) (both z's from the same half-A standardisation), canonical footing. The scan's
  statistic on y_twin must give R^2_B(step) > R^2_B(linear) + 0.003 (i.e. the procedure detects
  a planted nonlinearity). Else VOID.

## Printed only

- for each shape: number of columns, R^2_A, R^2_B, ΔR^2_B vs the linear baseline;
- the base-only model (no s_q term) R^2_B for reference;
- the same on both footings.
