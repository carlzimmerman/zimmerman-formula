# CSA1 amendment A2 (2026-11-19 20:36, after stage-1 fits; before the graded polished fits)

Kappa = 1/2 FITTED; X = 5.41 FITTED; not theory closed.

## What stage 1 showed (kept as found: parts/stage1/, stage1_csa1_*.out)
- L6 (LCDM) ended at its start point: PA 3740.1475, h 0.67408, X 5.4096 (321 evaluations; x equal to the start to 1e-11).
- B6 (form B, same start, same optimiser) reached PA 3733.6486: X 5.2052, h 0.68944, tau 0.0979, omega_b 0.022552.
- E1 passed exactly (B6's code path at L6's point = L6's chi2, difference 0.0). The two models are the same
  linear-era equations, so the stage-1 Delta chi2 of -6.50 is an optimiser artefact, not physics.
- Cause: the frozen procedure (copied from F1A) warm-starts each nuisance profile from the PREVIOUS evaluation's
  nuisances. With a nuisance profile whose local minima differ by about 2 chi2 (A1), the objective is path dependent
  and Nelder-Mead can stall. The Hessian, BAO / H0 prediction, M1 and M3 of stage 1 sit at the stalled L6 point
  and are superseded (kept in parts/stage1/).
- Bugs: csa1_late.py 'late' crashed on a numpy bool in json (no number printed). M2 as frozen (+5 sigma on LRG2 D_M)
  moved the data toward the model (Delta chi2 -5.3): FAIL as frozen, an arm-design error. M3 as frozen: the CPL fit
  recovered (-0.70, -1.00) but one of its two starts was the truth, and Lambda was worse by only 6.50 < 10: FAIL as
  frozen (the BAO-only mock has less power than I assumed).

## Changes (applied identically to both sides)
1. Deterministic nuisance profile: every evaluation profiles from F1A's fixed best-fit nuisances and from f1a's
   default start, keeping the lower (f1a.profile's own two-start rule). No carry-over between evaluations.
2. Polish round: L6P (LCDM) and B6P (form B) each rerun with Nelder-Mead, the frozen steps and maxfev 350, both
   starting from the better stage-1 point mapped into its own coordinates. L6P is the graded LCDM reference; B6P the
   graded form B fit. N1 unchanged (alt start), its tolerance 0.5 measured against B6P.
3. L7A, L7K start from L6P's best fit. Hessian, M1, prediction and late-time stage rerun at L6P.
4. Post hoc arms, labelled as such: M2b = the -5 sigma shift; M3b = the CPL mock refit from starts away from the truth.
   The frozen M2 and M3 results stay FAIL as frozen in RESULT.md.
