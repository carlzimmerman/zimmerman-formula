# ARA7 — FROZEN CRITERIA: a calibrated mutation search over concrete actions, with both DR4 readings side by side

> The registered Gaia DR4 wide-binary label is UNDECIDED on both footings (`outcome_map_dr4.out`, 8dd8f50f84). Nothing
> here reads the fit as a pass or a fail. kappa = 1/2 FITTED; footings never pooled; rule 6 stays ADOPTED; form B stays
> the form the record closes on; this lane adopts nothing.

Owner decisions 2026-12-02l, m, n and o. Inputs:
- ARA3's gates G0-G15 (`closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md`) and what its families taught
  (FAMILIES.md).
- The lead's post hoc data lanes: ARA5, DR4NZ1, DR4HC1, AST1, ARA6.

Committed ALONE before any draw is evaluated. Later changes go in `DEPARTURES.md`, dated.

## 1. Grammar: each draw is a concrete equation set reducible to the observables below, never a label

| axis | values |
|---|---|
| T1 kernel | nu_RAR (Arm A); simple mu = x/(1+x) (form B's law); mu_n, n = 2, 3, 4, 5, 10; beta-QUMOND, beta = 2.5 |
| T2 screen | none; fixed length Lstar (v3s stiffness); a length tied to the source: L = eps r_M(M), eps in {0.25, 0.5, 1, 2} (kappa-tied eps = 1/2 included); L = L0 (M/Msun)^p, p in {0, 1/4, 1/3, 0.45, 1/2, 1}; motion through the clock field (on or off) |
| T3 coupling | one field (AQUAL); QUMOND-type (two field); isotropic split field with smoothing length ell (the lead's ARA3 tool) |
| T4 content | none; cold dark energy K(Q) at the CMB share (form B's content) |

- A draw is a choice on every axis, plus each free length on a grid that the evaluator states.
- A draw whose carrier is a dynamical clock must meet the clock-inertia condition (yq)' >= 0 for its kernel. That is the
  pre-gate H0 below.

## 2. Gates, in this fixed order (ARA3's numbering; a draw stops at its first FAILS)

1. **H0, clock inertia.** For clock-carried draws, (yq)' >= 0 on 1e-8 <= x <= 1e6. The source: the record's review of
   2026-09-22, lines 270-276.
2. **G1, Solar-System quadrupole.** Q2 <= 5.2e-27 s^-2, both footings, primary field, computed with ARA2's solver or
   family E's two-field extension (imported read-only).
3. **G3, planets.** The monopole tail and the quadrupole's radial tide, (2/3) Q2 r, below 1.4e-15 m/s^2 (Mars) and
   7.0e-15 m/s^2 (Saturn).
4. **G6, outer globular clusters.** The G6 lane's machinery (`gateG6_outer_globulars/`, imported read-only), the record's
   EFE treatment, 9 cells per footing. The lane's word applies: FAILS if excluded in the majority of cells.
5. **G2, wide binaries.** gamma_v inside Arm A's registered band on each footing, through family E's validated
   estimator (`famE_distance_screening/e4_wb_gamma.py`, imported read-only).
6. **Structural rows.** G4 (tensor speed), G5 (lensing), G7 (no particle), G9, G13 and G14 are inherited from the
   draw's carrier and content as the record and ARA1 / ARA3 grade them, cited. G10-G12 are NOT EVALUATED unless a
   record grader takes the draw's law.
7. **G15.** The registered label, UNDECIDED: NOT DECIDED for every draw.

## 3. The two data readings, POST HOC, printed beside the gates and never replacing them

- **(a) a real boost.**
  - The draw's predicted r_b in ARA5's seven bins, with ARA5's chi2 (machinery imported read-only).
  - Its predicted low-minus-high mass difference at fixed separation and at fixed s / r_M, against the measured
    +0.061 +- 0.019 and +0.053 +- 0.020 (DR4NZ1).
- **(b) Newtonian with contamination.** The draw's gamma_v - 1 and its bins against Newton times a constant (ARA5:
  1.044, chi2 5.1).
- **Words.** Neither reading is a gate. A draw is REPORTED under (a) if its post hoc chi2 is <= 14.07 (7 bins, 95 %)
  and its mass difference is within 2 sigma of the measured one. It is REPORTED under (b) if gamma_v - 1 <= 0.01. Every
  such line says POST HOC.

## 4. Calibration (before any draw's word is used; same code, both footings)

| case | must read |
|---|---|
| nu_RAR, one field, no screen | G1 FAILS (6.13x / 6.89x Park within 2 %) |
| mu_10, one field, no screen | G1 PASSES and G2 FAILS (gamma_v about 1.00) |
| v3s Lstar 21.7 / 22.9 pc | G1 PASSES; G2 reads Newtonian |
| simple mu, fixed Lstar 0.09 pc | G3 FAILS (the Mars ratio within a factor 2 of ARA6's 1.27e4) |
| nu_RAR unscreened | G6 FAILS (9 of 9 cells) |
| nu_RAR | (a) chi2 within 10 % of ARA5's 37.5 / 74.5 |
| isotropic split field with nu_RAR | gamma_v between 1.23 and 1.33 |
| nu_RAR, clock-carried | H0 FAILS |

## 5. Deduplication, survivors, name

- **Deduplication.** Draws equal in static limit and content to a class dead in ARA3's FAMILIES.md, or in CT2's step-1
  list, are not re-evaluated: their verdicts are quoted. A syntactic difference is not a new class. Shapes are compared
  per bin.
- **Survivors.** A draw passing H0, G1, G3, G6 and G2 is SURVIVOR PENDING AUDIT. It is audited by recomputing each gate
  by a second route, with a twin.
- **The name.** The rules of decision 2026-12-02m are unchanged: every gate G0-G15 passed, with Lean.
- **The likely end.** The grammar cannot pass G15 while the label reads UNDECIDED. The search's product is therefore the
  map: which draw dies where, and which draws are reported under (a) or (b).

## 6. Working rules

- Opus agents write only inside this lane's folders and commit nothing. Every number is re-run here before it is used.
- CPU: at most 4 cores at nice 10.
- Never read the quarantined folders of a similar name. No home paths, personal names or e-mail addresses.
