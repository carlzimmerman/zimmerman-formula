# QW24_CENTRAL_SPLIT — RESULT (2026-12-14)

**Word (G-A, as frozen): SATELLITES-DRIVE / SATELLITES-DRIVE (canonical / alt).** Criteria
`FROZEN_CRITERIA.md` committed alone at `fccf42565b` before any script or number. One route
through the gates was VOID first (below); the reported run has K0 PASS and K1 PASS. Information
only: a pointer in the QW19-23 second-argument lead; adopts nothing; changes no gate word.

## Departures

1. First run (seed 24, feature z-scored over the post-regime-cut subset) read F4 +0.0660,
   SE 0.0023, z +28.80 against QW21's +0.0655 / 0.0023 / +28.42 → **K0 FAIL, run VOID**. Cause:
   the Gaussian mock-bias draw used `default_rng(24)` instead of QW21's `default_rng(21)`, and the
   feature was standardised over the regime-cut subset instead of QW21's all-kept-rows
   convention. Repair: seed 21, QW21's standardisation, no other change. Re-run: K0 PASS.

## Numbers (identical on both footings)

| feature | n | coefficient (dex per SD) | jackknife SE | z |
|---|---|---|---|---|
| **F4** (control, full quiescent fraction) | 9,854 | **+0.0655** | 0.0023 | **+28.42** (= QW21) |
| **c_q** (QUIESCENT of the central tracer: largest-LOGMSTAR IS_SAT==False) | 9,854 | **−0.0134** | 0.0025 | **−5.28** |
| **s_q** (WEIGHT-weighted quiescent fraction of IS_SAT==True tracers) | 9,854 | **+0.0730** | 0.0022 | **+33.39** |

Controls: K0 PASS (F4 reproduces QW21 Part A exactly: +0.0655 / 0.0023 / +28.42 / 9,854).
K1 permutation of c_q: z >= 5 in 0/200, z >= 3 in 0/200 -> PASS. 9,855 kept; every kept group
has at least one satellite tracer (median satellite quiescent fraction 0.75; median central
flag 1.00).

## Reading

- The quiescent-fraction lead is carried by the **satellite population's quiescence**
  (+0.0730 dex per SD, z +33.4). The central galaxy's own quiescence does not carry it: its
  coefficient is small and negative (−0.0134, z −5.3).
- That is not the naive LCDM colour split (red centrals sit in heavier haloes): that reading
  would load on the central's colour. The carrier is the group's satellite population — a
  group-level property (satellite quenching / dynamical age), not the central's rank.
- Caveats: c_q and s_q correlate; a single-feature coefficient is not a partial correlation —
  the c_q negative sign is the marginal effect, not a joint-fit result. Still a pointer, not a
  gate word.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
