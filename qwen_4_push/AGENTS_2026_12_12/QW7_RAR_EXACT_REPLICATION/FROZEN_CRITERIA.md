# QW7_RAR_EXACT_REPLICATION — FROZEN CRITERIA

Lane: `qwen_4_push/AGENTS_2026_12_12/QW7_RAR_EXACT_REPLICATION/`.
Frozen before any script, number, `.out` or JSON exists in this folder. Written from
`AGENTS_2026_12_11/BRIEF.md`, `AGENTS_2026_12_12/WAVE5.md`, the record's QX8 freeze
(`closure_2026_11_06/QX8_sparc_exact_field/FROZEN_CRITERIA.md`), its README, its script
`qx8.py` (read for the convention only — this lane writes its own driver), the QX4 solver
library `closure_2026_11_06/QX4_udg/aqual.py` (imported read-only), and the sibling lane
`QW7_RAR_EVIDENCE` (its REPORT, ADDENDUM_ARM_B and `scripts/rar_qx8_convention.py`, which
reproduced the record's ALGEBRAIC-LAW arm).

## The frozen question

Does an INDEPENDENT implementation reproduce the record's EXACT-FIELD SPARC arm — QX8's
pooled error-weighted rms **0.05604651300949609** (canonical) / **0.05582588353469019**
(alt) — from the committed per-galaxy part solutions, and do those field solutions
themselves verify against a from-scratch re-solve of the same axisymmetric AQUAL PDE?

This is a **replication of the record's own convention, not a new statistic.** No threshold,
weight, mask, U grid, mass model or a0 is refitted here. Adopt nothing; change no gate word.

## The convention, frozen verbatim (QX8 / P4 / EM1)

- Data: `real_research/data/sparc_data/*_rotmod.dat` (175 galaxies) + `SPARC_Lelli2016c.mrt`.
- One U_d per galaxy on the grid {0.30, 0.31, ..., 1.20} (101 values); **U_b = 1.4 U_d**.
- `V_bar^2 = sign(Vgas) Vgas^2 + U Vdisk^2 + 1.4 U Vbul^2`; `GB = 1e6 V_bar^2 / R` (m/s^2),
  `GO = (1e3 Vobs)^2 / R` (m/s^2).
- Mask: `GB > 0` and `GO > 0` and `Vobs > 0` (and finite GB). Rows failing the mask are
  excluded from both numerator and denominator, point by point and U by U.
- Weights `W = 1/(max(eV,1)/max(Vobs,1))^2`.
- Per galaxy and per U: weighted mean square `sum(W r^2)/sum(W)` with `r = log10(GO) - log10(g_pred)`.
  The galaxy's U is the one minimising that mean square. Pooled weighted rms
  `S = sqrt( sum_g sum_i W r^2 / sum_g sum_i W )` at each galaxy's chosen U; median U is the
  median of the chosen U over galaxies.
- Exact field: the committed part solution stores `T = log10(g_exact / (nu(g_N,solver/a0) g_N,solver))`
  at the five U nodes {0.30, 0.42, 0.60, 0.85, 1.20}; `T` is interpolated LINEARLY IN log U to
  the 101-point grid. The grader forms `log10 g_pred = log10(nu(GB/a0) GB) + T` on the data's
  own GB, with `nu(y) = 0.5 + sqrt(0.25 + 1/y)` (the inverse of `mu(x) = x/(1+x)`).
- a0 (SI, m/s^2): canonical **9.360324825027975e-11**, alt **1.1312035414413022e-10**;
  never pooled. A second, reported-only arm uses the a0 literals QX8 itself printed
  (9.3603e-11 / 1.1312e-10) so that digit-exact reproduction of the committed numbers can
  be separated from the a0-literal difference.
- Solver for the field arm: QX4 `aqual.py`, imported read-only; grid (ln r, theta) = (160, 48),
  p = 2, r_min = 0.02 R_1, r_max = 300 R_last; Picard, tol 1e-7, at most 400 iterations,
  `mu(x) = x/(1+x)`. Ladder (240, 72) is used only for the reported resolution check.

## Frozen lines

| id | line (per footing, both must hold) | threshold |
|---|---|---|
| **E-1** | full-sample exact-field pooled weighted rms reproduces 0.05604651300949609 (canonical) / 0.05582588353469019 (alt) | `abs(S_mine - S_committed) <= 1e-6` |
| **E-2** | independent solver on the 24-galaxy subset matches the committed fields | `max relative difference in V^2 <= 1e-3` (equivalent to `|dT| <= 4.3429e-4` dex, since the correction enters multiplicatively as `g_exact = g_alg * 10^T`) |
| **E-3** | subset pooled weighted rms within 0.005 dex of the full-sample value | `abs(S_subset - S_full) <= 0.005` |
| **E-4** | the algebraic-law arm of the same data gives 0.0540879 / 0.0537180 (the QW7_RAR_EVIDENCE numbers) | `abs(S_law - QW7) <= 1e-4` |

E-3 is graded LITERALLY: subset = the 24 galaxies defined below, `S_subset` from the same
grader, `S_full` = the E-1 full-sample value of the same footing. Because E-3 is a
representativeness line, a beside-line is ALSO reported and never substituted:
**E-3b (re-solve fidelity)** = `abs(S_subset_from_my_re_solve - S_subset_from_committed_parts)`,
which must be <= 0.005 dex and tests the same statistic against the committed subset, plus
**E-3c (hybrid)** = the full-sample rms with the 24 subset part-solutions replaced by my
re-solved T, which tests whether the independent solve moves the headline number.

## The 24-galaxy subset (pre-registered)

Population: the same 175 galaxies. Stratifier: **M_b**, the frozen SPARC mass model at
U = 0.5 evaluated at the outermost data radius,
`M_b = [sign(Vgas)Vgas^2 + 0.5 Vdisk^2 + 0.7 Vbul^2] * R_last / G` (solar masses, floor 1e-6),
taken from each `*_rotmod.dat`; the `.mrt` is not needed for this key. Reason for M_b over
Vflat: 40 of the 175 catalogue Vflat entries are 0, so a Vflat quartile would put 40
galaxies in one stratum and the "mass range" would be unspanned. Galaxies are ranked by
log10 M_b ascending (ties broken by name order); strata are the consecutive rank blocks
1-44, 45-88, 89-132, 133-175 (four quartiles, counts 44/44/44/43); within each stratum the
six members are rank positions `round(linspace(0, n_stratum - 1, 6))`, i.e. six evenly spaced
members INCLUDING both endpoints of the stratum. This design spans each quartile's full
range on both ends. The 24 names are printed by the script; the rule, not the list, is
frozen here.

## Twins (each must FAIL E-1 on content, per footing)

- **T1 pure Newton / a0 term dropped**: `log10 g_pred = log10 GB` (no nu, no T). Expected
  value is QX8's committed newton number 0.25282211036962626 (control C1). Must fail E-1.
- **T2 unweighted**: choose U and pool with unit weights (per-galaxy `sum r^2 / N`,
  `S = sqrt(sum r^2 / sum N)`), everything else frozen. Expected magnitude ~0.15 (the
  sibling law lane's unweighted family). Must fail E-1.
- **T3 bulge term zeroed**: set `Vbul -> 0` in `GB` (data-side mass model), T unchanged.
  Must move the pooled rms by more than 0.003 dex and fail E-1.

A twin that PASSES E-1 means these criteria were wrong; that is reported in DEPARTURES.md,
not repaired.

## Controls (must reproduce, not graded as results)

- **C1** newton arm = 0.25282211036962626 (QX8 committed M1 value) within 1e-6.
- **C2** algebraic-law arm = 0.05408747413646312 (canonical) / 0.05371797229149055 (alt),
  QX8's committed KA1 values, within 1e-6 (the a0-literal arm; the house-a0 arm is reported
  beside it and must also be within 1e-6).
- **C3** masked row count at the chosen U, reported per footing (no external target;
  the sibling law lane reports 3391 unfiltered rows, this lane's mask is stricter).
- **C4** the algebraic law at a0 -> 0 must equal the newton arm exactly (internal
  consistency of the two arms).

## Word

**EVIDENCE** if E-1, E-2, E-3 and E-4 all PASS (both footings). **PARTIAL** if E-1 passes
and any of E-2/E-3/E-4 fails (the frozen scale names the grader-only case; a partial set is
reported as PARTIAL with each line's own word printed beside it, so the exact miss is never
hidden). **FAIL** if E-1 fails.

## Label rules

- Both footings are reported side by side; never pooled, never averaged.
- Every number is printed with its estimator name and its source (script + part files).
- No fabricated number; a miss is a deliverable. The record's own ordering is reported as
  found: on these rows the exact field (0.0560/0.0558) is slightly WORSE than the algebraic
  law (0.0541/0.0537). This lane does not claim the exact field beats the law.
- This is a replication of the record's convention, not a new statistic and not a new grade
  of G10a's line (rms <= 0.110): no gate word is moved.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
