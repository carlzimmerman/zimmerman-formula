# SLP1 — VERDICT: the radial metric equation and TPS1's slip constant c

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Criteria: `FROZEN_CRITERIA.md` (commit 569c877501, committed alone before any proof).

## Word

**RADIAL EQUATION FIXES c = 0 AT FIRST ORDER (PROVED, scope).**

All 12 frozen statements are proved with their statements unchanged (script comparison 12/12 against
`SLP1_STATEMENTS_FROZEN.txt`). The scope is narrow; the named open steps below are NOT proved and are part of the word.

## What is proved (Lean, `SLP1_Main.lean`)

With N, A, R independent and the radial covector eliminated at SRA1's Legendre value (`SRA1.legH`):

- L1 `dbulk_iso`: at A = B, R = r B the bulk density D is exactly 2K `SRA1.lstar` + 2 (N r B)'. SRA1's definitions
  are reused, none redefined.
- L2 `dbulk_dA`, `erad_eq_deriv`: for a0, N, A > 0, dD/dA = N E with E = 1 - (R'/A)^2 - 2 (N'/N) R R'/A^2 - Lam R^2
  + R^2 [mu^2 (1/N - 1)^2 + 2 a0^2 (u/(1+u) - log(1+u))], u = |N'|/(a0 N A).
- L3 `log_gap`: 0 <= log(1+u) - u/(1+u) <= u^2/2 for u >= 0 (no |Phi'| << a0 assumed).
- L4 `weak_zero`, `weak_first_order`: on N = 1 + e Phi, A = 1 - e Psi, R = r (1 - e Psi), Lam -> e Lam, E vanishes
  at e = 0 and its derivative at e = 0 is E1 = 2 r (Psi' - Phi') - Lam r^2, for every mu and every a0 > 0 (the
  clock and law terms are bounded by a constant times e^2). `E1_slip`: on Psi' - Phi' = Lam r/2 + c/r^2, E1 = 2c/r.
  `radial_fixes_c`: on TPS1's solution family (both TPS1 equations on a preconnected admissible U, via
  `TPS1.two_iff_one` and `TPS1.slip_value`) there is c with first-order radial residual 2c/r on U; it vanishes at a
  point iff c = 0; if it vanishes on U the slip is Lam r/2 (not zero when Lam != 0).
- L5 witnesses: `witness_c0` (Lam = 1, Phi' = -Lam r/3, Psi' = Lam r/6: first integral with c = 0, E1 = 0, slip not
  zero); `witness_planted` (c = 1 at r = 1 gives +2); `witness_cfree` (TPS1's c_free family: E1 = 2c/r, +2 at
  c = r = 1, zero at r = 1 iff c = 0); `radial_fixes_c_witness` (the hypotheses of `radial_fixes_c` are met; no new
  hypothesis structure was introduced; no ContDiff used beyond TPS1's own C^2 class).

## Named open steps (NOT proved here)

1. **Lifting the static A variation.** The radial equation used is the A slot of the reduced density, not derived
   from a compactly supported variation of the action: a static radial variation is not compact in time; a time
   cutoff, angular localisation and boundary terms (or the local metric equation first) are needed.
2. **The unfixed-chart density.** That D is HIL1's chart density on ds^2 = -N^2 dt^2 + A^2 dr^2 + R^2 dOmega^2 up to
   the divergence of (R^2 N' + 2 N R R')/A (the Ricci contraction with independent A and R), and the P domain, are
   checked only by the source's computer algebra (`slp1_source_sympy_check.out`), not in Lean. L1 ties D to SRA1's
   proved density only on the slice A = B, R = r B.
3. **Sources set to zero.** Baryon radial pressure, any layer stress and the gamma term are set to 0. A source S in
   the radial equation changes the test to 2c/r + S = 0 and both TPS1 equations must be rederived with it.
4. **Ordering.** First order only; a common weak ordering of all equations (nonlinear law, small accelerations,
   clock and shift equations, interfaces) is not established. This is a necessary constraint in one sector.

What this changes: TPS1's free constant c is fixed to 0 at first order by the radial slot, modulo steps 1-4; the
slip is then Lam r/2. The lensing check (half-sum derivative Phi' + Lam r/4, background subtraction) is not done.

## Run of record

`build_slp1.py` (TPS1's script, prefix changed) from source into an empty folder, record build folder off the
path: 67 record modules and 2 lane modules exit 0, no error, no sorry warning; 15 theorems under `SLP1` on
[propext, Classical.choice, Quot.sound] (`slp1_axioms.out`); source scan 0; twins 2/2 fail on content
(T1 Lam sign flipped: unsolved goal; T2 radial equation removed: no hypothesis gives c = 0), controls 2/2 compile;
67 anchors unchanged. Wall 390 s; peak resident memory 6.51 GB (above the 4-6 GB target by 0.5 GB, set by the
record's import closure, as in TPS1). Lane Lean 315 lines. The source's sympy self-check passes unmodified.
No file of SRA1, TPS1, HIL1, BHS1 or of `astra_63_push/` edited; lakefile not edited.

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L*
FITTED; footings never pooled.
