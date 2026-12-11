# BHS1 addendum A9 — S18's chart through the horizon (frozen criteria)

This file is committed ALONE, before any A9 Lean file, script, build or number.

- **Decision.** Carl's decision (2026-12-11): keep pushing; Lean certifies. Extend S18-chart (A5-A8) to cover the
  black-hole horizon and the interior.
- **Scope.** Information only: adopts nothing, changes no gate word, edits no DRV1 file (a patch is written instead),
  does not touch the published BHN1 kit (`closure_2026_12_10/BHN1_black_hole_note_DRAFT/`). kappa = 1/2, 5.41 and
  L* stay FITTED; footings never pooled.
- **Starting point.** A5-A8 hold on D(US) with US = {r | 0 < r, 0 < f, f < 1}, f = 1 - 2M/r - Lam r^2/3, off the
  axis. The Painleve-Gullstrand shift is v = s sqrt(2M/r + Lam r^2/3) = s sqrt(1 - f), smooth wherever f < 1.

## 1. Tasks

1. **Locate 0 < f.** Name every place in A5-A8 (`BHS1/Covariant.lean`, `Variations.lean`, `Stationary.lean`) where
   0 < f is imposed or used: a sqrt(f), a 1/f, the clock's orientation or normalisation, an openness proof, or the
   domain definition only.
2. **Re-prove on the wide domain** UH = {r | 0 < r, f < 1}, off the axis. Do not edit the A5-A8 files (they are
   the record behind BHN1). The re-proof is a separate Lean library whose modules are copies of A5-A8 with the
   domain changed; the chain is `sds_einstein`, `stealth_covariant`, the A6 variations (`Sg_line`, `W_abs`, the EL
   operators, `ELg_value`, `ELP_zero`, `stealth_solves_A_hilbert`), and `stealth_action_stationary`.
3. **Audit the copy.** A script differences each copy against its A5-A8 original and lists every changed line. Any
   change other than module/namespace names, the domain definition and the proofs that read it is reported.
4. **If some step needs f > 0**, isolate it and say why.
5. **The clock inside.** Prove in Lean, on UH: Q = 1; the clock's unit normal n^a has g_ab n^a n^b = -1 (timelike);
   the components of n^a (sign of n^T and of n^r, in terms of s); g_TT = -f, so d/dT is spacelike where f < 0 while
   the clock's normal stays timelike; free fall A = 0.
6. **Domain map.** Prove that UH contains f = 0 points and f < 0 points (explicit witnesses), that US is a subset of
   UH, and state for M > 0 which f = 0 radii (black-hole horizon, cosmological horizon when Lam > 0) lie in UH, and
   where f = 1 can occur (only where 2M/r + Lam r^2/3 = 0). This checks, and does not assume, the brief's statement
   that the cosmological horizon is excluded.
7. **What a chart covers.** One PG chart with fixed s covers one horizon branch per horizon (s fixes which: future
   or past). Lean proves field equations on a coordinate domain; the global causal labels are stated in words,
   not proved.
8. Write a DRV1 patch, not applied.

## 2. Controls

- **K0 (sympy).** Independent sympy: G + Lam g = 0 for the PG-SdS metric at f < 0 points and at f = 0 points
  (exact rational points with M, Lam given; both signs of s); Q = 1, n.n = -1, A = 0 at those points; and the
  wrong-f mutation (3 Lam/2 in v) is nonzero there.
- **MUTATE twin.** A Lean twin asserting a false statement on the wide domain (for example: g_TT < 0 at an f < 0
  point, or the unit normal null) must fail (exit 1, one error per planted block).
- **Axioms.** Every new main theorem prints only [propext, Classical.choice, Quot.sound]; zero sorryAx; no sorry,
  axiom or native_decide in the new files.
- **Build.** `lake build` of the new library exits 0; lakefile.toml is re-read before any edit, and only one new
  `[[lean_lib]]` block is added.

## 3. Words

- **S18 EXTENDED THROUGH THE HORIZON (modulo Carroll 4.66)**: A5-A8's chain holds on D(UH), with the same single
  cited premise (`HilbertIntegrated`, Carroll gr-qc/9712019v1 (4.66)) stated on the wider domain; UH contains the
  black-hole horizon f = 0 and the interior f < 0 down to r -> 0; Q = 1 and the normal is timelike there.
- **EXTENDED WITH NAMED EXCEPTION**: as above except one named step needs f > 0 (or another restriction); the
  exception and its reason are stated.
- **NOT DONE (which step)**: a step of the chain fails to re-prove on UH; the step is named.
- **Guess (before any build):** S18 EXTENDED THROUGH THE HORIZON; 0 < f appears only in the definition of US and
  is never read by a proof. Second guess: for M > 0 and Lam > 0, 2M/r + Lam r^2/3 > 0 for all r > 0, so f < 1
  everywhere and UH also contains the cosmological horizon, against the brief.
