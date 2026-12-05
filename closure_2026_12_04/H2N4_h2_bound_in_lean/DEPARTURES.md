# H2N4 departures (append-only)

Criteria: `FROZEN_CRITERIA.md` (3ad30f265d). kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay
ADOPTED. Adopts nothing.

- **D1 (Lean iterations).** `H2N4.lean` took two draft compiles before the recorded one (outputs kept in the session
  scratch area, not in the record). Draft 1 had three errors: a `rw` that rewrote both `B^-1 * 1` at once (replaced by
  `simp only`), a missing `open scoped ComplexOrder` for the complex Loewner order, and a `▸` that rewrote the wrong
  side (replaced by `rw`). Draft 2 compiled with one unused-variable warning (`hG` in `Td_assembly`); see D2. No
  theorem statement was weakened to make a proof go through.
- **D2 (T-d gains a conjunct).** The draft-2 warning showed that V - G >= 0 does not use G >= 0 (V - G = A^-1 - K L^-1
  whatever G is). The hypothesis G PSD was kept and a conjunct "V is PSD" was added, which is where it is used.
  This adds to T-d; it removes nothing from the frozen statement.
- **D3 (mutant drafting).** `M_Td_rev` was first drafted with `sorry` after its changed line. It was replaced, before
  the mutant file was ever compiled, by the full unchanged proof script of `Td_assembly`'s first conjunct, so that the
  mutant fails on its logic and no `sorry` appears in any file.
- **D4 (T-c, where Mathlib has it).** Mathlib v4.34.0-rc2 holds the order-reversal of the inverse for unital
  C*-algebras (`CStarAlgebra.inv_le_inv`, `CStarAlgebra.ringInverse_le_ringInverse` in
  `Mathlib/Analysis/CStarAlgebra/ContinuousFunctionalCalculus/Order.lean`). The C*-algebra structure exists on
  `Matrix n n ℂ` only (scoped `Matrix.Norms.L2Operator`), not on real matrices. So T-c is stated twice: over ℂ from the
  Mathlib lemma (`Tc_mathlib_complex`), and over ℝ with this lane's own short proof (`Tc_inv_antitone`), which is the
  one T-b, T-d and T-e use. The criteria allowed this.
- **D5 (mutant M_Tc_rev fails by timeout).** `M_Tc_rev` (the reversed hypothesis) fails with a heartbeat timeout in
  `whnf` (Lean trying to unify `A - B` with `B - A`), not with a clean type mismatch. It is an error and the file exits
  1, but the decisive twin for the reversed hypothesis is the compiled counter-instance `Td_twin` (A = 2, B = 1 as 1x1
  matrices: A - B is PSD, A^-1 - B^-1 = -1/2 is not).
