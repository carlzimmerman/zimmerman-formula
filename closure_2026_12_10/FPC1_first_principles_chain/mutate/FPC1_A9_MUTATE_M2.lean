import FPC1_A9
/-! FPC1 addendum A9 MUTATE twin (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED. -/

/-! A9 E-M2: the OTHER root (gN - sqrt(gN^2 + 4 a0 gN))/2 claimed non-negative and a solution of g^2/(a0 + g) = gN
for gN > 0. It does solve the quadratic (a0 + g > 0 there), but it is negative (`rootMinus_neg`): the non-negativity
part must not close. -/

open FPC1A9

theorem A9_M2_other_root {a0 x : ℝ} (ha : 0 < a0) (hx : 0 < x) :
    0 ≤ rootMinus a0 x ∧ rootMinus a0 x ^ 2 / (a0 + rootMinus a0 x) = x := by
  have hs := Real.sq_sqrt (disc_nonneg ha hx.le)
  have hs0 := Real.sqrt_nonneg (x ^ 2 + 4 * a0 * x)
  have hlt : Real.sqrt (x ^ 2 + 4 * a0 * x) < x + 2 * a0 := by nlinarith
  constructor
  · unfold rootMinus
    nlinarith
  · have hpos : 0 < a0 + rootMinus a0 x := by unfold rootMinus; linarith
    rw [div_eq_iff hpos.ne']
    unfold rootMinus
    linear_combination hs / 4
