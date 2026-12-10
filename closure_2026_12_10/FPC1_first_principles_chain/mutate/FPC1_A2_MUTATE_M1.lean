import FPC1_A2

/-!
FPC1 addendum A2, MUTATE twin A2-M1 (must FAIL). Carl's decision (2026-12-10). Information only; adopts nothing;
changes no gate word. Scope: isotropic one-fixed-m model statement (see FPC1_A2.lean).
Planted error: the inner limit of the screened excess g_x claimed to be A/lam^2 instead of A/(2 lam^2)
(drops the 1/2 of 1 - (1 + t) e^{-t} ~ t^2/2; would make the hedgehog 2 G M/L*^2).
-/

open Real Filter Topology FPC1A2

theorem M1_inner_limit_wrong (A lam : ℝ) (hA : 0 < A) (hl : 0 < lam) :
    Tendsto (gx A lam) (𝓝[>] 0) (𝓝 (A / lam ^ 2)) := by
  have h := gx_inner_limit A lam hA hl
  have e : A / lam ^ 2 = A / (2 * lam ^ 2) := by
    have : lam ≠ 0 := ne_of_gt hl
    field_simp
    ring
  rw [e]
  exact h
