import FPC1_A2

/-!
FPC1 addendum A2, MUTATE twin A2-M3 (must FAIL). Carl's decision (2026-12-10). Information only; adopts nothing;
changes no gate word. Scope: isotropic one-fixed-m model statement (see FPC1_A2.lean).
Planted error: the mass-term sign. A Yukawa-CUT force A/r^2 (1 + r/lam) e^{-r/lam} (what a Yukawa mass gives) is
claimed bounded by A/(2 lam^2) near r = 0, as the Yukawa-SUBTRACTED excess g_x is (`gx_le_inner`). The attempt reuses
the true bound 1 - (1 + t) e^{-t} <= t^2/2 with the sign of the Yukawa term flipped; that step is false.
-/

open Real Filter Topology FPC1A2

theorem M3_cut_force_bounded (A lam : ℝ) (hA : 0 < A) (hl : 0 < lam) :
    ∃ δ > 0, ∀ r, 0 < r → r < δ → A / r ^ 2 * ((1 + r / lam) * Real.exp (-(r / lam))) ≤ A / (2 * lam ^ 2) := by
  refine ⟨lam, hl, fun r hr _ => ?_⟩
  have hb : (1 + r / lam) * Real.exp (-(r / lam)) ≤ (r / lam) ^ 2 / 2 := by
    have := f_le_half_sq (r / lam) (div_pos hr hl).le
    linarith
  have hc : 0 ≤ A / r ^ 2 := by positivity
  calc A / r ^ 2 * ((1 + r / lam) * Real.exp (-(r / lam)))
      ≤ A / r ^ 2 * ((r / lam) ^ 2 / 2) := mul_le_mul_of_nonneg_left hb hc
    _ = A / (2 * lam ^ 2) := by
      have : r ≠ 0 := ne_of_gt hr
      have : lam ≠ 0 := ne_of_gt hl
      field_simp
