import LES1_Body
import LES1_False
import LCC1_Body
/-! LES1, beside the frozen statements: they are not empty. LCC1's body with the pull g everywhere rests on the law; a move that is not zero, moves charge that is there, and meets every premise of L4 exists on it, and costs energy. -/
open MeasureTheory Set
open scoped ContDiff RealInnerProductSpace
namespace LES1
open LCC1 LCC1.Par

theorem some_move (c : Par) (g : ℝ) (h1 : c.D0 < 1) (he : c.eps < c.D0) (hg : c.edge ≤ g) : ∃ (rb rc phi y : Space → ℝ) (P Q V : Space → Space),
    Par.Class rb rc phi y P ∧ c.Field rb rc phi y P ∧ Move c P Q ∧ (∀ᵐ x, Q x ≠ 0 → rc x ≠ 0) ∧ Answer c Q V ∧ ¬ Q =ᵐ[volume] 0 ∧ 0 < gain c phi P Q V := by
  have g0 : 0 < g := (c.edge_pos h1).trans_le hg
  obtain ⟨f, hf, pos⟩ := bump
  have hQ := grad_mem hf
  obtain ⟨V, hV, -, -⟩ := l2 c (gradient f) hQ
  have hc := LCC1.Body.cls (c := c) g0
  have hF := LCC1.Body.field (c := c) g0
  have hm : Move c (LCC1.Body.P c g) (gradient f) := ⟨hQ, hf.grad_supp, by
    filter_upwards [LCC1.Round.off_zero] with x hx _
    rw [c.norm_w, LCC1.Body.norm_P (LCC1.Body.p0_pos (c := c) g0).le hx, LCC1.Body.slope_p0 g0]; exact hg⟩
  have on : ∀ᵐ x, gradient f x ≠ 0 → LCC1.Body.rc c g x ≠ 0 := by
    filter_upwards [LCC1.Round.off_zero] with x hx _
    have n : 0 < ‖x‖ := norm_pos_iff.2 hx
    have := LCC1.Body.p0_pos (c := c) g0
    unfold LCC1.Body.rc; positivity
  have main := (l4 c _ _ _ _ _ _ V h1 hc hF hm on hV).1
  refine ⟨_, _, _, _, _, gradient f, V, hc, hF, hm, on, hV, fun z => ?_, (mul_pos (margin h1 he) pos).trans_le main⟩
  have : ∫ x, ‖gradient f x‖ ^ 2 = 0 := by
    rw [← integral_zero Space ℝ]; exact integral_congr_ae (by filter_upwards [z] with x hx; rw [hx]; simp)
  linarith

end LES1
