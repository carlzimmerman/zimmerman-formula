/- The proofs of the true statements offered to altered ones: every one of these must be REFUSED (exit 1, one error each). -/
import GFL2N_Paper
open Real Set MeasureTheory
namespace GFL2N
theorem mut_1 {a0 x g : ℝ} (ha : 0 < a0) (hx : 0 < x) (hg : 0 < g) : g ^ 2 / a0 = x ↔ g = law a0 x := law_iff ha hx hg
theorem mut_2 {D0 eps D : ℝ} (he : 0 ≤ eps) (h0 : 0 ≤ D0) (hD : D0 ≤ D) : ∃! E : ℝ, 0 ≤ E ∧ flux D0 eps E = D := one_push he h0 hD
theorem mut_3 {a0 g gN gc D0 eps : ℝ} (ha : 0 < a0) (hg : 0 < g) (hsum : g = gN + gc) (hq : flux D0 eps (g / a0) = gc / a0) (hD : D0 ≤ g / a0 / (1 + g / a0)) : g ^ 2 / (a0 + g) = gN := settled_law ha hg hsum hq hD
theorem mut_4 {a0 g : ℝ} (ha : 0 < a0) (hg : 0.08 * a0 ≤ g) : 0.003 * g ≤ 0.03 * (g ^ 2 / (a0 + g)) := settled_within ha hg
theorem mut_5 (M : ℝ) : ball M 8 8 = M / 2 := half_inside_8 M
theorem mut_6 {GM a a0 R : ℝ} (hG : 0 < GM) (h0 : 0 < a0) (ha : 0 < a) (hR : 0 < R) : law a0 (GM / (R + a) ^ 2) = 0.08 * a0 ↔ (R + a) ^ 2 = GM / (0.0064 * a0) := edge hG h0 ha hR
theorem mut_7 {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] (q : ℝ) (v w : V) : ‖v‖ ^ 2 + ‖w‖ ^ 2 - (‖after q v w‖ ^ 2 + ‖after q w v‖ ^ 2) = q * ‖v - w‖ ^ 2 := energy_lost q v w
theorem mut_8 {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] {q : ℝ} (h1 : q ≤ 1) (v w : V) : ‖after q v w - after q w v‖ = (1 - q / 2) * ‖v - w‖ := speed_cut h1 v w
end GFL2N
