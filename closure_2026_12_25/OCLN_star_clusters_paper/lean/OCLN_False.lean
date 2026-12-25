/-
OCLN_False: statements like those of OCLN_Cluster and OCLN_Paper with one factor, power or condition changed are FALSE. So the true ones are not empty words.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* are FITTED.
-/
import OCLN_Cluster
import OCLN_Paper
open Real MeasureTheory Set Filter Topology
namespace OCLN
noncomputable section

/-- the slip on the second writers' pages: 96 in place of 32 -/
theorem false_newton_96 : ¬ ∀ a GM : ℝ, 0 < a → widthSq (shell a) (gN GM (inside a)) = π * GM / (96 * a) := by
  intro h
  have h1 := h 1 1 one_pos
  rw [newton_width one_pos] at h1
  have := Real.pi_pos
  norm_num at h1
  linarith

/-- 1/3 in place of 2/9 -/
theorem false_deep_third : ¬ ∀ (m n : ℝ → ℝ) (GM a0 : ℝ), Layout m n → 0 < GM → 0 < a0 → widthSq n (fun r => √(a0 * gN GM m r)) = 1 / 3 * √(GM * a0) := by
  intro h
  have h1 := h _ _ 1 1 (ball_layout one_pos) one_pos one_pos
  rw [deep_width (ball_layout one_pos) one_pos one_pos] at h1
  norm_num at h1

/-- half of the stars on the sky inside 2a -/
theorem false_half_at_2a : ¬ ∀ a R : ℝ, 0 < a → 0 < R → (R ^ 2 / (a ^ 2 + R ^ 2) = 1 / 2 ↔ R = 2 * a) := by
  intro h
  have := (h 1 2 one_pos two_pos).2 (by norm_num)
  norm_num at this

theorem law_at : law 1 (1 / 2) = 1 := by
  unfold law
  rw [show (1 / 2 : ℝ) ^ 2 + 4 * 1 * (1 / 2) = (3 / 2) ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]; norm_num

/-- the floor doubled -/
theorem false_floor_doubled : ¬ ∀ a0 x : ℝ, 0 < a0 → 0 < x → 2 * √(a0 * x) ≤ law a0 x := by
  intro h
  have h1 := h 1 (1 / 2) one_pos (by norm_num)
  rw [law_at] at h1
  have : (0.7 : ℝ) < √(1 * (1 / 2)) := Real.lt_sqrt_of_sq_lt (by norm_num)
  linarith

/-- the roof without Newton's pull -/
theorem false_roof_without_newton : ¬ ∀ a0 x : ℝ, 0 < a0 → 0 < x → law a0 x ≤ √(a0 * x) := by
  intro h
  have h1 := h 1 (1 / 2) one_pos (by norm_num)
  rw [law_at] at h1
  have : √(1 * (1 / 2) : ℝ) < 0.8 := by rw [Real.sqrt_lt' (by norm_num)]; norm_num
  linarith

/-- the kept share as r/s, not squared -/
theorem false_kept_share_once : ¬ ∀ s c r : ℝ, 0 < s → 0 < c → 0 < r → 1 / r ^ 2 = 1 / s ^ 2 + 1 / c ^ 2 →
    (∫ p : ℝ × ℝ, bell s p.1 p.2 * bell c p.1 p.2) / (∫ p : ℝ × ℝ, bell s p.1 p.2) = r / s := by
  intro h
  have e : 1 / (3 / 5 : ℝ) ^ 2 = 1 / 1 ^ 2 + 1 / (3 / 4) ^ 2 := by norm_num
  have h1 := h 1 (3 / 4) (3 / 5) one_pos (by norm_num) (by norm_num) e
  rw [kept_share one_pos (by norm_num) e] at h1
  norm_num at h1

/-- the slope with size of the wrong end: A/2 in place of (1-A)/2 -/
theorem false_size_slope : ¬ ∀ A kN kR M R : ℝ, 0 < kN → 0 < kR → 0 < M → 0 < R →
    log (kN * M ^ (1 / 2 : ℝ) * R ^ (-(1 / 2) : ℝ)) + A * (log (kR * M ^ (1 / 4 : ℝ)) - log (kN * M ^ (1 / 2 : ℝ) * R ^ (-(1 / 2) : ℝ)))
      = (1 - A) * log kN + A * log kR + (1 / 2 - A / 4) * log M - A / 2 * log R := by
  intro h
  have h1 := h 0 1 1 1 (exp 1) one_pos one_pos one_pos (Real.exp_pos 1)
  rw [strength_slopes one_pos one_pos one_pos (Real.exp_pos 1), Real.log_exp] at h1
  norm_num at h1

/-- gbar in place of its root in the report's plot -/
theorem false_plot_slope_one : ¬ ∀ s GM R : ℝ, 0 < GM → 0 < R → gobs s R = 3 * s ^ 2 * √(2 / GM) * gbar GM R := by
  intro h
  have h1 := h 1 2 2 two_pos two_pos
  norm_num [gobs, gbar] at h1

/-- Newton in the report's formulas with G M/(3 R) in place of G M/(6 R) -/
theorem false_report_newton : ¬ ∀ s GM R : ℝ, 0 < R → (gobs s R = gbar GM R ↔ s ^ 2 = GM / (3 * R)) := by
  intro h
  have := (h 1 6 1 one_pos).1 (by norm_num [gobs, gbar])
  norm_num at this

/-- the part across the motion, without asking that n is across V -/
theorem false_any_direction : ¬ ∀ (u V v n : EuclideanSpace ℝ (Fin 2)) (D : ℝ), ‖u‖ = 1 → inner ℝ u n = 0 → inner ℝ V u = 0 → inner ℝ (onSky u (V + v) D) n = inner ℝ v n / D := by
  intro h
  have h1 := h (EuclideanSpace.single 0 1) (EuclideanSpace.single 1 1) 0 (EuclideanSpace.single 1 1) 1 (by simp) (by simp [PiLp.inner_apply]) (by simp [PiLp.inner_apply])
  norm_num [onSky, PiLp.inner_apply, Fin.sum_univ_two] at h1

end
end OCLN
