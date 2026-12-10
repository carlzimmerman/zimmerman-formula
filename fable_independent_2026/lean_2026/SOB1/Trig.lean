import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic

/-!
# SOB1.Trig — the 1-D sine and cosine integrals on (0, L)

For L > 0 and integers j, l >= 1:
  int_(0..L) sin(j pi x / L) sin(l pi x / L) dx = int_(0..L) cos(j pi x / L) cos(l pi x / L) dx = (L/2) [j = l].
-/

open Real intervalIntegral

namespace SOB1

/-- int_0^L cos(n pi x / L) dx = L [n = 0] for integer n -/
theorem integral_cos_int {L : ℝ} (hL : 0 < L) (n : ℤ) :
    ∫ x in (0:ℝ)..L, cos (n * π * x / L) = if n = 0 then L else 0 := by
  split_ifs with hn
  · subst hn; simp
  · have hc : (n : ℝ) * π / L ≠ 0 := by
      have : (n : ℝ) ≠ 0 := by exact_mod_cast hn
      exact div_ne_zero (mul_ne_zero this Real.pi_pos.ne') hL.ne'
    have e : (fun x => cos (n * π * x / L)) = fun x => cos ((n * π / L) * x) := by
      funext x; ring_nf
    rw [e, intervalIntegral.integral_comp_mul_left (fun x => cos x) hc, integral_cos]
    have : (n : ℝ) * π / L * L = n * π := by field_simp
    rw [mul_zero, this, Real.sin_int_mul_pi, sin_zero, sub_zero, smul_zero]

theorem sin_mul_sin' (a b : ℝ) : sin a * sin b = (cos (a - b) - cos (a + b)) / 2 := by
  rw [cos_sub, cos_add]; ring

theorem cos_mul_cos' (a b : ℝ) : cos a * cos b = (cos (a - b) + cos (a + b)) / 2 := by
  rw [cos_sub, cos_add]; ring

theorem integral_trig_pair {L : ℝ} (hL : 0 < L) (j l : ℕ) (hj : 1 ≤ j) (hl : 1 ≤ l) (sgn : ℝ) :
    ∫ x in (0:ℝ)..L, (cos (((j:ℤ) - l : ℤ) * π * x / L) + sgn * cos (((j:ℤ) + l : ℤ) * π * x / L)) / 2
      = if j = l then L / 2 else 0 := by
  have hc : ∀ n : ℤ, IntervalIntegrable (fun x => cos (n * π * x / L)) MeasureTheory.volume 0 L :=
    fun n => (by fun_prop : Continuous fun x : ℝ => cos (n * π * x / L)).intervalIntegrable _ _
  rw [intervalIntegral.integral_div, intervalIntegral.integral_add (hc _) ((hc _).const_mul sgn),
    intervalIntegral.integral_const_mul, integral_cos_int hL, integral_cos_int hL]
  have hne : ((j:ℤ) + l : ℤ) ≠ 0 := by omega
  rw [ite_eq_right_iff.mpr (fun h => absurd h hne)]
  by_cases h : j = l
  · subst h; simp
  · have : ((j:ℤ) - l : ℤ) ≠ 0 := by omega
    simp [this, h]

/-- the 1-D sine orthogonality -/
theorem integral_sin_sin {L : ℝ} (hL : 0 < L) (j l : ℕ) (hj : 1 ≤ j) (hl : 1 ≤ l) :
    ∫ x in (0:ℝ)..L, sin (j * π * x / L) * sin (l * π * x / L) = if j = l then L / 2 else 0 := by
  rw [← integral_trig_pair hL j l hj hl (-1)]
  congr 1; funext x
  rw [sin_mul_sin']; push_cast; ring_nf

/-- the 1-D cosine orthogonality (j, l >= 1) -/
theorem integral_cos_cos {L : ℝ} (hL : 0 < L) (j l : ℕ) (hj : 1 ≤ j) (hl : 1 ≤ l) :
    ∫ x in (0:ℝ)..L, cos (j * π * x / L) * cos (l * π * x / L) = if j = l then L / 2 else 0 := by
  rw [← integral_trig_pair hL j l hj hl 1]
  congr 1; funext x
  rw [cos_mul_cos']; push_cast; ring_nf

end SOB1
