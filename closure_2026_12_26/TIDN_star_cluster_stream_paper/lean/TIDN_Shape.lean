/-
TIDN_Shape: what the two measures of shape in the paper TIDN tell: Q of equation (5), in which each star counts with its distance r (section 3), and the plain mean of cos 2a inside a circle of fixed size (section 5).
Certifies the mathematics, not the physics, no measurement and no verdict. A ring of stars, evenly filled, is drawn out by the factor q along the disc; a is the angle of a star's place from the direction along the disc, r its distance from the middle.
Proved: Q is above zero if and only if the ring is drawn out along the disc. And the mean of cos 2a over the stars inside a fixed circle is above zero if a cluster that thins out outward is drawn out along the disc, and on each circle zero if it is round.
How large they are for a given stretch is proved only for the plain mean over the drawn-out ring itself, which is neither of the two (0.070 for 15 per cent; by sums, not in Lean, Q is larger, and the mean inside a fixed circle smaller).
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* are FITTED.
-/
import Mathlib
open Real Filter Topology Set MeasureTheory
namespace TIDN
noncomputable section

/-- cos 2a and r for the star that stood at the angle t of the round ring of radius 1 before it was drawn out -/
def cos2a (q t : ℝ) : ℝ := ((q * cos t) ^ 2 - sin t ^ 2) / ((q * cos t) ^ 2 + sin t ^ 2)
def rad (q t : ℝ) : ℝ := √((q * cos t) ^ 2 + sin t ^ 2)

theorem ring_pos {q : ℝ} (hq : 0 < q) (t : ℝ) : 0 < (q * cos t) ^ 2 + sin t ^ 2 := by
  have h := Real.sin_sq_add_cos_sq t
  rcases eq_or_ne (cos t) 0 with c | c
  · rw [c] at h ⊢; nlinarith
  · have := mul_ne_zero hq.ne' c; positivity

/-- cos 2a is what the name says: of the angle a with cos a = q cos t / r and sin a = sin t / r -/
theorem cos2a_is {q : ℝ} (hq : 0 < q) {t a : ℝ} (c : cos a = q * cos t / rad q t) (s : sin a = sin t / rad q t) : cos (2 * a) = cos2a q t := by
  have h := ring_pos hq t
  have k : rad q t ^ 2 = (q * cos t) ^ 2 + sin t ^ 2 := Real.sq_sqrt h.le
  rw [Real.cos_two_mul', c, s, div_pow, div_pow, k]
  unfold cos2a
  rw [sub_div]

theorem re_of_quotient (a b c d : ℝ) : (((a : ℂ) + b * Complex.I) / ((c : ℂ) + d * Complex.I)).re = (a * c + b * d) / (c ^ 2 + d ^ 2) := by
  rw [Complex.div_re]
  simp [Complex.normSq_apply]
  rw [← add_div]
  congr 1
  ring

/-- the function (z^2 + p)/(1 + p z^2), with p = (q-1)/(q+1), has cos 2a as its real part on the circle -/
theorem on_the_circle {q : ℝ} (hq : 0 < q) (t : ℝ) :
    (((circleMap 0 1 t) ^ 2 + (((q - 1) / (q + 1) : ℝ) : ℂ)) / (1 + (((q - 1) / (q + 1) : ℝ) : ℂ) * (circleMap 0 1 t) ^ 2)).re = cos2a q t := by
  have q1 : q + 1 ≠ 0 := by linarith
  have h := Real.sin_sq_add_cos_sq t
  have hr := (ring_pos hq t).ne'
  have hz : (circleMap 0 1 t) ^ 2 = ((cos t ^ 2 - sin t ^ 2 : ℝ) : ℂ) + ((2 * sin t * cos t : ℝ) : ℂ) * Complex.I := by
    have hc : circleMap 0 1 t = Complex.cos t + Complex.sin t * Complex.I := by simp [circleMap, Complex.exp_mul_I]
    rw [hc]; push_cast
    have := Complex.I_sq
    linear_combination (Complex.sin t ^ 2) * this
  set p : ℝ := (q - 1) / (q + 1) with hp
  set C : ℝ := cos t ^ 2 - sin t ^ 2 with hC
  set S : ℝ := 2 * sin t * cos t with hS
  have e : ((circleMap 0 1 t) ^ 2 + (p : ℂ)) / (1 + (p : ℂ) * (circleMap 0 1 t) ^ 2) = (((C + p : ℝ) : ℂ) + (S : ℂ) * Complex.I) / (((1 + p * C : ℝ) : ℂ) + ((p * S : ℝ) : ℂ) * Complex.I) := by
    rw [hz]; push_cast; ring_nf
  have CS : C ^ 2 + S ^ 2 = 1 := by rw [hC, hS]; linear_combination (sin t ^ 2 + cos t ^ 2 + 1) * h
  have num : (C + p) * (1 + p * C) + S * (p * S) = 4 * ((q * cos t) ^ 2 - sin t ^ 2) / (q + 1) ^ 2 := by
    have : (C + p) * (1 + p * C) + S * (p * S) = C * (1 + p ^ 2) + p * (C ^ 2 + S ^ 2) + p := by ring
    rw [this, CS, hC, hp]
    field_simp
    linear_combination (2 * (q - 1) * (q + 1)) * (-h)
  have den : (1 + p * C) ^ 2 + (p * S) ^ 2 = 4 * ((q * cos t) ^ 2 + sin t ^ 2) / (q + 1) ^ 2 := by
    have : (1 + p * C) ^ 2 + (p * S) ^ 2 = 1 + 2 * p * C + p ^ 2 * (C ^ 2 + S ^ 2) := by ring
    rw [this, CS, hC, hp]
    field_simp
    linear_combination (2 * q ^ 2 + 2) * (-h)
  rw [e, re_of_quotient, num, den]
  unfold cos2a
  field_simp

/-- THE PLAIN MEAN of cos 2a over an evenly filled ring that is drawn out by the factor q is (q-1)/(q+1): 0 for a round one, 0.070 for one that is 15 per cent longer -/
theorem mean_cos2a {q : ℝ} (hq : 0 < q) : (2 * π)⁻¹ * ∫ t in (0 : ℝ)..2 * π, cos2a q t = (q - 1) / (q + 1) := by
  set p : ℝ := (q - 1) / (q + 1) with hp
  have p1 : |p| < 1 := by
    rw [hp, abs_div, abs_of_pos (by linarith : 0 < q + 1), div_lt_one (by linarith), abs_lt]
    constructor <;> linarith
  set F : ℂ → ℂ := fun z => (z ^ 2 + p) / (1 + p * z ^ 2) with hF
  have ne : ∀ z ∈ Metric.closedBall (0 : ℂ) |1|, (1 + (p : ℂ) * z ^ 2) ≠ 0 := by
    intro z hz e
    have hz' : ‖z‖ ≤ 1 := by simpa using hz
    have : (p : ℂ) * z ^ 2 = -1 := by linear_combination e
    have h2 : ‖(p : ℂ) * z ^ 2‖ = 1 := by rw [this]; simp
    rw [norm_mul, norm_pow, Complex.norm_real, Real.norm_eq_abs] at h2
    have : |p| * ‖z‖ ^ 2 ≤ |p| * 1 := mul_le_mul_of_nonneg_left (pow_le_one₀ (norm_nonneg _) hz') (abs_nonneg _)
    linarith
  have dF : DifferentiableOn ℂ F (Metric.closedBall 0 |1|) := by
    intro z hz
    exact ((by fun_prop : DifferentiableAt ℂ (fun z : ℂ => z ^ 2 + p) z).fun_div (by fun_prop) (ne z hz)).differentiableWithinAt
  have avg : circleAverage F 0 1 = F 0 := DiffContOnCl.circleAverage (dF.diffContOnCl_ball le_rfl)
  have F0 : F 0 = (p : ℂ) := by simp [hF]
  have cont : Continuous fun t : ℝ => F (circleMap 0 1 t) := dF.continuousOn.comp_continuous (continuous_circleMap 0 1) fun t => by
    simp
  have re : ∀ t, (F (circleMap 0 1 t)).re = cos2a q t := fun t => on_the_circle hq t
  have key := congrArg Complex.re avg
  rw [F0, circleAverage_def, Complex.ofReal_re] at key
  rw [← key, Complex.real_smul, Complex.re_ofReal_mul]
  congr 1
  have := Complex.reCLM.intervalIntegral_comp_comm (cont.intervalIntegrable (μ := volume) 0 (2 * π))
  simp only [Complex.reCLM_apply, re] at this
  exact this

theorem round_reads_nothing : (2 * π)⁻¹ * ∫ t in (0 : ℝ)..2 * π, cos2a 1 t = 0 := by rw [mean_cos2a one_pos]; norm_num
theorem fifteen_per_cent : 0.069 < (2 * π)⁻¹ * ∫ t in (0 : ℝ)..2 * π, cos2a 1.15 t ∧ (2 * π)⁻¹ * ∫ t in (0 : ℝ)..2 * π, cos2a 1.15 t < 0.070 := by
  rw [mean_cos2a (by norm_num)]; norm_num

/-! ### The measure Q of equation (5): each star counts with its distance r -/
/-- Q of one ring that is drawn out by q. Every ring of a round cluster that is drawn out by q gives the same Q, so the whole cluster, counted out to no edge, has it too. (This last step is only said here, not proved.) -/
def ringQ (q : ℝ) : ℝ := (∫ t in (0 : ℝ)..2 * π, rad q t * cos2a q t) / ∫ t in (0 : ℝ)..2 * π, rad q t

theorem weighted (q : ℝ) (hq : 0 < q) (t : ℝ) : rad q t * cos2a q t = ((q * cos t) ^ 2 - sin t ^ 2) / rad q t := by
  have h := ring_pos hq t
  have hs := Real.sqrt_pos.2 h
  have k := Real.sq_sqrt h.le
  unfold rad cos2a
  rw [eq_div_iff hs.ne']
  calc _ = √((q * cos t) ^ 2 + sin t ^ 2) ^ 2 * (((q * cos t) ^ 2 - sin t ^ 2) / ((q * cos t) ^ 2 + sin t ^ 2)) := by ring
    _ = _ := by rw [k, ← mul_div_assoc, mul_div_cancel_left₀ _ h.ne']

theorem rad_continuous (q : ℝ) : Continuous (rad q) := by unfold rad; fun_prop

theorem weighted_continuous {q : ℝ} (hq : 0 < q) : Continuous fun t => rad q t * cos2a q t := by
  have e : (fun t => rad q t * cos2a q t) = fun t => ((q * cos t) ^ 2 - sin t ^ 2) / rad q t := by funext t; exact weighted q hq t
  rw [e]
  exact (by fun_prop : Continuous fun t : ℝ => (q * cos t) ^ 2 - sin t ^ 2).div (rad_continuous q) fun t => (Real.sqrt_pos.2 (ring_pos hq t)).ne'

/-- two stars of the ring a quarter of a turn apart: together they lean toward the long axis -/
theorem two_stars {q : ℝ} (hq : 0 < q) (h1 : q ≠ 1) (t : ℝ) : 0 < (q ^ 2 - 1) * (rad q t * cos2a q t + rad q (t + π / 2) * cos2a q (t + π / 2)) := by
  rw [weighted q hq, weighted q hq]
  have cs := Real.sin_sq_add_cos_sq t
  have p1 := ring_pos hq t
  have p2 := ring_pos hq (t + π / 2)
  have k1 : rad q t ^ 2 = (q * cos t) ^ 2 + sin t ^ 2 := Real.sq_sqrt p1.le
  have k2 : rad q (t + π / 2) ^ 2 = (q * cos (t + π / 2)) ^ 2 + sin (t + π / 2) ^ 2 := Real.sq_sqrt p2.le
  have w1 : 0 < rad q t := Real.sqrt_pos.2 p1
  have w2 : 0 < rad q (t + π / 2) := Real.sqrt_pos.2 p2
  rw [Real.cos_add_pi_div_two, Real.sin_add_pi_div_two] at k2 ⊢
  set a := rad q t
  set b := rad q (t + π / 2)
  have n1 : (q ^ 2 - 1) * ((q * cos t) ^ 2 - sin t ^ 2) = (q ^ 2 + 1) * a ^ 2 - 2 * q ^ 2 := by rw [k1]; linear_combination (2 * q ^ 2) * (-cs)
  have n2 : (q ^ 2 - 1) * ((q * -sin t) ^ 2 - cos t ^ 2) = (q ^ 2 + 1) * b ^ 2 - 2 * q ^ 2 := by rw [k2]; linear_combination (2 * q ^ 2) * (-cs)
  have ab : q ≤ a * b := by
    apply le_of_sq_le_sq _ (by positivity)
    have : (a * b) ^ 2 = q ^ 2 + (q ^ 2 - 1) ^ 2 * (cos t * sin t) ^ 2 := by
      rw [mul_pow, k1, k2]
      have : (sin t ^ 2 + cos t ^ 2) ^ 2 = 1 := by rw [cs]; norm_num
      linear_combination (q ^ 2) * this
    rw [this]
    nlinarith [mul_nonneg (sq_nonneg (q ^ 2 - 1)) (sq_nonneg (cos t * sin t))]
  have e : (q ^ 2 - 1) * (((q * cos t) ^ 2 - sin t ^ 2) / a + ((q * -sin t) ^ 2 - cos t ^ 2) / b) = (a + b) * ((q ^ 2 + 1) * (a * b) - 2 * q ^ 2) / (a * b) := by
    rw [mul_add, ← mul_div_assoc, ← mul_div_assoc, n1, n2]
    field_simp
    ring
  rw [e]
  have h2 : 0 < (q - 1) ^ 2 := by have := sub_ne_zero.2 h1; positivity
  have h3 : 0 < (q ^ 2 + 1) * (a * b) - 2 * q ^ 2 := by
    have : (q ^ 2 + 1) * q ≤ (q ^ 2 + 1) * (a * b) := mul_le_mul_of_nonneg_left ab (by positivity)
    have : 0 < q * (q - 1) ^ 2 := by positivity
    nlinarith
  positivity

theorem turn_a_quarter {f : ℝ → ℝ} (hf : Function.Periodic f (2 * π)) : ∫ t in (0 : ℝ)..2 * π, f (t + π / 2) = ∫ t in (0 : ℝ)..2 * π, f t := by
  rw [intervalIntegral.integral_comp_add_right (fun t => f t)]
  have := hf.intervalIntegral_add_eq (0 + π / 2) 0
  rw [zero_add] at this ⊢
  rw [add_comm (2 * π)]
  simpa using this

theorem ring_turns (q : ℝ) : Function.Periodic (fun t => rad q t * cos2a q t) (2 * π) := by
  intro t; unfold rad cos2a; simp only [Real.cos_add_two_pi, Real.sin_add_two_pi]

theorem lean_of_ring {q : ℝ} (hq : 0 < q) (h1 : q ≠ 1) : 0 < (q ^ 2 - 1) * ∫ t in (0 : ℝ)..2 * π, rad q t * cos2a q t := by
  have c := weighted_continuous hq
  have c' : Continuous fun t => rad q (t + π / 2) * cos2a q (t + π / 2) := c.comp (continuous_add_const (π / 2))
  have pos : 0 < ∫ t in (0 : ℝ)..2 * π, (q ^ 2 - 1) * (rad q t * cos2a q t + rad q (t + π / 2) * cos2a q (t + π / 2)) :=
    intervalIntegral.intervalIntegral_pos_of_pos ((continuous_const.mul (c.add c')).intervalIntegrable _ _) (two_stars hq h1) (by positivity)
  rw [intervalIntegral.integral_const_mul, intervalIntegral.integral_add (c.intervalIntegrable _ _) (c'.intervalIntegrable _ _), turn_a_quarter (ring_turns q)] at pos
  linarith

theorem rad_sum_pos {q : ℝ} (hq : 0 < q) : 0 < ∫ t in (0 : ℝ)..2 * π, rad q t :=
  intervalIntegral.intervalIntegral_pos_of_pos ((rad_continuous q).intervalIntegrable _ _) (fun t => Real.sqrt_pos.2 (ring_pos hq t)) (by positivity)

theorem Q_round : ringQ 1 = 0 := by
  have : ∀ t, rad 1 t * cos2a 1 t = cos2a 1 t := fun t => by
    unfold rad; rw [one_mul, add_comm, Real.sin_sq_add_cos_sq]; simp
  have h := round_reads_nothing
  have p : (2 * π)⁻¹ ≠ 0 := by positivity
  unfold ringQ
  simp only [this]
  rw [(mul_eq_zero.1 h).resolve_left p, zero_div]

/-- WHAT Q TELLS. Q is above zero if and only if the ring is drawn out along the disc, and zero if and only if it is round -/
theorem Q_tells {q : ℝ} (hq : 0 < q) : (0 < ringQ q ↔ 1 < q) ∧ (ringQ q = 0 ↔ q = 1) := by
  have d := rad_sum_pos hq
  have up : 1 < q → 0 < ringQ q := fun h => by
    have := lean_of_ring hq h.ne'
    exact div_pos ((pos_iff_pos_of_mul_pos this).1 (by nlinarith)) d
  have down : q < 1 → ringQ q < 0 := fun h => by
    have := lean_of_ring hq h.ne
    exact div_neg_of_neg_of_pos ((neg_iff_neg_of_mul_pos this).1 (by nlinarith)) d
  constructor
  · refine ⟨fun h => ?_, up⟩
    rcases lt_trichotomy q 1 with c | c | c
    · exact absurd (down c) (by linarith)
    · rw [c, Q_round] at h; exact absurd h (lt_irrefl 0)
    · exact c
  · refine ⟨fun h => ?_, fun h => by rw [h, Q_round]⟩
    rcases lt_trichotomy q 1 with c | c | c
    · exact absurd (down c) (by linarith)
    · exact c
    · exact absurd (up c) (by linarith)

/-! ### The measure of the hearts: the stars inside a circle of fixed size, each with the same weight -/
/-- ON ONE CIRCLE. A round cluster whose stars thin out outward, `dens R` of them per area at the distance R, is drawn out along the disc by q above 1. On every circle of a fixed radius r about its middle the sum of cos 2a over the stars on that circle is then
above zero. (For a round one it is zero: `round_on_a_circle`.) -/
theorem on_a_fixed_circle {q r : ℝ} (hq : 1 < q) (hr : 0 < r) {dens : ℝ → ℝ} (cont : Continuous dens) (thins : StrictAntiOn dens (Ici 0)) :
    0 < ∫ a in (0 : ℝ)..2 * π, dens (r * √((cos a / q) ^ 2 + sin a ^ 2)) * cos (2 * a) := by
  have q0 : 0 < q := by linarith
  have iq : q⁻¹ ^ 2 < 1 := by
    have : q⁻¹ < 1 := inv_lt_one_of_one_lt₀ hq
    have : 0 < q⁻¹ := inv_pos.2 q0
    nlinarith
  set F : ℝ → ℝ := fun a => dens (r * √((cos a / q) ^ 2 + sin a ^ 2)) * cos (2 * a) with hF
  have c : Continuous F := by
    have : Continuous fun a : ℝ => r * √((cos a / q) ^ 2 + sin a ^ 2) := by fun_prop
    exact (cont.comp this).mul (by fun_prop)
  have c' : Continuous fun a => F (a + π / 2) := c.comp (continuous_add_const (π / 2))
  have per : Function.Periodic F (2 * π) := by
    intro a
    simp only [hF, Real.cos_add_two_pi, Real.sin_add_two_pi]
    rw [show 2 * (a + 2 * π) = 2 * a + 2 * π + 2 * π by ring, Real.cos_add_two_pi, Real.cos_add_two_pi]
  have F' : ∀ a, F a + F (a + π / 2) = (dens (r * √((cos a / q) ^ 2 + sin a ^ 2)) - dens (r * √((sin a / q) ^ 2 + cos a ^ 2))) * cos (2 * a) := by
    intro a
    simp only [hF]
    rw [Real.cos_add_pi_div_two, Real.sin_add_pi_div_two, show 2 * (a + π / 2) = 2 * a + π by ring, Real.cos_add_pi, neg_div, neg_sq]
    ring
  have diff : ∀ a, ((sin a / q) ^ 2 + cos a ^ 2) - ((cos a / q) ^ 2 + sin a ^ 2) = (1 - q⁻¹ ^ 2) * cos (2 * a) := by
    intro a; rw [Real.cos_two_mul', div_eq_mul_inv, div_eq_mul_inv]; ring
  have sgn : ∀ a, (0 < cos (2 * a) → 0 < F a + F (a + π / 2)) ∧ (cos (2 * a) < 0 → 0 < F a + F (a + π / 2)) := by
    intro a
    rw [F']
    have d := diff a
    have n1 : 0 ≤ r * √((cos a / q) ^ 2 + sin a ^ 2) := by positivity
    have n2 : 0 ≤ r * √((sin a / q) ^ 2 + cos a ^ 2) := by positivity
    constructor
    · intro h
      have : (cos a / q) ^ 2 + sin a ^ 2 < (sin a / q) ^ 2 + cos a ^ 2 := by nlinarith [mul_pos (sub_pos.2 iq) h]
      have := thins n1 n2 (mul_lt_mul_of_pos_left (Real.sqrt_lt_sqrt (by positivity) this) hr)
      exact mul_pos (sub_pos.2 this) h
    · intro h
      have : (sin a / q) ^ 2 + cos a ^ 2 < (cos a / q) ^ 2 + sin a ^ 2 := by nlinarith [mul_neg_of_pos_of_neg (sub_pos.2 iq) h]
      have := thins n2 n1 (mul_lt_mul_of_pos_left (Real.sqrt_lt_sqrt (by positivity) this) hr)
      exact mul_pos_of_neg_of_neg (sub_neg.2 this) h
  have two : 0 < ∫ a in (0 : ℝ)..2 * π, (F a + F (a + π / 2)) := by
    refine intervalIntegral.integral_pos (by positivity) (c.add c').continuousOn (fun a _ => ?_) ⟨0, ⟨le_rfl, by positivity⟩, (sgn 0).1 (by simp)⟩
    rcases lt_trichotomy (cos (2 * a)) 0 with h | h | h
    · exact ((sgn a).2 h).le
    · rw [F', h, mul_zero]
    · exact ((sgn a).1 h).le
  rw [intervalIntegral.integral_add (c.intervalIntegrable _ _) (c'.intervalIntegrable _ _), turn_a_quarter per] at two
  linarith

theorem round_on_a_circle (r : ℝ) (dens : ℝ → ℝ) : ∫ a in (0 : ℝ)..2 * π, dens (r * √((cos a / 1) ^ 2 + sin a ^ 2)) * cos (2 * a) = 0 := by
  have : ∀ a : ℝ, (cos a / 1) ^ 2 + sin a ^ 2 = 1 := fun a => by rw [div_one, add_comm, Real.sin_sq_add_cos_sq]
  simp only [this, Real.sqrt_one, mul_one]
  rw [intervalIntegral.integral_const_mul, intervalIntegral.integral_comp_mul_left (fun x => cos x) (by norm_num : (2 : ℝ) ≠ 0), integral_cos]
  simp [show 2 * (2 * π) = 2 * π + 2 * π by ring]

/-- INSIDE A CIRCLE. So the sum of cos 2a over all stars inside a fixed circle of radius rc is above zero: the circles from the middle to rc added up, each with its own length -/
theorem on_a_fixed_disc {q rc : ℝ} (hq : 1 < q) (hr : 0 < rc) {dens : ℝ → ℝ} (cont : Continuous dens) (thins : StrictAntiOn dens (Ici 0)) :
    0 < ∫ r in (0 : ℝ)..rc, r * ∫ a in (0 : ℝ)..2 * π, dens (r * √((cos a / q) ^ 2 + sin a ^ 2)) * cos (2 * a) := by
  have c : Continuous fun r : ℝ => r * ∫ a in (0 : ℝ)..2 * π, dens (r * √((cos a / q) ^ 2 + sin a ^ 2)) * cos (2 * a) := by
    refine continuous_id.mul (intervalIntegral.continuous_parametric_intervalIntegral_of_continuous' ?_ _ _)
    refine Continuous.mul (cont.comp ?_) ?_ <;> fun_prop
  exact intervalIntegral.intervalIntegral_pos_of_pos_on (c.intervalIntegrable _ _) (fun r h => mul_pos h.1 (on_a_fixed_circle hq h.1 cont thins)) hr

/-- THE HEARTS' MEASURE: that sum over the number of stars inside the circle, which is their mean cos 2a. This gives the sign, not the size. It is for a smooth cluster as seen on the sky; q is the stretch as seen, the full one only from the side; the tide is not in it -/
theorem mean_on_a_fixed_disc {q rc : ℝ} (hq : 1 < q) (hr : 0 < rc) {dens : ℝ → ℝ} (cont : Continuous dens) (thins : StrictAntiOn dens (Ici 0)) (pos : ∀ R, 0 ≤ R → 0 < dens R) :
    0 < (∫ r in (0 : ℝ)..rc, r * ∫ a in (0 : ℝ)..2 * π, dens (r * √((cos a / q) ^ 2 + sin a ^ 2)) * cos (2 * a)) /
      ∫ r in (0 : ℝ)..rc, r * ∫ a in (0 : ℝ)..2 * π, dens (r * √((cos a / q) ^ 2 + sin a ^ 2)) := by
  refine div_pos (on_a_fixed_disc hq hr cont thins) ?_
  have c : Continuous fun r : ℝ => r * ∫ a in (0 : ℝ)..2 * π, dens (r * √((cos a / q) ^ 2 + sin a ^ 2)) := by
    refine continuous_id.mul (intervalIntegral.continuous_parametric_intervalIntegral_of_continuous' ?_ _ _)
    exact cont.comp (by fun_prop)
  refine intervalIntegral.intervalIntegral_pos_of_pos_on (c.intervalIntegrable _ _) (fun r h => mul_pos h.1 ?_) hr
  have c1 : Continuous fun a : ℝ => dens (r * √((cos a / q) ^ 2 + sin a ^ 2)) := cont.comp (by fun_prop)
  exact intervalIntegral.intervalIntegral_pos_of_pos (c1.intervalIntegrable _ _) (fun a => pos _ (mul_nonneg h.1.le (Real.sqrt_nonneg _))) (by positivity)

/-- a cluster as in `on_a_fixed_circle`: Plummer's, seen on the sky -/
theorem thins_is_not_empty : ∃ dens : ℝ → ℝ, Continuous dens ∧ StrictAntiOn dens (Ici 0) ∧ ∀ R, 0 < dens R := by
  refine ⟨fun R => 1 / (1 + R ^ 2) ^ 2, ?_, ?_, fun R => by positivity⟩
  · exact continuous_const.div (by fun_prop) fun R => by positivity
  · intro a ha b hb h
    have ha' : (0 : ℝ) ≤ a := ha
    have : a ^ 2 < b ^ 2 := pow_lt_pow_left₀ h ha' (by norm_num)
    exact one_div_lt_one_div_of_lt (by positivity) (pow_lt_pow_left₀ (by linarith) (by positivity) (by norm_num))

end
end TIDN
