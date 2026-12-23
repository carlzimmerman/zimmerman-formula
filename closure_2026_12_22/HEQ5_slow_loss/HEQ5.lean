import Mathlib
/-! HEQ5: the slow loss. Streams at one place, with charge m i and velocity v i, lose their motion against the common motion V with time tau:
    dv i/dt = ... - (v i - V)/tau. Information only; adopts nothing; kappa = 1/2 is fitted, and no footing enters. -/
namespace HEQ5
open Finset MeasureTheory

variable {ι : Type*}

/-- common motion of the streams in s -/
noncomputable def common (s : Finset ι) (m v : ι → ℝ) : ℝ := (∑ i ∈ s, m i * v i) / ∑ i ∈ s, m i

/-- L1. The loss gives no push to the whole: momentum is kept. -/
theorem momentum_kept {s : Finset ι} {m v : ι → ℝ} (tau : ℝ) (hm : ∑ i ∈ s, m i ≠ 0) :
    ∑ i ∈ s, m i * (-(v i - common s m v) / tau) = 0 := by
  have e : ∑ i ∈ s, m i * (v i - common s m v) = 0 := by
    simp only [mul_sub, sum_sub_distrib, ← sum_mul, common]
    rw [mul_div_cancel₀ _ hm, sub_self]
  calc ∑ i ∈ s, m i * (-(v i - common s m v) / tau) = -(∑ i ∈ s, m i * (v i - common s m v)) / tau := by
        rw [← sum_neg_distrib, sum_div]; exact sum_congr rfl fun i _ => by ring
    _ = 0 := by rw [e]; simp

/-- L2. The energy of motion changes at the rate - sum m (v - V)^2/tau. -/
theorem loss_rate {s : Finset ι} {m v : ι → ℝ} (tau : ℝ) (hm : ∑ i ∈ s, m i ≠ 0) :
    ∑ i ∈ s, m i * v i * (-(v i - common s m v) / tau) = -(∑ i ∈ s, m i * (v i - common s m v) ^ 2) / tau := by
  have z := momentum_kept (v := v) tau hm
  have e : ∀ i ∈ s, m i * v i * (-(v i - common s m v) / tau) = -(m i * (v i - common s m v) ^ 2) / tau + common s m v * (m i * (-(v i - common s m v) / tau)) :=
    fun i _ => by ring
  rw [sum_congr rfl e, sum_add_distrib, ← mul_sum, z, mul_zero, add_zero, ← sum_div, sum_neg_distrib]

/-- L3. No energy is lost exactly when all streams move together. So a single stream feels nothing. -/
theorem no_loss_iff_together {s : Finset ι} {m v : ι → ℝ} (pos : ∀ i ∈ s, 0 < m i) :
    ∑ i ∈ s, m i * (v i - common s m v) ^ 2 = 0 ↔ ∀ i ∈ s, v i = common s m v := by
  rw [sum_eq_zero_iff_of_nonneg fun i hi => mul_nonneg (pos i hi).le (sq_nonneg _)]
  refine forall₂_congr fun i hi => ?_
  rw [mul_eq_zero, or_iff_right (pos i hi).ne', sq_eq_zero_iff, sub_eq_zero]

/-- L4. Two streams with nothing else acting: their relative motion dies as exp(-t/tau), whatever their amounts. Sideways motion obeys the same equation. -/
theorem relative_motion_dies {w : ℝ → ℝ} {tau : ℝ} (h : ∀ t, HasDerivAt w (-(w t) / tau) t) (t : ℝ) : w t = w 0 * Real.exp (-t / tau) := by
  have d : ∀ x, HasDerivAt (fun x => w x * Real.exp (x / tau)) 0 x := fun x => by
    have a : HasDerivAt (fun x : ℝ => Real.exp (x / tau)) (Real.exp (x / tau) * (1 / tau)) x := ((hasDerivAt_id x).div_const tau).exp
    refine ((h x).mul a).congr_deriv ?_
    ring
  have c := is_const_of_deriv_eq_zero (fun x => (d x).differentiableAt) (fun x => (d x).deriv) t 0
  simp only [zero_div, Real.exp_zero, mul_one] at c
  rw [← c, mul_assoc, ← Real.exp_add]
  have : t / tau + -t / tau = 0 := by ring
  rw [this, Real.exp_zero, mul_one]

/-- L5. A shell in a well U that loses its motion with tau: the energy falls at the rate v^2/tau. -/
theorem energy_falls {x v U dU : ℝ → ℝ} {tau : ℝ} (hx : ∀ t, HasDerivAt x (v t) t) (hv : ∀ t, HasDerivAt v (-(dU (x t)) - v t / tau) t)
    (hU : ∀ r, HasDerivAt U (dU r) r) (t : ℝ) : HasDerivAt (fun t => v t ^ 2 / 2 + U (x t)) (-(v t ^ 2 / tau)) t := by
  have a := ((hv t).pow 2).div_const 2
  have b := (hU (x t)).comp t (hx t)
  refine (a.add b).congr_deriv ?_
  push_cast; ring

/-- L6. (Common motion zero, a well that does not change.) So it comes to rest on average: the mean of v^2 up to time T is at most tau (E0 - Umin)/T. -/
theorem comes_to_rest {x v U dU : ℝ → ℝ} {tau Um T : ℝ} (ht : 0 < tau) (hT : 0 < T) (hx : ∀ t, HasDerivAt x (v t) t)
    (hv : ∀ t, HasDerivAt v (-(dU (x t)) - v t / tau) t) (hU : ∀ r, HasDerivAt U (dU r) r) (low : ∀ r, Um ≤ U r) :
    (∫ t in (0 : ℝ)..T, v t ^ 2) / T ≤ tau * (v 0 ^ 2 / 2 + U (x 0) - Um) / T := by
  have cv : Continuous v := continuous_iff_continuousAt.2 fun t => (hv t).continuousAt
  have I := intervalIntegral.integral_eq_sub_of_hasDerivAt (a := 0) (b := T) (fun t _ => energy_falls hx hv hU t)
    ((by fun_prop : Continuous fun t => -(v t ^ 2 / tau)).intervalIntegrable 0 T)
  rw [intervalIntegral.integral_neg, intervalIntegral.integral_div] at I
  have l := low (x T)
  have q : (∫ t in (0 : ℝ)..T, v t ^ 2) / tau ≤ v 0 ^ 2 / 2 + U (x 0) - Um := by nlinarith [sq_nonneg (v T)]
  rw [div_le_iff₀ ht] at q
  gcongr
  linarith
end HEQ5
#print axioms HEQ5.momentum_kept
#print axioms HEQ5.loss_rate
#print axioms HEQ5.no_loss_iff_together
#print axioms HEQ5.relative_motion_dies
#print axioms HEQ5.energy_falls
#print axioms HEQ5.comes_to_rest
