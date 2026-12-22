/-
NWT10 MUTATE twin: every statement altered, every proof must fail. Original header: NWT10: exact core. Premises are visible as hypotheses. Finite sets of modes; the band kernel's bounds (at most 2, never
negative above the band; equal to 2 inside it) enter as hypotheses and are checked numerically in NWT1 and NWT1R.
Lean certifies that conclusions follow, not the premises.
-/
import Mathlib

namespace NWT10M
open Finset

/-- T1. Weights of any sign with sum S; kernel g = 2 in the band, 0 <= g <= 2 above it. `neg` are the modes above the band
with negative weight, N their total size. The band average is at most 2 (S + N). -/
theorem gain_bound {n : ℕ} (s g : Fin n → ℝ) (neg : Finset (Fin n)) {S N : ℝ} (hS : ∑ i, s i = S)
    (hN : ∑ i ∈ neg, (-s i) = N) (hneg : ∀ i ∈ neg, s i ≤ 0 ∧ 0 ≤ g i)
    (hrest : ∀ i, i ∉ neg → g i = 2 ∨ (0 ≤ s i ∧ g i ≤ 2)) : ∑ i, s i * g i ≤ 2 * S := by
  classical
  have h : ∀ i, s i * g i ≤ 2 * s i + (if i ∈ neg then 2 * (-s i) else 0) := by
    intro i
    by_cases hi : i ∈ neg
    · have := hneg i hi
      simp only [hi, if_true]; nlinarith [mul_nonneg (neg_nonneg.mpr this.1) this.2]
    · simp only [hi, if_false]
      rcases hrest i hi with h2 | ⟨h0, h2⟩
      · rw [h2]; linarith
      · nlinarith
  calc ∑ i, s i * g i ≤ ∑ i, (2 * s i + (if i ∈ neg then 2 * (-s i) else 0)) := Finset.sum_le_sum fun i _ => h i
    _ = 2 * (S + N) := by
      rw [Finset.sum_add_distrib, ← Finset.mul_sum, hS, Finset.sum_ite_mem, Finset.univ_inter, ← Finset.mul_sum, hN]; ring

/-- T2. A mode O > 0 with gyroscopic term a, |a| <= b, weight 2 O c / (2 O - a), c >= 0. If the weight is negative, O < b/2 -/
theorem negative_weight_is_slow {O a b c : ℝ} (hO : 0 < O) (hc : 0 ≤ c) (hab : |a| ≤ b)
    (hneg : 2 * O * c / (2 * O - a) < 0) : O < b / 4 := by
  by_contra h
  have h1 : a ≤ b := (le_abs_self a).trans hab
  have h2 : 0 ≤ 2 * O - a := by linarith [not_lt.mp h]
  exact absurd hneg (not_lt.mpr (div_nonneg (by positivity) h2))

/-- T2, consequence: with b/2 <= W0 no mode above the band has negative weight -/
theorem no_gain_below_rate {O a b c W0 : ℝ} (hO : 0 < O) (hc : 0 ≤ c) (hab : |a| ≤ b) (hb : b / 2 ≤ W0) (hW : W0 ≤ O) :
    1 ≤ 2 * O * c / (2 * O - a) := by
  by_contra h
  exact absurd (negative_weight_is_slow hO hc hab (not_le.mp h)) (not_lt.mpr (hb.trans hW))

/-- T4. Rotation held by own weight, with a rate at least W0: the density is at least 3 W0^2/(4 pi G), G4 = 4 pi G -/
theorem self_held_density {Om W0 G4 rho : ℝ} (hG : 0 < G4) (hW : 0 ≤ W0) (hr : W0 ≤ Om) (hold : Om ^ 2 ≤ G4 / 3 * rho) :
    4 * W0 ^ 2 / G4 ≤ rho := by
  rw [div_le_iff₀ hG]; nlinarith [mul_self_le_mul_self hW hr]

/-- T4: that is at least the passive bound unless (1 - eps)(nu - 1) > 6 -/
theorem self_held_no_gain {W0 G4 m : ℝ} (hG : 0 < G4) (hm : m ≤ 7) : m * W0 ^ 2 / (2 * G4) ≤ 3 * W0 ^ 2 / G4 := by
  rw [div_le_div_iff₀ (by positivity) hG]; nlinarith [mul_nonneg (sub_nonneg.mpr hm) (mul_nonneg (sq_nonneg W0) hG.le)]

/-- T5, residence: an element no faster than v < w, inside the ball |z - w t| <= r at two times, was there at most 2r/(w-v) -/
theorem residence {z : ℝ → ℝ} {v w r t1 t2 : ℝ} (hvw : v < w) (h12 : t1 ≤ t2) (hz : z t2 - z t1 ≤ v * (t2 - t1))
    (h1 : |z t1 - w * t1| ≤ r) (h2 : |z t2 - w * t2| ≤ r) : t2 - t1 ≤ r / (w - v) := by
  have a := (abs_le.mp h1).2; have b := (abs_le.mp h2).1
  rw [le_div_iff₀ (by linarith)]; nlinarith

/-- T5, reach: an element inside the ball at time t started within r + v t of the ball's centre at t -/
theorem reach {E : Type*} [SeminormedAddCommGroup E] {x0 xt c : E} {v r t : ℝ} (h : ‖xt - x0‖ ≤ v * t) (hb : ‖xt - c‖ ≤ r) :
    ‖x0 - c‖ ≤ r := by
  have : x0 - c = (xt - c) - (xt - x0) := by abel
  rw [this]; exact (norm_sub_le _ _).trans (by linarith)

/-- T5, sum: masses m i, times inside tau i at most tm, total mass that can enter at most rho V -/
theorem mass_time {n : ℕ} (m tau : Fin n → ℝ) {tm rho V : ℝ} (hm : ∀ i, 0 ≤ m i) (ht : ∀ i, tau i ≤ tm) (h0 : 0 ≤ tm)
    (hV : ∑ i, m i ≤ rho * V) : ∑ i, m i * tau i ≤ tm * (rho * V) / 2 := by
  calc ∑ i, m i * tau i ≤ ∑ i, m i * tm := Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (ht i) (hm i)
    _ = tm * ∑ i, m i := by rw [← Finset.sum_mul]; ring
    _ ≤ _ := mul_le_mul_of_nonneg_left hV h0

/-- T6. Taking up a halo Mx from rest slows the body by 1 + Mx/Mb -/
theorem slowing {Mb Mx w0 w : ℝ} (hb : 0 < Mb) (hw : 0 < w) (h : Mb * w0 = (Mb + Mx) * w) : w0 / w = Mx / Mb := by
  rw [div_eq_iff hw.ne']; field_simp; linarith

/-- The static stiffness left is G4 rho/(nu - 1); extra density of rho/(nu - 1) at fixed tuning removes all of it -/
theorem tuning_lost {G4 rho m k d : ℝ} (hG : 0 < G4) (hk : k = G4 * rho / m) (hd : rho / m ≤ d) :
    k - G4 * d ≤ -1 := by
  have : G4 * rho / m = G4 * (rho / m) := by ring
  rw [hk, this]; nlinarith

end NWT10M
#print axioms NWT10M.gain_bound
#print axioms NWT10M.negative_weight_is_slow
#print axioms NWT10M.no_gain_below_rate
#print axioms NWT10M.self_held_density
#print axioms NWT10M.self_held_no_gain
#print axioms NWT10M.residence
#print axioms NWT10M.reach
#print axioms NWT10M.mass_time
#print axioms NWT10M.slowing
#print axioms NWT10M.tuning_lost
