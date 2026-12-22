import Mathlib

/-!
# WGH1: the weight from lensing, and the score with a measured weight

`w` ring weights, `T` the simulated signal, `y` the measured one, `a` the weight ratio alpha, `x` the pairs' ln speed ratios, `m` and `c` the measured ln A and its weight 1/s^2.
Lean certifies that the conclusions follow from the premises, not that nature uses form B or that the halos are the simulation's.

1. `returns`: a signal that is alpha times the model gives alpha back, whatever the weights. 2. `offset`: anything added to the signal shifts alpha by its weighted share. 3. `deficit`: dividing by random weights where the pairs have fewer sources makes the pairs look too light.
4. `half_log`: speeds go with the root of the mass, so ln A is half of ln alpha. 5. `recentre`: the score with a measured weight is MGP1's score of the shifted ratios. 6. `away_costs`: the further the needed weight lies above the measured one, the more the weighing costs it.
-/

open Finset

namespace WGH1

noncomputable def alpha {ι : Type*} (s : Finset ι) (w T y : ι → ℝ) : ℝ := (∑ i ∈ s, w i * y i) / ∑ i ∈ s, w i * T i

theorem returns {ι : Type*} (s : Finset ι) (w T : ι → ℝ) (a : ℝ) (h : ∑ i ∈ s, w i * T i ≠ 0) :
    alpha s w T (fun i => a * T i) = a := by
  unfold alpha
  have e : ∑ i ∈ s, w i * (a * T i) = a * ∑ i ∈ s, w i * T i := by
    rw [mul_sum]
    exact sum_congr rfl (fun i _ => by ring)
  rw [e]
  field_simp

theorem offset {ι : Type*} (s : Finset ι) (w T y d : ι → ℝ) :
    alpha s w T (fun i => y i + d i) = alpha s w T y + alpha s w T d := by
  unfold alpha
  rw [← add_div, ← sum_add_distrib]
  congr 1
  exact sum_congr rfl (fun i _ => by ring)

theorem deficit (S W R : ℝ) (hS : 0 < S) (hW : 0 < W) (h : W < R) : S / R < S / W := by
  exact div_lt_div_of_pos_left hS hW h

theorem half_log (a : ℝ) (h : 0 < a) : Real.log (Real.sqrt a) = 1 / 2 * Real.log a := by
  rw [Real.log_sqrt h.le]
  ring

theorem recentre {ι : Type*} (s : Finset ι) (w x : ι → ℝ) (c m A : ℝ) :
    (∑ i ∈ s, w i * (x i - A) ^ 2) + c * (A - m) ^ 2 = (∑ i ∈ s, w i * ((x i - m) - (A - m)) ^ 2) + c * (A - m) ^ 2 := by
  congr 1
  exact sum_congr rfl (fun i _ => by ring)

theorem away_costs (c m A B : ℝ) (hc : 0 < c) (h1 : m ≤ A) (h2 : A < B) : c * (A - m) ^ 2 < c * (B - m) ^ 2 := by
  have : (A - m) ^ 2 < (B - m) ^ 2 := by nlinarith
  exact mul_lt_mul_of_pos_left this hc

#print axioms returns
#print axioms offset
#print axioms deficit
#print axioms half_log
#print axioms recentre
#print axioms away_costs

end WGH1
