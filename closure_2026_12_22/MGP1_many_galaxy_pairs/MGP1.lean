import Mathlib

/-!
# MGP1: the slow fall of a pair and the closed form of its score

`b1 b2` ordinary matter, `Q1 Q2` light's other mass, `q1 q2` the held share m/(1+m) of each galaxy, `h` the clock's far field (0 stiff, 1 soft).
Lean certifies that the conclusions follow from the premises, not that nature uses form B.

1. `pull_floor`: the pair always pulls itself together at least as strongly as its ordinary matter does. 2. `pull_le`: never more strongly than light says.
3. `softer_slower`: a softer clock only weakens the pull. 4. `more_held_slower`: so does a larger held share. 5. `score`: the score over the common factor A is a parabola round one best A. 6. `score_min`: so that A gives the least.
-/

open Finset

namespace MGP1

def pull (h b1 b2 Q1 Q2 q1 q2 : ℝ) : ℝ := (b1 + Q1) + (b2 + Q2) - h * (Q1 * q2 + Q2 * q1)

theorem pull_floor (h b1 b2 Q1 Q2 q1 q2 : ℝ) (h0 : 0 ≤ h) (h1 : h ≤ 1) (a1 : 0 ≤ Q1) (a2 : 0 ≤ Q2) (c1 : 0 ≤ q1) (c2 : 0 ≤ q2) (d1 : q1 ≤ 1) (d2 : q2 ≤ 1) :
    b1 + b2 ≤ pull h b1 b2 Q1 Q2 q1 q2 := by
  unfold pull
  have e1 : Q1 * q2 ≤ Q1 := by nlinarith
  have e2 : Q2 * q1 ≤ Q2 := by nlinarith
  have e3 : 0 ≤ Q1 * q2 + Q2 * q1 := by positivity
  nlinarith

theorem pull_le (h b1 b2 Q1 Q2 q1 q2 : ℝ) (h0 : 0 ≤ h) (a1 : 0 ≤ Q1) (a2 : 0 ≤ Q2) (c1 : 0 ≤ q1) (c2 : 0 ≤ q2) :
    pull h b1 b2 Q1 Q2 q1 q2 ≤ (b1 + Q1) + (b2 + Q2) := by
  unfold pull
  have : 0 ≤ h * (Q1 * q2 + Q2 * q1) := by positivity
  linarith

theorem softer_slower (h k b1 b2 Q1 Q2 q1 q2 : ℝ) (hk : h ≤ k) (a1 : 0 ≤ Q1) (a2 : 0 ≤ Q2) (c1 : 0 ≤ q1) (c2 : 0 ≤ q2) :
    pull k b1 b2 Q1 Q2 q1 q2 ≤ pull h b1 b2 Q1 Q2 q1 q2 := by
  unfold pull
  have : 0 ≤ Q1 * q2 + Q2 * q1 := by positivity
  nlinarith

theorem more_held_slower (h b1 b2 Q1 Q2 q1 q2 r1 r2 : ℝ) (h0 : 0 ≤ h) (a1 : 0 ≤ Q1) (a2 : 0 ≤ Q2) (c1 : q1 ≤ r1) (c2 : q2 ≤ r2) :
    pull h b1 b2 Q1 Q2 r1 r2 ≤ pull h b1 b2 Q1 Q2 q1 q2 := by
  unfold pull
  have e1 : Q1 * q2 ≤ Q1 * r2 := by gcongr
  have e2 : Q2 * q1 ≤ Q2 * r1 := by gcongr
  have e3 : h * (Q1 * q2 + Q2 * q1) ≤ h * (Q1 * r2 + Q2 * r1) := by gcongr
  linarith

theorem score {ι : Type*} (s : Finset ι) (w x : ι → ℝ) (c A : ℝ) (hW : (∑ i ∈ s, w i) + c ≠ 0) :
    (∑ i ∈ s, w i * (x i - A) ^ 2) + c * A ^ 2 =
      (∑ i ∈ s, w i * (x i) ^ 2) - (∑ i ∈ s, w i * x i) ^ 2 / ((∑ i ∈ s, w i) + c) + ((∑ i ∈ s, w i) + c) * (A - (∑ i ∈ s, w i * x i) / ((∑ i ∈ s, w i) + c)) ^ 2 := by
  have e : ∑ i ∈ s, w i * (x i - A) ^ 2 = (∑ i ∈ s, w i * (x i) ^ 2) - 2 * A * (∑ i ∈ s, w i * x i) + A ^ 2 * (∑ i ∈ s, w i) := by
    rw [mul_sum, mul_sum, ← sum_sub_distrib, ← sum_add_distrib]
    exact sum_congr rfl (fun i _ => by ring)
  rw [e]
  field_simp
  ring

theorem score_min {ι : Type*} (s : Finset ι) (w x : ι → ℝ) (c A : ℝ) (hW : 0 < (∑ i ∈ s, w i) + c) :
    (∑ i ∈ s, w i * (x i) ^ 2) - (∑ i ∈ s, w i * x i) ^ 2 / ((∑ i ∈ s, w i) + c) ≤ (∑ i ∈ s, w i * (x i - A) ^ 2) + c * A ^ 2 := by
  rw [score s w x c A hW.ne']
  have : 0 ≤ ((∑ i ∈ s, w i) + c) * (A - (∑ i ∈ s, w i * x i) / ((∑ i ∈ s, w i) + c)) ^ 2 := by positivity
  linarith

#print axioms pull_floor
#print axioms pull_le
#print axioms softer_slower
#print axioms more_held_slower
#print axioms score
#print axioms score_min

end MGP1
