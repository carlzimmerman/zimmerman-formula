import Mathlib
/-!
H2N2 planted twin (criteria 87be9cbf08, section 6): each theorem below is a statement of H2N2.lean with one hypothesis
dropped or one sign flipped, with the proof script of the original kept as far as it goes (the dropped hypothesis
replaced by an automatic tactic). This file MUST FAIL to compile, with an error in each of the three theorems.
H2N2.lean also exhibits counter-instances: `TW_wrong_sign`, `M1_counter`, `M2_counter`.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
-/

namespace H2N2_MUTATE

open Finset

noncomputable def Vsym (K G q k : ℝ) : ℝ := G + 1 / q - K / k

/-- M1: T1 with the hypothesis "G_i ≥ c for every i" DROPPED. -/
theorem M1_T1_no_lower_bound {ι : Type*} (s : Finset ι) (m Q c : ℝ) (G u : ι → ℝ)
    (hm : 0 ≤ m) (hQ : 0 ≤ Q) :
    c * ∑ i ∈ s, u i ^ 2 ≤ m * Q + ∑ i ∈ s, G i * u i ^ 2 := by
  have h1 : c * ∑ i ∈ s, u i ^ 2 = ∑ i ∈ s, c * u i ^ 2 := by rw [Finset.mul_sum]
  have h2 : ∑ i ∈ s, c * u i ^ 2 ≤ ∑ i ∈ s, G i * u i ^ 2 :=
    Finset.sum_le_sum (fun i hi => mul_le_mul_of_nonneg_right (by linarith) (sq_nonneg (u i)))
  have h3 : 0 ≤ m * Q := mul_nonneg hm hQ
  linarith

/-- M2: T3 (scalar core) with the hypothesis K q ≤ k (from h_i ≥ K, I4) DROPPED. -/
theorem M2_T3_no_I4 (K G c q k : ℝ) (hq : 0 < q) (hk : 0 < k) (hGc : c ≤ G) :
    c ≤ Vsym K G q k := by
  unfold Vsym
  have e : 1 / q - K / k = (k - K * q) / (q * k) := by field_simp
  have : 0 ≤ (k - K * q) / (q * k) := div_nonneg (by linarith) (mul_pos hq hk).le
  linarith

/-- M3: T3 with G ≥ c FLIPPED to G ≤ -c (a wrong-sign Pi^6 term), c > 0. -/
theorem M3_T3_wrong_sign (K G c q k : ℝ) (hq : 0 < q) (hk : 0 < k) (hKq : K * q ≤ k) (hc : 0 < c)
    (hGc : G ≤ -c) : c ≤ Vsym K G q k := by
  unfold Vsym
  have e : 1 / q - K / k = (k - K * q) / (q * k) := by field_simp
  have : 0 ≤ (k - K * q) / (q * k) := div_nonneg (by linarith) (mul_pos hq hk).le
  linarith

end H2N2_MUTATE
