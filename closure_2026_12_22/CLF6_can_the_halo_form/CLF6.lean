import Mathlib

/-!
# CLF6: the energy ledger of a halo at rest, and one gentle history

`K` the energy of motion of the charge, `W` the energy of its layout (gravity, clock and the pull of ordinary matter), `Wg` the least value of `W`, reached by the law's halo at rest. `n i` and `g i` the charge of shell `i` (counted outward) in the real layout and in the resting one, `f i` how fast ordinary matter deepens the potential there.
Lean certifies that the conclusions follow from the premises, not that nature uses form B.

1. `never_rests`: energy kept and more of it than the resting halo has: the halo is never at rest in its layout. 2. `excess_kept`: motion plus misplacement stays what it was. 3. `bill`: to come to rest, exactly the excess must leave.
4. `spread_costs`: while ordinary matter gathers, a charge that is less concentrated than the resting halo gains excess, never loses it. 5. `early`: `8 (1+z)^2` per Mpc meets the limits at redshift 3400 and at the light elements. 6. `gentle`: a power of `1 + z` only falls with time. 7. `forest_past`: at fixed value at one redshift, a steeper power was stiffer at all earlier times.
-/

open Finset

namespace CLF6

theorem never_rests {K W : ℝ → ℝ} {Wg E : ℝ} (hE : ∀ t, K t + W t = E) (h : Wg < E) (t : ℝ) :
    ¬ (K t = 0 ∧ W t = Wg) := by
  rintro ⟨a, b⟩
  have := hE t
  rw [a, b] at this
  linarith

theorem excess_kept {K W : ℝ → ℝ} {Wg E : ℝ} (hE : ∀ t, K t + W t = E) (s t : ℝ) :
    K t + (W t - Wg) = K s + (W s - Wg) := by
  have a := hE t
  have b := hE s
  linarith

theorem bill {K0 W0 Wg L K1 W1 : ℝ} (hL : K1 + W1 = K0 + W0 - L) (h1 : K1 = 0) (h2 : W1 = Wg) :
    L = K0 + (W0 - Wg) := by
  subst h1 h2
  linarith

theorem spread_costs (m : ℕ) (n g f : ℕ → ℝ) (hf : Monotone f)
    (hD : ∀ k, ∑ i ∈ range k, n i ≤ ∑ i ∈ range k, g i)
    (hT : ∑ i ∈ range m, n i = ∑ i ∈ range m, g i) :
    0 ≤ ∑ i ∈ range m, f i * (n i - g i) := by
  have e := Finset.sum_range_by_parts f (fun i => n i - g i) m
  simp only [smul_eq_mul] at e
  rw [e]
  have z : ∑ i ∈ range m, (n i - g i) = 0 := by
    rw [sum_sub_distrib, hT, sub_self]
  rw [z, mul_zero, zero_sub, neg_nonneg]
  apply sum_nonpos
  intro i _
  apply mul_nonpos_of_nonneg_of_nonpos
  · have := hf (Nat.le_succ i)
    linarith
  · rw [sum_sub_distrib]
    have := hD (i + 1)
    linarith

theorem early : (198.25 : ℝ) < 8 * (1 + 3400) ^ 2 ∧ (8.89e6 : ℝ) < 8 * (1 + 4.26e8) ^ 2 := by
  constructor <;> norm_num

theorem gentle {m0 p x y : ℝ} (hm : 0 < m0) (hp : 0 < p) (hx : 0 < x) (h : x < y) :
    m0 * x ^ p < m0 * y ^ p :=
  mul_lt_mul_of_pos_left (Real.rpow_lt_rpow hx.le h hp) hm

theorem forest_past {a b p q x y : ℝ} (hb : 0 < b) (hx : 0 < x) (hxy : x ≤ y) (hpq : p ≤ q)
    (h : a * x ^ p = b * x ^ q) : a * y ^ p ≤ b * y ^ q := by
  have hy : 0 < y := lt_of_lt_of_le hx hxy
  have ea : a = b * x ^ (q - p) := by
    rw [Real.rpow_sub hx, mul_div_assoc', eq_div_iff (Real.rpow_pos_of_pos hx p).ne']
    exact h
  rw [ea]
  have s : b * y ^ q = b * y ^ (q - p) * y ^ p := by
    rw [mul_assoc, ← Real.rpow_add hy]
    congr 2
    ring
  rw [s]
  apply mul_le_mul_of_nonneg_right _ (Real.rpow_pos_of_pos hy p).le
  exact mul_le_mul_of_nonneg_left (Real.rpow_le_rpow hx.le hxy (by linarith)) hb.le

end CLF6

#print axioms CLF6.never_rests
#print axioms CLF6.excess_kept
#print axioms CLF6.bill
#print axioms CLF6.spread_costs
#print axioms CLF6.early
#print axioms CLF6.gentle
#print axioms CLF6.forest_past
