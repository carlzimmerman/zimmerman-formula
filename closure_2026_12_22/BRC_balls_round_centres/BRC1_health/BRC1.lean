import Mathlib

/-!
# BRC1: logic of the ball energy's health
Lean certifies that conclusions follow from premises, not the premises (that the count of balls is bounded, that a halo thins outward, that a merging peak is a plain fold).
-/
namespace BRC1
open Real intervalIntegral

/-- Newton plus the bracket is "the stronger pull wins". -/
theorem stronger_wins (gb c H : ℝ) : gb + c + max (H - c) 0 = gb + max H c := by
  rcases le_total H c with h | h
  · rw [max_eq_right (by linarith), max_eq_right h]; ring
  · rw [max_eq_left (by linarith), max_eq_left h]; ring

/-- One galaxy never drives cold matter outward: `o` = open part of the ordinary mass `M`, `D` the centre factor. -/
theorem cold_net (M o C D : ℝ) (ho : 0 ≤ o) (hM : o ≤ M) (hD : D ≤ 1) : C ≤ C + M - D * o := by
  nlinarith [mul_le_mul_of_nonneg_right hD ho]

/-- Off centre in the halo: `w i` = -(mass lost from the ball as it moves off), any shells of radius. -/
theorem off_centre {ι : Type*} (s : Finset ι) (w M o D : ι → ℝ) (hw : ∀ i ∈ s, 0 ≤ w i) (ho : ∀ i ∈ s, 0 ≤ o i) (hM : ∀ i ∈ s, o i ≤ M i) (hD : ∀ i ∈ s, D i ≤ 1) :
    0 ≤ ∑ i ∈ s, w i * (M i - D i * o i) := by
  apply Finset.sum_nonneg; intro i hi
  apply mul_nonneg (hw i hi); nlinarith [mul_le_mul_of_nonneg_right (hD i hi) (ho i hi), hM i hi]

/-- Where the law wins at every radius and the centre factor is 1 the halo does not pull its galaxy back at all. -/
theorem off_centre_zero {ι : Type*} (s : Finset ι) (w M o D : ι → ℝ) (hD : ∀ i ∈ s, D i = 1) (ho : ∀ i ∈ s, o i = M i) :
    ∑ i ∈ s, w i * (M i - D i * o i) = 0 := by
  apply Finset.sum_eq_zero; intro i hi; rw [hD i hi, ho i hi]; ring

/-- An energy that does not change along `v` has no net force along `v` (all places shifted alike: momentum). -/
theorem balance {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] (f : E → ℝ) (f' : E →L[ℝ] ℝ) (x v : E) (hf : HasFDerivAt f f' x)
    (hinv : ∀ t : ℝ, f (x + t • v) = f x) : f' v = 0 := by
  have h1 : HasDerivAt (fun t : ℝ => x + t • v) v 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const v).const_add x
  have hf0 : HasFDerivAt f f' (x + (0 : ℝ) • v) := by simpa using hf
  have h2 := hf0.comp_hasDerivAt (0 : ℝ) h1
  have h3 : (f ∘ fun t : ℝ => x + t • v) = fun _ => f x := by funext t; simp [hinv t]
  rw [h3] at h2; exact h2.unique (hasDerivAt_const _ _)

/-- The energy scales with a logarithm of the distance: then it IS that logarithm, at every distance. -/
theorem scaling (T : ℝ → ℝ) (A : ℝ) (h : ∀ l d : ℝ, 0 < l → 0 < d → T (l * d) = T d - A * log l) (d : ℝ) (hd : 0 < d) : T d = T 1 - A * log d := by
  have := h d 1 hd one_pos; rwa [mul_one] at this

/-- A peak that ends as the fourth root: its part of the energy, and that this has the ordinary slope t^(1/4). -/
theorem root_sum (t : ℝ) : ∫ r in (0 : ℝ)..t, (t - r) ^ (1 / 4 : ℝ) = 4 / 5 * t ^ (5 / 4 : ℝ) := by
  rw [integral_comp_sub_left (fun x => x ^ (1 / 4 : ℝ)) t, sub_self, sub_zero, integral_rpow (Or.inl (by norm_num))]
  rw [zero_rpow (by norm_num)]; norm_num; ring
theorem root_slope (t : ℝ) (ht : 0 < t) : HasDerivAt (fun t : ℝ => 4 / 5 * t ^ (5 / 4 : ℝ)) (t ^ (1 / 4 : ℝ)) t := by
  have h := (hasDerivAt_rpow_const (p := (5 / 4 : ℝ)) (Or.inl ht.ne')).const_mul (4 / 5 : ℝ)
  have e : (4 / 5 : ℝ) * (5 / 4 * t ^ ((5 / 4 : ℝ) - 1)) = t ^ (1 / 4 : ℝ) := by
    have h2 : ((5 / 4 : ℝ) - 1) = 1 / 4 := by norm_num
    rw [h2, ← mul_assoc, show (4 / 5 : ℝ) * (5 / 4) = 1 by norm_num, one_mul]
  exact h.congr_deriv e

/-- A peak being born pulls as distance^(-1/4): the impulse over a stretch e is finite. -/
theorem born_impulse (e : ℝ) : ∫ x in (0 : ℝ)..e, x ^ (-(1 / 4) : ℝ) = 4 / 3 * e ^ (3 / 4 : ℝ) := by
  rw [integral_rpow (Or.inl (by norm_num)), show (-(1 / 4) + 1 : ℝ) = 3 / 4 by norm_num, zero_rpow (by norm_num)]; ring

/-- An extra energy that starts with the first power of the ripple: evenness is never a resting place, however stiff the rest (such e exist when b > 0). -/
theorem first_order_gain (a b : ℝ) (ha : 0 < a) (e : ℝ) (he : 0 < e) (hs : e < b / a) : a * e ^ 2 - b * e < 0 := by
  have : a * e < b := by rwa [lt_div_iff₀ ha, mul_comm] at hs
  nlinarith

/-- A floor of the energy bounds the motion. -/
theorem no_runaway (K U E B : ℝ) (h : K + U = E) (hB : -B ≤ U) : K ≤ E + B := by linarith
end BRC1
#print axioms BRC1.stronger_wins
#print axioms BRC1.cold_net
#print axioms BRC1.off_centre
#print axioms BRC1.off_centre_zero
#print axioms BRC1.balance
#print axioms BRC1.scaling
#print axioms BRC1.root_sum
#print axioms BRC1.root_slope
#print axioms BRC1.born_impulse
#print axioms BRC1.first_order_gain
#print axioms BRC1.no_runaway
