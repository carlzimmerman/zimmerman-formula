/- TCL1 addendum A1: a halo that lasts holds no more than form B's law gives at rest. K = G M_cold/(a0 r^2), b = G M_ordinary/(a0 r^2), E the push in a0.
   Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. -/
import Mathlib
namespace TCL1A1

/-- the balance of a round halo that lasts: density times (push less pull) is what the pressure of the motions changes outward, dP; if dP <= 0 the push is at most the pull -/
theorem push_le_pull {rho a0 E K b dP : ℝ} (hr : 0 < rho) (ha : 0 < a0) (h : rho * (a0 * E - a0 * (K + b)) = dP) (hP : dP ≤ 0) : E ≤ K + b := by
  have h1 : rho * (a0 * (E - (K + b))) ≤ 0 := by rw [← h] at hP; convert hP using 1; ring
  have h2 : a0 * (E - (K + b)) ≤ 0 := by
    by_contra h3; push Not at h3; exact absurd h1 (not_le.mpr (mul_pos hr h3))
  have h4 : E - (K + b) ≤ 0 := by
    by_contra h3; push Not at h3; exact absurd h2 (not_le.mpr (mul_pos ha h3))
  linarith

/-- L1. above its limit D0, with the push at most the pull, the cold share obeys K^2 + b K <= b -/
theorem lasting {D0 K b E : ℝ} (hK : D0 < K) (hE : 0 ≤ E) (hD : K = max D0 (E / (1 + E))) (h : E ≤ K + b) :
    K ^ 2 + b * K ≤ b := by
  have h1 : K = E / (1 + E) := by
    rcases max_choice D0 (E / (1 + E)) with h4 | h4
    · rw [h4] at hD; exact absurd hD (ne_of_gt hK)
    · rw [h4] at hD; exact hD
  have hp : 0 < 1 + E := by linarith
  have h2 : K * (1 + E) = E := by rw [h1]; field_simp
  have h3 : K < 1 := by rw [h1, div_lt_one hp]; linarith
  nlinarith

/-- L2. solved: K is at most (-b + sqrt(b^2+4b))/2, the halo that rests on the law -/
theorem at_most_law {K b : ℝ} (h : K ^ 2 + b * K ≤ b) : K ≤ (-b + Real.sqrt (b ^ 2 + 4 * b)) / 2 := by
  have h1 : (2 * K + b) ^ 2 ≤ b ^ 2 + 4 * b := by nlinarith
  have h2 : 2 * K + b ≤ Real.sqrt (b ^ 2 + 4 * b) := Real.le_sqrt_of_sq_le h1
  linarith

/-- L3. that root is form B's law: with x = K + b the whole pull in a0, x^2/(1+x) = b -/
theorem root_is_law {b : ℝ} (hb : 0 < b) : let K := (-b + Real.sqrt (b ^ 2 + 4 * b)) / 2; (K + b) ^ 2 / (1 + (K + b)) = b := by
  intro K
  have hs : Real.sqrt (b ^ 2 + 4 * b) ^ 2 = b ^ 2 + 4 * b := Real.sq_sqrt (by positivity)
  have hs0 : 0 ≤ Real.sqrt (b ^ 2 + 4 * b) := Real.sqrt_nonneg _
  have hp : 0 < 1 + (K + b) := by show 0 < 1 + ((-b + Real.sqrt (b ^ 2 + 4 * b)) / 2 + b); linarith
  rw [div_eq_iff hp.ne']
  show ((-b + Real.sqrt (b ^ 2 + 4 * b)) / 2 + b) ^ 2 = b * (1 + ((-b + Real.sqrt (b ^ 2 + 4 * b)) / 2 + b))
  nlinarith

/-- L4. the more ordinary matter, the more the law allows, but never one: K < 1 for every b -/
theorem law_root_lt_one {K b : ℝ} (hb : 0 ≤ b) (hK0 : 0 ≤ K) (h : K ^ 2 + b * K ≤ b) : K < 1 := by
  by_contra h1; push Not at h1
  nlinarith [mul_nonneg hb (sub_nonneg.mpr h1)]

/-- L5. a round-trip average: if every particle keeps coming back, its mean push equals its mean pull, so on average nothing beats the pull (finitely many instants) -/
theorem mean_balance {ι : Type*} (s : Finset ι) (E g : ι → ℝ) (h : ∑ i ∈ s, (E i - g i) = 0) : ∑ i ∈ s, E i = ∑ i ∈ s, g i := by
  rw [Finset.sum_sub_distrib] at h; linarith

/-- L6 (after the blind program's objection). for radial streams the balance reads rho (a0 E - g) = d(r^2 P)/dr / r^2: the bound needs r^2 P, not P, not to grow outward -/
theorem push_le_pull_radial {rho a0 E K b dQ r : ℝ} (hr : 0 < rho) (ha : 0 < a0) (h : rho * (a0 * E - a0 * (K + b)) = dQ / r ^ 2) (hQ : dQ ≤ 0) : E ≤ K + b :=
  push_le_pull hr ha h (div_nonpos_of_nonpos_of_nonneg hQ (by positivity))

/-- L7. where the cold share is above the law's, the push beats the pull, whatever moves there -/
theorem push_wins {D0 K b E : ℝ} (hK : D0 < K) (hE : 0 ≤ E) (hD : K = max D0 (E / (1 + E))) (h : b < K ^ 2 + b * K) : K + b < E := by
  by_contra h1; push Not at h1
  exact absurd (lasting hK hE hD h1) (not_le.mpr h)

/-- L8. so nothing stays there: a piece of matter whose radius is always driven outward by at least c (turning adds to it) leaves every bounded region -/
theorem nothing_stays {r v a : ℝ → ℝ} {c B : ℝ} (hc : 0 < c) (hr : ∀ t, HasDerivAt r (v t) t) (hv : ∀ t, HasDerivAt v (a t) t) (ha : ∀ t, c ≤ a t) : ¬ ∀ t, r t ≤ B := by
  intro hB
  have h1 : Monotone (fun t => v t - c * t) := by
    apply monotone_of_hasDerivAt_nonneg (f' := fun t => a t - c)
    · intro t
      have h2 : HasDerivAt (fun t => v t - c * t) (a t - c * 1) t := (hv t).sub ((hasDerivAt_id t).const_mul c)
      simpa using h2
    · intro t; have := ha t; simp only [Pi.zero_apply]; linarith
  have h3 : ∀ t, 0 ≤ t → v 0 + c * t ≤ v t := by
    intro t ht; have := h1 ht; simp only [mul_zero, sub_zero] at this; linarith
  have h4 : MonotoneOn (fun t => r t - (v 0 * t + c / 2 * t ^ 2)) (Set.Ici 0) := by
    apply monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici 0) (f' := fun t => v t - (v 0 + c * t))
    · exact fun t _ => (((hr t).continuousAt).sub (by fun_prop)).continuousWithinAt
    · intro t _
      have h5 : HasDerivAt (fun t : ℝ => v 0 * t + c / 2 * t ^ 2) (v 0 + c * t) t := by
        have h6 : HasDerivAt (fun t : ℝ => v 0 * t + c / 2 * t ^ 2) (v 0 * 1 + c / 2 * ((2 : ℕ) * t ^ (2 - 1))) t := ((hasDerivAt_id t).const_mul (v 0)).add ((hasDerivAt_pow 2 t).const_mul (c / 2))
        have h7 : v 0 * 1 + c / 2 * ((2 : ℕ) * t ^ (2 - 1)) = v 0 + c * t := by norm_num; ring
        rwa [h7] at h6
      exact ((hr t).sub h5).hasDerivWithinAt
    · intro t ht; rw [interior_Ici] at ht; have := h3 t (le_of_lt ht); linarith
  have hM : 0 ≤ |v 0| + |B| + |r 0| + 1 := by positivity
  obtain ⟨T, hT1, hT2⟩ : ∃ T : ℝ, 1 ≤ T ∧ 2 * (|v 0| + |B| + |r 0| + 1) ≤ c * T := by
    refine ⟨max 1 (2 * (|v 0| + |B| + |r 0| + 1) / c), le_max_left _ _, ?_⟩
    have h7 := le_max_right (1 : ℝ) (2 * (|v 0| + |B| + |r 0| + 1) / c)
    calc 2 * (|v 0| + |B| + |r 0| + 1) = c * (2 * (|v 0| + |B| + |r 0| + 1) / c) := by field_simp
      _ ≤ c * _ := mul_le_mul_of_nonneg_left h7 hc.le
  have hT0 : (0 : ℝ) ≤ T := by linarith
  have h8 := h4 (Set.mem_Ici.mpr le_rfl) (Set.mem_Ici.mpr hT0) hT0
  simp only [mul_zero, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, add_zero, sub_zero] at h8
  have h9 := hB T
  have a1 := neg_abs_le (v 0); have a2 := le_abs_self B; have a3 := neg_abs_le (r 0)
  have h10 : (|v 0| + |B| + |r 0| + 1) * T ≤ c / 2 * T ^ 2 := by nlinarith
  nlinarith [abs_nonneg (v 0), abs_nonneg B, abs_nonneg (r 0)]

end TCL1A1
#print axioms TCL1A1.push_le_pull
#print axioms TCL1A1.lasting
#print axioms TCL1A1.at_most_law
#print axioms TCL1A1.root_is_law
#print axioms TCL1A1.law_root_lt_one
#print axioms TCL1A1.mean_balance
#print axioms TCL1A1.push_le_pull_radial
#print axioms TCL1A1.push_wins
#print axioms TCL1A1.nothing_stays
