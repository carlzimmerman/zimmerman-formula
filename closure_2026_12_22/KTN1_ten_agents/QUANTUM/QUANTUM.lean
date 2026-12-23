import Mathlib
/-! QUANTUM (KTN1). The law's energy in units a0^2/K is w(x) = -x - log(1-x), x = K|P|/a0.
At fixed polarization p = K|P| its slope in a0 is (a0/K) (2 w - x w'). Certifies algebra only, no premise.
kappa = 1/2 stays FITTED. -/
open Real
namespace QUANTUM
noncomputable section

def w (x : ℝ) : ℝ := -x - log (1 - x)

/-- the law's energy (times K) at fixed polarization p, as a function of a -/
def E (p a : ℝ) : ℝ := a ^ 2 * w (p / a)

theorem w_deriv {x : ℝ} (hx : x < 1) : HasDerivAt w (x / (1 - x)) x := by
  have h : 1 - x ≠ 0 := by linarith
  have h1 : HasDerivAt (fun y : ℝ => 1 - y) (-1) x := by
    simpa using (hasDerivAt_id x).const_sub 1
  have h2 : HasDerivAt w (-1 - -1 / (1 - x)) x := (hasDerivAt_id x).neg.sub (h1.log h)
  have e : x / (1 - x) = -1 - -1 / (1 - x) := by field_simp; ring
  rw [e]; exact h2

theorem E_deriv {p a : ℝ} (ha : 0 < a) (hp : p < a) :
    HasDerivAt (E p) (a * (2 * w (p / a) - (p / a) * ((p / a) / (1 - p / a)))) a := by
  have hx : p / a < 1 := (div_lt_one ha).2 hp
  have h1 : HasDerivAt (fun b : ℝ => p / b) (-p / a ^ 2) a := by
    have h0 : HasDerivAt (fun b : ℝ => p / b) ((0 * a - p * 1) / a ^ 2) a :=
      (hasDerivAt_const a p).div (hasDerivAt_id a) ha.ne'
    have e0 : (0 * a - p * 1) / a ^ 2 = -p / a ^ 2 := by ring
    rw [← e0]; exact h0
  have h2 : HasDerivAt (fun b : ℝ => w (p / b)) ((p / a) / (1 - p / a) * (-p / a ^ 2)) a :=
    (w_deriv hx).comp a h1
  have h3 : HasDerivAt (fun b : ℝ => b ^ 2) (2 * a) a := by simpa using hasDerivAt_pow 2 a
  have h4 := h3.mul h2
  have e : a * (2 * w (p / a) - (p / a) * ((p / a) / (1 - p / a)))
      = 2 * a * w (p / a) + a ^ 2 * ((p / a) / (1 - p / a) * (-p / a ^ 2)) := by
    generalize w (p / a) = W
    generalize (p / a) / (1 - p / a) = X
    have ha2 : a ^ 2 / a ^ 2 = 1 := div_self (pow_ne_zero 2 ha.ne')
    have ha1 : a * (p / a) = p := by field_simp
    have h5 : a ^ 2 * (X * (-p / a ^ 2)) = -(p * X) := by
      calc a ^ 2 * (X * (-p / a ^ 2)) = -(p * X) * (a ^ 2 / a ^ 2) := by ring
        _ = -(p * X) := by rw [ha2, mul_one]
    rw [h5]
    calc a * (2 * W - p / a * X) = 2 * a * W - (a * (p / a)) * X := by ring
      _ = 2 * a * W + -(p * X) := by rw [ha1]; ring
  rw [e]; exact h4

/-- 2 log t < t - 1/t for t > 1 -/
theorem two_log_lt {t : ℝ} (ht : 1 < t) : 2 * log t < t - t⁻¹ := by
  have hd : ∀ s : ℝ, 0 < s →
      HasDerivAt (fun s : ℝ => s - s⁻¹ - 2 * log s) (1 - -(s ^ 2)⁻¹ - 2 * s⁻¹) s := fun s hs =>
    ((hasDerivAt_id s).sub (hasDerivAt_inv hs.ne')).sub ((hasDerivAt_log hs.ne').const_mul 2)
  have mono : StrictMonoOn (fun s : ℝ => s - s⁻¹ - 2 * log s) (Set.Ici 1) := by
    apply strictMonoOn_of_deriv_pos (convex_Ici 1)
    · intro s hs
      exact (hd s (lt_of_lt_of_le one_pos hs)).continuousAt.continuousWithinAt
    · intro s hs
      rw [interior_Ici] at hs
      have hs1 : (1 : ℝ) < s := hs
      have hs0 : 0 < s := by linarith
      rw [(hd s hs0).deriv]
      have e : 1 - -(s ^ 2)⁻¹ - 2 * s⁻¹ = ((s - 1) / s) ^ 2 := by field_simp; ring
      rw [e]
      have : 0 < (s - 1) / s := div_pos (by linarith) hs0
      positivity
  have := mono (Set.mem_Ici.2 le_rfl) (Set.mem_Ici.2 ht.le) ht
  simp only [log_one, inv_one] at this
  linarith

theorem slope_neg {x : ℝ} (h0 : 0 < x) (h1 : x < 1) : 2 * w x - x * (x / (1 - x)) < 0 := by
  have hy : 0 < 1 - x := by linarith
  have ht : 1 < (1 - x)⁻¹ := (one_lt_inv₀ hy).2 (by linarith)
  have h := two_log_lt ht
  rw [log_inv, inv_inv] at h
  have e : (1 - x)⁻¹ - (1 - x) = 2 * x + x * (x / (1 - x)) := by field_simp; ring
  rw [e] at h
  unfold w; linarith

/-- at fixed p > 0 the law's energy falls strictly as a grows: no stationary a -/
theorem no_stationary {p a : ℝ} (hp0 : 0 < p) (hp : p < a) : deriv (E p) a < 0 := by
  have ha : 0 < a := by linarith
  rw [(E_deriv ha hp).deriv]
  exact mul_neg_of_pos_of_neg ha (slope_neg (div_pos hp0 ha) ((div_lt_one ha).2 hp))

/-- the same for any average with weights q >= 0, one of them on a polarization that is not zero -/
theorem average_neg {ι : Type*} (S : Finset ι) (q x : ι → ℝ) (hq : ∀ i ∈ S, 0 ≤ q i)
    (hx : ∀ i ∈ S, 0 ≤ x i ∧ x i < 1) (j : ι) (hj : j ∈ S) (hqj : 0 < q j) (hxj : 0 < x j) :
    ∑ i ∈ S, q i * (2 * w (x i) - x i * (x i / (1 - x i))) < 0 := by
  have hle : ∀ i ∈ S, q i * (2 * w (x i) - x i * (x i / (1 - x i))) ≤ 0 := by
    intro i hi
    apply mul_nonpos_of_nonneg_of_nonpos (hq i hi)
    rcases (hx i hi).1.eq_or_lt with h | h
    · rw [← h]; simp [w]
    · exact (slope_neg h (hx i hi).2).le
  calc _ < ∑ i ∈ S, (0 : ℝ) := Finset.sum_lt_sum hle
        ⟨j, hj, mul_neg_of_pos_of_neg hqj (slope_neg hxj (hx j hj).2)⟩
    _ = 0 := by simp

end
end QUANTUM
#print axioms QUANTUM.no_stationary
#print axioms QUANTUM.average_neg
