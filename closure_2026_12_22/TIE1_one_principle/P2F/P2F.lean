import Mathlib
/-! # P2F: rules that forbid adding a constant to the vacuum energy, with the law's own constant in them
`X` = V a0^2/(8 pi G) the law's constant, `C` every other constant, `D` the vacuum energy a rule leaves, `A` the a0 it leaves.
* `blind_hides`: a rule that sees only the sum C + X and is blind to added constants leaves something with no V in it.
* `fork`: with one kappa for every constant added, either the leftover does not change or a0 does. It does not use the sum-only premise and does not separate the branches: the third branch is in its first case.
* `scale_share`: two given equations give the share 1 - n/4; they are typed in, not derived from an action.
* `third_branch`, `not_sum`: about `left`, the formula that sequestering with the law on gravity's side gives, taken as the definition. It keeps X and a0, meets any kappa, and is no function of C + X.
* `leftover_nonneg`, `leftover_le`, `kappa_large`: the law's own share under the volume rule (not matter's) lies between 0 and the mean pull, so kappa^2 is at least 8 pi over the mean pull.
* `never_half`, `half_possible`: a0 = q c H misses 1/2 for q rational or rational over pi, but not for every q.
Lean certifies the algebra from these premises, not that a rule is right, nor the field equations of any rule. -/
open Real
noncomputable section
namespace P2F

theorem blind_hides {D : ℝ → ℝ → ℝ} {S : ℝ → ℝ} (hsum : ∀ C X, D C X = S (C + X)) (hblind : ∀ x k, S (x + k) = S x) :
    ∀ C X, D C X = D 0 0 := by
  intro C X; rw [hsum, hsum, show C + X = (0 + 0) + (C + X) by ring, hblind]

theorem fork {D A : ℝ → ℝ} {κ c G : ℝ} (hk : κ ≠ 0) (hc : c ≠ 0) (hG : G ≠ 0) (h : ∀ x, A x ^ 2 = κ ^ 2 * c ^ 2 * G * D x) :
    (∀ x k, D (x + k) = D x) ∨ ∃ x k, A (x + k) ≠ A x := by
  by_contra hn; push_neg at hn
  obtain ⟨⟨x, k, hD⟩, hA⟩ := hn
  apply hD
  have e := h (x + k); rw [hA x k, h x] at e
  exact (mul_left_cancel₀ (by positivity) e).symm

/-- `s` = sigma'/(lambda^4 mu^4); `h1`, `h2` are the equations of Lambda and lambda for a constant going as lambda^n -/
theorem scale_share {n C Lam s vol : ℝ} (hv : vol ≠ 0) (h1 : s = vol) (h2 : n * C * vol + 4 * Lam * s = 0) :
    Lam + C = (1 - n / 4) * C := by
  subst h1
  have : (n * C + 4 * Lam) * s = 0 := by linarith
  rcases mul_eq_zero.mp this with h | h
  · linarith
  · exact absurd h hv

/-- what is left when matter's constant has weight 4 and the law's has weight 0 -/
def left (C X : ℝ) : ℝ := (1 - 4 / 4) * C + (1 - 0 / 4) * X

theorem third_branch {κ a0 G : ℝ} (hk : 0 < κ) (ha : 0 < a0) (hG : 0 < G) :
    ∃ V : ℝ, V = 8 * π / κ ^ 2 ∧ ∀ C, κ ^ 2 = a0 ^ 2 / (G * left C (V * a0 ^ 2 / (8 * π * G))) := by
  have hp := pi_pos
  refine ⟨_, rfl, fun C => ?_⟩
  unfold left; field_simp; ring

theorem not_sum : ¬ ∃ S : ℝ → ℝ, ∀ C X, left C X = S (C + X) := by
  rintro ⟨S, h⟩
  have a := h 1 0; have b := h 0 1; unfold left at a b
  rw [show (1 : ℝ) + 0 = 0 + 1 by ring, ← b] at a; norm_num at a

def f (y : ℝ) : ℝ := y + y / (1 + y) - 2 * log (1 + y)

theorem leftover_nonneg {y : ℝ} (hy : 0 ≤ y) : 0 ≤ f y := by
  have h : 0 < 1 + y := by linarith
  have := Real.self_le_sinh_iff.mpr (Real.log_nonneg (by linarith : (1 : ℝ) ≤ 1 + y))
  rw [Real.sinh_log h] at this
  have e : y + y / (1 + y) = (1 + y) - (1 + y)⁻¹ := by field_simp; ring
  unfold f; rw [e]; linarith

theorem leftover_le {y : ℝ} (hy : 0 ≤ y) : f y ≤ y := by
  have h : 0 < 1 + y := by linarith
  have h1 := Real.one_sub_inv_le_log_of_pos h
  have e : y / (1 + y) = 1 - (1 + y)⁻¹ := by field_simp; ring
  have h2 := Real.log_nonneg (by linarith : (1 : ℝ) ≤ 1 + y)
  unfold f; rw [e]; linarith

theorem kappa_large {ι : Type*} (s : Finset ι) (p y : ι → ℝ) {κ : ℝ} (hp : ∀ i ∈ s, 0 ≤ p i) (hy : ∀ i ∈ s, 0 ≤ y i)
    (hV : 0 < ∑ i ∈ s, p i * f (y i)) (h : κ ^ 2 = 8 * π / ∑ i ∈ s, p i * f (y i)) : 8 * π / ∑ i ∈ s, p i * y i ≤ κ ^ 2 := by
  rw [h]
  exact div_le_div_of_nonneg_left (by positivity) hV
    (Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (leftover_le (hy i hi)) (hp i hi))

/-- H^2 = 8 pi G rho/3 gives kappa^2 = 8 pi q^2/3 -/
theorem never_half (r : ℚ) : 8 * π * (r : ℝ) ^ 2 / 3 ≠ (1 / 2) ^ 2 ∧ 8 * π * ((r : ℝ) / π) ^ 2 / 3 ≠ (1 / 2) ^ 2 := by
  have hp := pi_pos
  constructor
  · intro h
    have hr : (r : ℝ) ≠ 0 := by rintro h0; rw [h0] at h; norm_num at h
    apply irrational_pi; refine ⟨3 / (32 * r ^ 2), ?_⟩
    push_cast; field_simp; field_simp at h; linarith
  · intro h
    apply irrational_pi; refine ⟨32 * r ^ 2 / 3, ?_⟩
    push_cast; field_simp at h ⊢; linarith

theorem half_possible : 8 * π * (√(3 / (32 * π))) ^ 2 / 3 = (1 / 2) ^ 2 := by
  have hp := pi_pos
  rw [Real.sq_sqrt (by positivity)]; field_simp; norm_num

end P2F
#print axioms P2F.blind_hides
#print axioms P2F.fork
#print axioms P2F.scale_share
#print axioms P2F.third_branch
#print axioms P2F.not_sum
#print axioms P2F.leftover_nonneg
#print axioms P2F.leftover_le
#print axioms P2F.kappa_large
#print axioms P2F.never_half
#print axioms P2F.half_possible
