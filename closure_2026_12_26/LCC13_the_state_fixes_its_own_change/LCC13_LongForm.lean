import LCC13_Statement
/-! A shape between two multiples of the flat one: its root and its inverse. -/
open Matrix
namespace LCC13.LongForm

variable {h : Matrix (Fin 3) (Fin 3) ℝ} {a c : ℝ}

lemma form (h : Matrix (Fin 3) (Fin 3) ℝ) (u v : Fin 3 → ℝ) : v ⬝ᵥ (h *ᵥ u) = ∑ i, ∑ j, h i j * v i * u j := by
  simp only [dotProduct, mulVec, Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring

lemma det_between (hp : h.PosDef) (h0 : 0 ≤ a) (hb : ∀ u : Fin 3 → ℝ, a * ∑ i, u i ^ 2 ≤ ∑ i, ∑ j, h i j * u i * u j ∧ ∑ i, ∑ j, h i j * u i * u j ≤ c * ∑ i, u i ^ 2) : a ^ 3 ≤ h.det ∧ h.det ≤ c ^ 3 := by
  have k : ∀ i, a ≤ hp.isHermitian.eigenvalues i ∧ hp.isHermitian.eigenvalues i ≤ c := fun i => by
    have e := hp.isHermitian.eigenvalues_eq i
    have n : ∑ j, (hp.isHermitian.eigenvectorBasis i : Fin 3 → ℝ) j ^ 2 = 1 := by
      have := hp.isHermitian.eigenvectorBasis.orthonormal.1 i
      rw [← EuclideanSpace.real_norm_sq_eq, this, one_pow]
    have := hb (hp.isHermitian.eigenvectorBasis i)
    rw [n, mul_one, mul_one, ← form] at this
    rw [e]; simpa using this
  have d : h.det = ∏ i, hp.isHermitian.eigenvalues i := by simpa using hp.isHermitian.det_eq_prod_eigenvalues
  rw [d, Fin.prod_univ_three]
  have p := fun i => h0.trans (k i).1
  have c0 := h0.trans ((k 0).1.trans (k 0).2)
  constructor
  · calc a ^ 3 = a * a * a := by ring
      _ ≤ _ := mul_le_mul (mul_le_mul (k 0).1 (k 1).1 h0 (p 0)) (k 2).1 h0 (mul_nonneg (p 0) (p 1))
  · calc _ ≤ c * c * c := mul_le_mul (mul_le_mul (k 0).2 (k 1).2 (p 1) c0) (k 2).2 (p 2) (mul_nonneg c0 c0)
      _ = c ^ 3 := by ring

lemma inv_low (hp : h.PosDef) (c0 : 0 < c) (hb : ∀ u : Fin 3 → ℝ, ∑ i, ∑ j, h i j * u i * u j ≤ c * ∑ i, u i ^ 2) (p : Fin 3 → ℝ) : ∑ i, p i ^ 2 ≤ c * ∑ i, ∑ j, h⁻¹ i j * p i * p j := by
  have hu : IsUnit h.det := hp.det_pos.ne'.isUnit
  have sy : hᵀ = h := by simpa using hp.isHermitian.eq
  set v := h⁻¹ *ᵥ p with hv
  have b : h *ᵥ v = p := by rw [hv, mulVec_mulVec, mul_nonsing_inv _ hu, one_mulVec]
  have pp : p ⬝ᵥ p = ∑ i, p i ^ 2 := Finset.sum_congr rfl fun i _ => (sq (p i)).symm
  have vp : v ⬝ᵥ (h *ᵥ p) = p ⬝ᵥ p := by rw [dotProduct_mulVec, ← mulVec_transpose, sy, b]
  have q : 0 ≤ (c • v - p) ⬝ᵥ (h *ᵥ (c • v - p)) := by simpa using hp.posSemidef.dotProduct_mulVec_nonneg (c • v - p)
  have l := hb p
  rw [← form] at l ⊢
  rw [mulVec_sub, mulVec_smul, b, sub_dotProduct, dotProduct_sub, dotProduct_sub, smul_dotProduct, smul_dotProduct, dotProduct_smul, dotProduct_smul, vp, dotProduct_comm v p] at q
  simp only [smul_eq_mul] at q
  rw [← hv, ← pp]; rw [← pp] at l
  have : c * (p ⬝ᵥ p) ≤ c * (c * (p ⬝ᵥ v)) := by nlinarith
  exact le_of_mul_le_mul_left this c0

end LCC13.LongForm
