import Mathlib
/-!
H2N4 (criteria FROZEN_CRITERIA.md, 3ad30f265d): the operator step of G8b (H2) that `H2N2.lean` takes as a hypothesis.

H2N2's chain: H >= K  ==>  A_H <= L/K  ==>  A_H^-1 >= K L^-1  ==>  V - G = A_H^-1 - K L^-1 >= 0, with
V = A_H^-1 - K L^-1 + G, A_H = -div H^-1 grad, L = -Laplacian, G = gamma_L Theta >= 0.

This file states and proves the FINITE-DIMENSIONAL (discretised) chain for real matrices of any size:
  T-a  |Y| < 1  ==>  M_T = 1/(1-|Y|) >= 1, M_L = 1/(1-|Y|)^2 >= 1, and H - K 1 PSD for H = K diag(M), any frame.
  T-b  P <= Q (Loewner)  ==>  D^T P D <= D^T Q D for rectangular D; and H >= K 1 ==> D^T H^-1 D <= K^-1 D^T D.
  T-c  A, B positive definite, A <= B  ==>  B^-1 <= A^-1. Real matrices: proved here from the identity
       A^-1 - B^-1 = C^T A C + B^-1 (B - A) B^-1, C = A^-1 - B^-1. Complex matrices: Mathlib's C*-algebra lemma
       `CStarAlgebra.ringInverse_le_ringInverse`, instantiated on `Matrix n n ℂ` (theorem Tc_mathlib_complex).
  T-d  D injective (faces x cells), F, Ai positive definite, Ai <= K^-1 F (the discrete H >= K), G PSD:
       A = D^T Ai D, L = D^T F D  ==>  A^-1 - K L^-1 PSD, V - G PSD, u^T G u <= u^T V u for all u.
  T-e  the Jeans floor: A <= rho L, x^T V9 x >= -K x^T L^-1 x, x != 0  ==>  (x^T V9 x)/(x^T A^-1 x) >= -K rho.
It does NOT state the continuum operators (unbounded A_H and L on L2(Omega), form domains, Kato VI 2.6), the
elimination D1, that a particular finite-volume code has the form D^T Ai D, or that |Y| < 1 on a background.
No `sorry`, no `axiom`.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
-/

namespace H2N4

open Matrix

/-! ## T-a: the structural inequality I4 -/

/-- T-a (transverse): |Y| < 1 gives M_T = 1/(1 - |Y|) >= 1. -/
theorem Ta_MT (Y : ℝ) (hY : |Y| < 1) : 1 ≤ 1 / (1 - |Y|) := by
  have h0 : 0 < 1 - |Y| := by linarith
  rw [le_div_iff₀ h0]
  linarith [abs_nonneg Y]

/-- T-a (longitudinal): |Y| < 1 gives M_L = 1/(1 - |Y|)^2 >= 1. -/
theorem Ta_ML (Y : ℝ) (hY : |Y| < 1) : 1 ≤ 1 / (1 - |Y|) ^ 2 := by
  have h0 : 0 < 1 - |Y| := by linarith
  have h1 : 1 - |Y| ≤ 1 := by linarith [abs_nonneg Y]
  have h2 : (1 - |Y|) ^ 2 ≤ 1 := by nlinarith
  rw [le_div_iff₀ (by positivity)]
  linarith

/-- T-a (matrix): a diagonal H = K diag(M_i) with every M_i >= 1 and K > 0 has H - K 1 positive semidefinite. -/
theorem Ta_diag {n : Type*} [Fintype n] [DecidableEq n] (K : ℝ) (hK : 0 < K) (M : n → ℝ)
    (hM : ∀ i, 1 ≤ M i) : (diagonal (fun i => K * M i) - K • (1 : Matrix n n ℝ)).PosSemidef := by
  have e : diagonal (fun i => K * M i) - K • (1 : Matrix n n ℝ) = diagonal (fun i => K * M i - K) := by
    ext i j
    by_cases h : i = j
    · subst h; simp
    · simp [h]
  rw [e]
  exact PosSemidef.diagonal (fun i => by
    have := hM i
    show 0 ≤ K * M i - K
    nlinarith)

/-- T-a in the local frame of H2N2: H = K diag(M_L, M_T, M_T) with M from |Y| < 1. -/
theorem Ta_H (K Y : ℝ) (hK : 0 < K) (hY : |Y| < 1) :
    (diagonal (fun i => K * (![1 / (1 - |Y|) ^ 2, 1 / (1 - |Y|), 1 / (1 - |Y|)] : Fin 3 → ℝ) i)
      - K • (1 : Matrix (Fin 3) (Fin 3) ℝ)).PosSemidef :=
  Ta_diag K hK _ (fun i => by
    fin_cases i
    · simpa using Ta_ML Y hY
    · simpa using Ta_MT Y hY
    · simpa using Ta_MT Y hY)

/-- T-a in any orthonormal frame: if H - K 1 is PSD and R^T R = 1, then R^T H R - K 1 is PSD. -/
theorem Ta_rotated {n : Type*} [Fintype n] [DecidableEq n] (K : ℝ) (H R : Matrix n n ℝ)
    (hH : (H - K • (1 : Matrix n n ℝ)).PosSemidef) (hR : Rᴴ * R = 1) :
    (Rᴴ * H * R - K • (1 : Matrix n n ℝ)).PosSemidef := by
  have e : Rᴴ * (H - K • (1 : Matrix n n ℝ)) * R = Rᴴ * H * R - K • (1 : Matrix n n ℝ) := by
    rw [Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_smul, Matrix.mul_one, Matrix.smul_mul, hR]
  rw [← e]
  exact hH.conjTranspose_mul_mul_same R

/-! ## T-b: congruence -/

/-- T-b (general): P <= Q in the Loewner order gives D^T P D <= D^T Q D for every rectangular D. -/
theorem Tb_congr {m n : Type*} [Fintype m] [Fintype n] (P Q : Matrix m m ℝ) (D : Matrix m n ℝ)
    (h : (Q - P).PosSemidef) : (Dᴴ * Q * D - Dᴴ * P * D).PosSemidef := by
  have e : Dᴴ * Q * D - Dᴴ * P * D = Dᴴ * (Q - P) * D := by
    rw [Matrix.mul_sub, Matrix.sub_mul]
  rw [e]
  exact h.conjTranspose_mul_mul_same D

/-- Scalar multiples of an invertible matrix: (k A)^-1 = k^-1 A^-1. -/
theorem inv_smul_mat {n : Type*} [Fintype n] [DecidableEq n] (A : Matrix n n ℝ) (hA : IsUnit A.det)
    (k : ℝ) (hk : k ≠ 0) : (k • A)⁻¹ = k⁻¹ • A⁻¹ := by
  apply Matrix.inv_eq_left_inv
  rw [Matrix.smul_mul, Matrix.mul_smul, smul_smul, nonsing_inv_mul A hA, inv_mul_cancel₀ hk, one_smul]

/-! ## T-c: the inverse is order-reversing on positive definite matrices -/

/-- T-c (real matrices, any size): A, B positive definite and B - A PSD give A^-1 - B^-1 PSD.
Proof: A^-1 - B^-1 = C^T A C + (B^-1)^T (B - A) B^-1 with C = A^-1 - B^-1. -/
theorem Tc_inv_antitone {n : Type*} [Fintype n] [DecidableEq n] {A B : Matrix n n ℝ}
    (hA : A.PosDef) (hB : B.PosDef) (hAB : (B - A).PosSemidef) : (A⁻¹ - B⁻¹).PosSemidef := by
  have hAd : IsUnit A.det := (Matrix.isUnit_iff_isUnit_det A).mp hA.isUnit
  have hBd : IsUnit B.det := (Matrix.isUnit_iff_isUnit_det B).mp hB.isUnit
  have hC : (A⁻¹ - B⁻¹).IsHermitian := hA.isHermitian.inv.sub hB.isHermitian.inv
  have e1 : A⁻¹ * A = 1 := nonsing_inv_mul A hAd
  have e2 : A * A⁻¹ = 1 := mul_nonsing_inv A hAd
  have e3 : B * B⁻¹ = 1 := mul_nonsing_inv B hBd
  have key : A⁻¹ - B⁻¹ = (A⁻¹ - B⁻¹)ᴴ * A * (A⁻¹ - B⁻¹) + (B⁻¹)ᴴ * (B - A) * B⁻¹ := by
    rw [hC.eq, hB.isHermitian.inv.eq]
    calc A⁻¹ - B⁻¹
        = (A⁻¹ * A) * A⁻¹ - (A⁻¹ * A) * B⁻¹ - B⁻¹ * (A * A⁻¹) + B⁻¹ * (B * B⁻¹) := by
          simp only [e1, e2, e3, Matrix.one_mul, Matrix.mul_one]; abel
      _ = (A⁻¹ - B⁻¹) * A * (A⁻¹ - B⁻¹) + B⁻¹ * (B - A) * B⁻¹ := by noncomm_ring
  rw [key]
  exact (hA.posSemidef.conjTranspose_mul_mul_same _).add (hAB.conjTranspose_mul_mul_same _)

section Cstar
open scoped MatrixOrder Matrix.Norms.L2Operator ComplexOrder

/-- T-c (complex matrices, any size) from Mathlib's C*-algebra lemma `CStarAlgebra.ringInverse_le_ringInverse`
(Loewner order `MatrixOrder`, C*-algebra structure from the L2 operator norm). -/
theorem Tc_mathlib_complex {n : Type*} [Fintype n] [DecidableEq n] {A B : Matrix n n ℂ}
    (hA : A.PosDef) (hAB : A ≤ B) : B⁻¹ ≤ A⁻¹ := by
  have hApos : IsStrictlyPositive A := Matrix.isStrictlyPositive_iff_posDef.mpr hA
  have h := CStarAlgebra.ringInverse_le_ringInverse hAB hApos
  rwa [← Matrix.nonsing_inv_eq_ringInverse, ← Matrix.nonsing_inv_eq_ringInverse] at h

end Cstar

/-- T-b with H: H positive definite and H - K 1 PSD (K > 0) give D^T H^-1 D <= K^-1 D^T D. -/
theorem Tb_H {f c : Type*} [Fintype f] [Fintype c] [DecidableEq f] (K : ℝ) (hK : 0 < K)
    (H : Matrix f f ℝ) (D : Matrix f c ℝ) (hH : H.PosDef) (hHK : (H - K • (1 : Matrix f f ℝ)).PosSemidef) :
    (K⁻¹ • (Dᴴ * D) - Dᴴ * H⁻¹ * D).PosSemidef := by
  have hK1 : (K • (1 : Matrix f f ℝ)).PosDef := PosDef.one.smul hK
  have hinv := Tc_inv_antitone hK1 hH hHK
  rw [inv_smul_mat 1 (by simp) K hK.ne', inv_one] at hinv
  have := Tb_congr H⁻¹ (K⁻¹ • (1 : Matrix f f ℝ)) D hinv
  rwa [Matrix.mul_smul, Matrix.mul_one, Matrix.smul_mul] at this

/-! ## T-d: assembly, general dimension -/

/-- T-d. D : faces x cells with injective action (Dirichlet outer face); F (face weights) and Ai (the discrete
H^-1 with weights) positive definite with Ai <= K^-1 F (the discrete H >= K); G PSD. With A = D^T Ai D and
L = D^T F D: A^-1 - K L^-1 is PSD, V - G is PSD for V = A^-1 - K L^-1 + G, V is PSD, and u^T G u <= u^T V u. -/
theorem Td_assembly {f c : Type*} [Fintype f] [Fintype c] [DecidableEq f] [DecidableEq c]
    (K : ℝ) (hK : 0 < K) (D : Matrix f c ℝ) (hD : Function.Injective D.mulVec)
    (F Ai : Matrix f f ℝ) (hF : F.PosDef) (hAi : Ai.PosDef) (hAiF : (K⁻¹ • F - Ai).PosSemidef)
    (G : Matrix c c ℝ) (hG : G.PosSemidef) :
    ((Dᴴ * Ai * D)⁻¹ - K • (Dᴴ * F * D)⁻¹).PosSemidef ∧
    (((Dᴴ * Ai * D)⁻¹ - K • (Dᴴ * F * D)⁻¹ + G) - G).PosSemidef ∧
    ((Dᴴ * Ai * D)⁻¹ - K • (Dᴴ * F * D)⁻¹ + G).PosSemidef ∧
    ∀ u : c → ℝ, u ⬝ᵥ (G *ᵥ u) ≤ u ⬝ᵥ (((Dᴴ * Ai * D)⁻¹ - K • (Dᴴ * F * D)⁻¹ + G) *ᵥ u) := by
  have hA : (Dᴴ * Ai * D).PosDef := hAi.conjTranspose_mul_mul_same hD
  have hL : (Dᴴ * F * D).PosDef := hF.conjTranspose_mul_mul_same hD
  have hKi : 0 < K⁻¹ := inv_pos.mpr hK
  have hKL : (K⁻¹ • (Dᴴ * F * D)).PosDef := hL.smul hKi
  have hle : (K⁻¹ • (Dᴴ * F * D) - Dᴴ * Ai * D).PosSemidef := by
    have := Tb_congr Ai (K⁻¹ • F) D hAiF
    rwa [Matrix.mul_smul, Matrix.smul_mul] at this
  have hinv := Tc_inv_antitone hA hKL hle
  have hLd : IsUnit (Dᴴ * F * D).det := (Matrix.isUnit_iff_isUnit_det _).mp hL.isUnit
  rw [inv_smul_mat _ hLd K⁻¹ hKi.ne', inv_inv] at hinv
  have hVG : ((Dᴴ * Ai * D)⁻¹ - K • (Dᴴ * F * D)⁻¹ + G) - G = (Dᴴ * Ai * D)⁻¹ - K • (Dᴴ * F * D)⁻¹ := by
    abel
  refine ⟨hinv, by rw [hVG]; exact hinv, hinv.add hG, fun u => ?_⟩
  have h0 := hinv.dotProduct_mulVec_nonneg u
  rw [star_trivial] at h0
  rw [Matrix.add_mulVec, dotProduct_add]
  linarith

/-- T-d with the volume scaling of the finite-volume code (S = W^(1/2), or any matrix): S^T (A^-1 - K L^-1) S + G
is bounded below by G as quadratic forms. -/
theorem Td_scaled {f c : Type*} [Fintype f] [Fintype c] [DecidableEq f] [DecidableEq c]
    (K : ℝ) (hK : 0 < K) (D : Matrix f c ℝ) (hD : Function.Injective D.mulVec)
    (F Ai : Matrix f f ℝ) (hF : F.PosDef) (hAi : Ai.PosDef) (hAiF : (K⁻¹ • F - Ai).PosSemidef)
    (S G : Matrix c c ℝ) (u : c → ℝ) :
    u ⬝ᵥ (G *ᵥ u) ≤ u ⬝ᵥ ((Sᴴ * ((Dᴴ * Ai * D)⁻¹ - K • (Dᴴ * F * D)⁻¹) * S + G) *ᵥ u) := by
  have h := ((Td_assembly K hK D hD F Ai hF hAi hAiF 0 PosSemidef.zero).1.conjTranspose_mul_mul_same S)
  have h0 := h.dotProduct_mulVec_nonneg u
  rw [star_trivial] at h0
  rw [Matrix.add_mulVec, dotProduct_add]
  linarith

/-- T-d, plain-norm floor: with G = diag(g) and g_i >= c, c |u|^2 <= u^T V u. -/
theorem Td_floor {f c : Type*} [Fintype f] [Fintype c] [DecidableEq f] [DecidableEq c]
    (K : ℝ) (hK : 0 < K) (D : Matrix f c ℝ) (hD : Function.Injective D.mulVec)
    (F Ai : Matrix f f ℝ) (hF : F.PosDef) (hAi : Ai.PosDef) (hAiF : (K⁻¹ • F - Ai).PosSemidef)
    (g : c → ℝ) (c0 : ℝ) (hc0 : 0 ≤ c0) (hg : ∀ i, c0 ≤ g i) (u : c → ℝ) :
    c0 * (u ⬝ᵥ u) ≤ u ⬝ᵥ (((Dᴴ * Ai * D)⁻¹ - K • (Dᴴ * F * D)⁻¹ + diagonal g) *ᵥ u) := by
  have hG : (diagonal g).PosSemidef := PosSemidef.diagonal (fun i => le_trans hc0 (hg i))
  have h := (Td_assembly K hK D hD F Ai hF hAi hAiF (diagonal g) hG).2.2.2 u
  have h2 : c0 * (u ⬝ᵥ u) ≤ u ⬝ᵥ (diagonal g *ᵥ u) := by
    simp only [dotProduct, mulVec_diagonal, Finset.mul_sum]
    exact Finset.sum_le_sum (fun i _ => by nlinarith [hg i, mul_self_nonneg (u i)])
  linarith

/-- Chain T-a -> T-d on a diagonal (per-face) discretisation: face weights w > 0 and M_f >= 1 give
Ai = diag(w_f / (K M_f)) positive definite with Ai <= K^-1 diag(w). -/
theorem Td_diag_instance {f : Type*} [Fintype f] [DecidableEq f] (K : ℝ) (hK : 0 < K) (w M : f → ℝ)
    (hw : ∀ i, 0 < w i) (hM : ∀ i, 1 ≤ M i) :
    (diagonal (fun i => w i / (K * M i))).PosDef ∧
    (K⁻¹ • diagonal w - diagonal (fun i => w i / (K * M i))).PosSemidef := by
  have hKM : ∀ i, 0 < K * M i := fun i => mul_pos hK (lt_of_lt_of_le one_pos (hM i))
  refine ⟨PosDef.diagonal (fun i => div_pos (hw i) (hKM i)), ?_⟩
  have e : K⁻¹ • diagonal w - diagonal (fun i => w i / (K * M i))
      = diagonal (fun i => K⁻¹ * w i - w i / (K * M i)) := by
    ext i j
    by_cases h : i = j
    · subst h; simp
    · simp [h]
  rw [e]
  refine PosSemidef.diagonal (fun i => ?_)
  show 0 ≤ K⁻¹ * w i - w i / (K * M i)
  have : w i / (K * M i) ≤ K⁻¹ * w i := by
    rw [div_le_iff₀ (hKM i)]
    have e2 : K⁻¹ * w i * (K * M i) = w i * M i := by field_simp
    rw [e2]
    nlinarith [hw i, hM i]
  linarith

/-! ## T-e: the Jeans floor (H2N3 S5) -/

/-- T-e (scalar): a >= -K l, l <= rho b, b > 0, K >= 0  ==>  a / b >= -K rho. -/
theorem Te_scalar (a b l K rho : ℝ) (hK : 0 ≤ K) (hb : 0 < b) (hl : l ≤ rho * b) (ha : -K * l ≤ a) :
    -K * rho ≤ a / b := by
  rw [le_div_iff₀ hb]
  nlinarith [mul_le_mul_of_nonneg_left hl hK]

/-- T-e (matrix): A, L positive definite, A <= rho L (rho > 0); for x != 0 with x^T V9 x >= -K x^T L^-1 x,
the Rayleigh quotient omega^2 = (x^T V9 x) / (x^T A^-1 x) is >= -K rho. -/
theorem Te_jeans {n : Type*} [Fintype n] [DecidableEq n] (K rho : ℝ) (hK : 0 ≤ K) (hrho : 0 < rho)
    (A L V9 : Matrix n n ℝ) (hA : A.PosDef) (hL : L.PosDef) (hAL : (rho • L - A).PosSemidef)
    (x : n → ℝ) (hx : x ≠ 0) (hV9 : -K * (x ⬝ᵥ (L⁻¹ *ᵥ x)) ≤ x ⬝ᵥ (V9 *ᵥ x)) :
    -K * rho ≤ (x ⬝ᵥ (V9 *ᵥ x)) / (x ⬝ᵥ (A⁻¹ *ᵥ x)) := by
  have hrL : (rho • L).PosDef := hL.smul hrho
  have hinv := Tc_inv_antitone hA hrL hAL
  have hLd : IsUnit L.det := (Matrix.isUnit_iff_isUnit_det _).mp hL.isUnit
  rw [inv_smul_mat L hLd rho hrho.ne'] at hinv
  have h0 := hinv.dotProduct_mulVec_nonneg x
  rw [star_trivial, Matrix.sub_mulVec, dotProduct_sub, Matrix.smul_mulVec, dotProduct_smul,
    smul_eq_mul] at h0
  have hb : 0 < x ⬝ᵥ (A⁻¹ *ᵥ x) := by
    have := hA.inv.dotProduct_mulVec_pos hx
    rwa [star_trivial] at this
  refine Te_scalar _ _ (x ⬝ᵥ (L⁻¹ *ᵥ x)) K rho hK hb ?_ hV9
  have : rho * (rho⁻¹ * (x ⬝ᵥ (L⁻¹ *ᵥ x))) = x ⬝ᵥ (L⁻¹ *ᵥ x) := by field_simp
  nlinarith

/-! ## Compiled counter-instances (twins) -/

/-- Twin for T-a (|Y| < 1 dropped): Y = 2 gives M_T = 1/(1 - 2) = -1 < 1. -/
theorem Ta_twin : ¬ (1 ≤ 1 / (1 - |(2 : ℝ)|)) := by
  norm_num [abs_of_pos]

/-- Twin for T-c / T-d (H <= K instead of H >= K): one cell, one face, D = F = 1, K = 1, H = K/2 so Ai = 2.
Then A = 2, L = 1: the reversed hypothesis Ai >= K^-1 F holds, the frozen one fails, and A^-1 - K L^-1 = -1/2
is not PSD. The same instance (A = 2, B = 1) is the T-c twin: B - A is not PSD, A - B is, and A^-1 - B^-1 is not PSD. -/
theorem Td_twin :
    ((2 : ℝ) • (1 : Matrix (Fin 1) (Fin 1) ℝ) - (1 : ℝ)⁻¹ • (1 : Matrix (Fin 1) (Fin 1) ℝ)).PosSemidef ∧
    ¬ ((1 : ℝ)⁻¹ • (1 : Matrix (Fin 1) (Fin 1) ℝ) - (2 : ℝ) • (1 : Matrix (Fin 1) (Fin 1) ℝ)).PosSemidef ∧
    ¬ (((1 : Matrix (Fin 1) (Fin 1) ℝ)ᴴ * ((2 : ℝ) • 1) * 1)⁻¹
        - (1 : ℝ) • ((1 : Matrix (Fin 1) (Fin 1) ℝ)ᴴ * 1 * 1)⁻¹).PosSemidef := by
  have hinv : ((2 : ℝ) • (1 : Matrix (Fin 1) (Fin 1) ℝ))⁻¹ = (2 : ℝ)⁻¹ • 1 := by
    rw [inv_smul_mat 1 (by simp) 2 (by norm_num), inv_one]
  refine ⟨?_, ?_, ?_⟩
  · have e : (2 : ℝ) • (1 : Matrix (Fin 1) (Fin 1) ℝ) - (1 : ℝ)⁻¹ • 1 = diagonal (fun _ => (1 : ℝ)) := by
      ext i j; fin_cases i; fin_cases j; norm_num
    rw [e]; exact PosSemidef.diagonal (fun _ => by norm_num)
  · intro h
    have := h.diag_nonneg (i := 0)
    norm_num at this
  · intro h
    have := h.diag_nonneg (i := 0)
    simp only [conjTranspose_one, Matrix.one_mul, Matrix.mul_one, inv_one] at this
    rw [hinv] at this
    norm_num at this

end H2N4

#print axioms H2N4.Ta_MT
#print axioms H2N4.Ta_ML
#print axioms H2N4.Ta_H
#print axioms H2N4.Ta_rotated
#print axioms H2N4.Tb_congr
#print axioms H2N4.Tb_H
#print axioms H2N4.Tc_inv_antitone
#print axioms H2N4.Tc_mathlib_complex
#print axioms H2N4.Td_assembly
#print axioms H2N4.Td_scaled
#print axioms H2N4.Td_floor
#print axioms H2N4.Td_diag_instance
#print axioms H2N4.Te_scalar
#print axioms H2N4.Te_jeans
#print axioms H2N4.Ta_twin
#print axioms H2N4.Td_twin
