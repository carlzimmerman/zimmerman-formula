import Mathlib
/-!
H2N5 (criteria FROZEN_CRITERIA.md, bc824056cc): the chain certificate of gate sub-row G8b (H2) of form B.

Sections:
  1. `namespace H2N4`: declarations copied verbatim from H2N4.lean at origin/main 5c27df068b (byte-checked by
     h2n5_audit.py): Ta_MT, Ta_ML, Tb_congr, inv_smul_mat, Tc_inv_antitone, Td_assembly, Td_floor, Td_diag_instance.
  2. `namespace H2N2`: T1_plain, T2_weighted copied verbatim from H2N2.lean at 5c27df068b (byte-checked).
  3. `namespace H2N5`, DISCRETISED chain:
     C1_chain: D injective, F, Ai positive definite, K^-1 F - Ai PSD (the discrete H >= K), G = diag(g), g_i >= c0 > 0,
       V = S^T (A^-1 - K L^-1) S + G, A = D^T Ai D, L = D^T F D ==> V - G PSD; u.G u <= u.V u (H2N2 T2);
       c0 |u|^2 <= u.V u (H2N2 T1); u.V u > 0 for u != 0. H2N2's hypothesis hQ : 0 <= Q is DISCHARGED by H2N4's
       Td_assembly, not assumed.
     C2_chain_from_Y: the same from |Y_f| < 1 on every row, Ai = diag(w_f / (K M_f)), F = diag(w_f), M_f = M_L or M_T.
     code_weight_L / code_weight_T: w / (K M_L) = w (1 - |Y|)^2 / K and w / (K M_T) = w (1 - |Y|) / K (the code's form).
     These are statements about the discretised operators (finite real matrices), not about the continuum operators.
  4. `namespace H2N5`, bounded-operator (continuum-level) step, complex Hilbert spaces E (L2) and W (form domain):
     Cont_weak: v = T^-1 J* u solves <T v, w>_W = <u, J w>_E for all w, and J* u solves <J* u, w>_W = <u, J w>_E
       (the weak formulations of A_H v = u and L v = u when W carries the L-form inner product).
     Cont_inverse_step: T a unit, 0 <= T <= K^-1 (the form inequality A_H <= L/K with equal form domains, as a bounded
       operator on W) ==> K (J J*) <= J T^-1 J*  (K L^-1 <= A_H^-1 under the identifications), via Mathlib's
       CStarAlgebra.ringInverse_le_ringInverse.
     Cont_chain: with G >= c0: G <= V and c0 <= V for V = J T^-1 J* - K J J* + G.
     NOT proved here (named hypotheses / identifications, see RESULT.md): that W is the Sobolev form domain of L on the
     graded domain with the Dirichlet outer face and J the inclusion; that the physical A_H^-1 and L^-1 equal
     J T^-1 J* and J J* (representation theorem); that pointwise H >= K and |Y| <= Ymax < 1 integrate to
     0 <= T <= K^-1 with T invertible.
No `sorry`, no `axiom`.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
-/

namespace H2N4

open Matrix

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

end H2N4

namespace H2N2

open Finset

/-- T1: the pointwise / finite-sum integrand of the gradient form is bounded below by c times the plain square. -/
theorem T1_plain {ι : Type*} (s : Finset ι) (m Q c : ℝ) (G u : ι → ℝ)
    (hm : 0 ≤ m) (hQ : 0 ≤ Q) (hG : ∀ i ∈ s, c ≤ G i) :
    c * ∑ i ∈ s, u i ^ 2 ≤ m * Q + ∑ i ∈ s, G i * u i ^ 2 := by
  have h1 : c * ∑ i ∈ s, u i ^ 2 = ∑ i ∈ s, c * u i ^ 2 := by rw [Finset.mul_sum]
  have h2 : ∑ i ∈ s, c * u i ^ 2 ≤ ∑ i ∈ s, G i * u i ^ 2 :=
    Finset.sum_le_sum (fun i hi => mul_le_mul_of_nonneg_right (hG i hi) (sq_nonneg (u i)))
  have h3 : 0 ≤ m * Q := mul_nonneg hm hQ
  linarith

/-- T2: in the Theta-weighted norm sum G_i u_i^2 the constant is exactly 1. -/
theorem T2_weighted {ι : Type*} (s : Finset ι) (m Q : ℝ) (G u : ι → ℝ)
    (hm : 0 ≤ m) (hQ : 0 ≤ Q) :
    1 * ∑ i ∈ s, G i * u i ^ 2 ≤ m * Q + ∑ i ∈ s, G i * u i ^ 2 := by
  have h3 : 0 ≤ m * Q := mul_nonneg hm hQ
  linarith

end H2N2


namespace H2N5

open Matrix

/-! ## C1, C2: the discretised chain H2N4 -> H2N2 -/

/-- The code's operator: V = S^T (A^-1 - K L^-1) S + diag(g), A = D^T Ai D, L = D^T F D. -/
noncomputable def Vop {f c : Type*} [Fintype f] [Fintype c] [DecidableEq c] (K : ℝ) (D : Matrix f c ℝ)
    (F Ai : Matrix f f ℝ) (S : Matrix c c ℝ) (g : c → ℝ) : Matrix c c ℝ :=
  Sᴴ * ((Dᴴ * Ai * D)⁻¹ - K • (Dᴴ * F * D)⁻¹) * S + diagonal g

/-- C1 (discretised chain). H2N2's `hQ : 0 ≤ Q` is obtained from H2N4's `Td_assembly`. -/
theorem C1_chain {f c : Type*} [Fintype f] [Fintype c] [DecidableEq f] [DecidableEq c]
    (K : ℝ) (hK : 0 < K) (D : Matrix f c ℝ) (hD : Function.Injective D.mulVec)
    (F Ai : Matrix f f ℝ) (hF : F.PosDef) (hAi : Ai.PosDef) (hAiF : (K⁻¹ • F - Ai).PosSemidef)
    (S : Matrix c c ℝ) (g : c → ℝ) (c0 : ℝ) (hc0 : 0 < c0) (hg : ∀ i, c0 ≤ g i) :
    (Vop K D F Ai S g - diagonal g).PosSemidef ∧
    (∀ u : c → ℝ, 1 * ∑ i, g i * u i ^ 2 ≤ u ⬝ᵥ (Vop K D F Ai S g *ᵥ u)) ∧
    (∀ u : c → ℝ, c0 * ∑ i, u i ^ 2 ≤ u ⬝ᵥ (Vop K D F Ai S g *ᵥ u)) ∧
    (∀ u : c → ℝ, u ≠ 0 → 0 < u ⬝ᵥ (Vop K D F Ai S g *ᵥ u)) := by
  have hX := (H2N4.Td_assembly K hK D hD F Ai hF hAi hAiF 0 PosSemidef.zero).1
  have hSX := hX.conjTranspose_mul_mul_same S
  have hQ : ∀ u : c → ℝ, 0 ≤ u ⬝ᵥ ((Sᴴ * ((Dᴴ * Ai * D)⁻¹ - K • (Dᴴ * F * D)⁻¹) * S) *ᵥ u) := by
    intro u
    have h0 := hSX.dotProduct_mulVec_nonneg u
    rwa [star_trivial] at h0
  have hsplit : ∀ u : c → ℝ, u ⬝ᵥ (Vop K D F Ai S g *ᵥ u)
      = 1 * (u ⬝ᵥ ((Sᴴ * ((Dᴴ * Ai * D)⁻¹ - K • (Dᴴ * F * D)⁻¹) * S) *ᵥ u)) + ∑ i, g i * u i ^ 2 := by
    intro u
    unfold Vop
    rw [Matrix.add_mulVec, dotProduct_add, one_mul]
    congr 1
    simp only [dotProduct, mulVec_diagonal]
    exact Finset.sum_congr rfl (fun i _ => by ring)
  have hT1 : ∀ u : c → ℝ, c0 * ∑ i, u i ^ 2 ≤ u ⬝ᵥ (Vop K D F Ai S g *ᵥ u) := by
    intro u
    rw [hsplit u]
    exact H2N2.T1_plain Finset.univ 1 _ c0 g u zero_le_one (hQ u) (fun i _ => hg i)
  refine ⟨?_, fun u => ?_, hT1, fun u hu => ?_⟩
  · have e : Vop K D F Ai S g - diagonal g = Sᴴ * ((Dᴴ * Ai * D)⁻¹ - K • (Dᴴ * F * D)⁻¹) * S := by
      unfold Vop; abel
    rw [e]; exact hSX
  · rw [hsplit u]
    exact H2N2.T2_weighted Finset.univ 1 _ g u zero_le_one (hQ u)
  · obtain ⟨i, hi⟩ := Function.ne_iff.mp hu
    have hi2 : 0 < u i ^ 2 := lt_of_le_of_ne (sq_nonneg _) (Ne.symm (pow_ne_zero 2 hi))
    have hs : u i ^ 2 ≤ ∑ j, u j ^ 2 :=
      Finset.single_le_sum (f := fun j => u j ^ 2) (fun j _ => sq_nonneg (u j)) (Finset.mem_univ i)
    have hpos : 0 < c0 * ∑ j, u j ^ 2 := mul_pos hc0 (lt_of_lt_of_le hi2 hs)
    exact lt_of_lt_of_le hpos (hT1 u)

/-- Per-row stiffness factor: M_L = 1/(1 - |Y|)^2 on radial faces, M_T = 1/(1 - |Y|) on angular rows. -/
noncomputable def Mrow {f : Type*} (Y : f → ℝ) (radial : f → Bool) : f → ℝ :=
  fun i => if radial i then 1 / (1 - |Y i|) ^ 2 else 1 / (1 - |Y i|)

/-- C2: the chain from |Y_f| < 1 on every row (T-a -> T-d diagonal instance -> C1). -/
theorem C2_chain_from_Y {f c : Type*} [Fintype f] [Fintype c] [DecidableEq f] [DecidableEq c]
    (K : ℝ) (hK : 0 < K) (D : Matrix f c ℝ) (hD : Function.Injective D.mulVec)
    (w Y : f → ℝ) (radial : f → Bool) (hw : ∀ i, 0 < w i) (hY : ∀ i, |Y i| < 1)
    (S : Matrix c c ℝ) (g : c → ℝ) (c0 : ℝ) (hc0 : 0 < c0) (hg : ∀ i, c0 ≤ g i) :
    (Vop K D (diagonal w) (diagonal (fun i => w i / (K * Mrow Y radial i))) S g - diagonal g).PosSemidef ∧
    (∀ u : c → ℝ, 1 * ∑ i, g i * u i ^ 2 ≤
      u ⬝ᵥ (Vop K D (diagonal w) (diagonal (fun i => w i / (K * Mrow Y radial i))) S g *ᵥ u)) ∧
    (∀ u : c → ℝ, c0 * ∑ i, u i ^ 2 ≤
      u ⬝ᵥ (Vop K D (diagonal w) (diagonal (fun i => w i / (K * Mrow Y radial i))) S g *ᵥ u)) ∧
    (∀ u : c → ℝ, u ≠ 0 → 0 <
      u ⬝ᵥ (Vop K D (diagonal w) (diagonal (fun i => w i / (K * Mrow Y radial i))) S g *ᵥ u)) := by
  have hM : ∀ i, 1 ≤ Mrow Y radial i := by
    intro i
    unfold Mrow
    split
    · exact H2N4.Ta_ML (Y i) (hY i)
    · exact H2N4.Ta_MT (Y i) (hY i)
  obtain ⟨hAi, hAiF⟩ := H2N4.Td_diag_instance K hK w (Mrow Y radial) hw hM
  exact C1_chain K hK D hD (diagonal w) _ (PosDef.diagonal hw) hAi hAiF S g c0 hc0 hg

/-- The radial face weight in the code's form: w / (K M_L) = w (1 - |Y|)^2 / K. -/
theorem code_weight_L (w K Y : ℝ) (hK : 0 < K) (hY : |Y| < 1) :
    w / (K * (1 / (1 - |Y|) ^ 2)) = w * (1 - |Y|) ^ 2 / K := by
  have h0 : (1 - |Y|) ≠ 0 := by linarith
  field_simp

/-- The angular weight in the code's form: w / (K M_T) = w (1 - |Y|) / K. -/
theorem code_weight_T (w K Y : ℝ) (hK : 0 < K) (hY : |Y| < 1) :
    w / (K * (1 / (1 - |Y|))) = w * (1 - |Y|) / K := by
  have h0 : (1 - |Y|) ≠ 0 := by linarith
  field_simp

/-! ## Bounded-operator (continuum-level) step on Hilbert spaces -/

section Continuum

open ContinuousLinearMap

variable {E W : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
  [NormedAddCommGroup W] [InnerProductSpace ℂ W] [CompleteSpace W]

/-- Weak formulations: v = T⁻¹ J† u solves <T v, w>_W = <u, J w>_E for every w; J† u solves <J† u, w>_W = <u, J w>_E. -/
theorem Cont_weak (J : W →L[ℂ] E) (T : (W →L[ℂ] W)ˣ) (u : E) (w : W) :
    inner ℂ ((T : W →L[ℂ] W) ((↑T⁻¹ : W →L[ℂ] W) (adjoint J u))) w = inner ℂ u (J w) ∧
    inner ℂ (adjoint J u) w = inner ℂ u (J w) := by
  have e : (T : W →L[ℂ] W) ((↑T⁻¹ : W →L[ℂ] W) (adjoint J u)) = adjoint J u := by
    change ((T : W →L[ℂ] W) * (↑T⁻¹ : W →L[ℂ] W)) (adjoint J u) = adjoint J u
    rw [Units.mul_inv]
    rfl
  rw [e]
  exact ⟨adjoint_inner_left J w u, adjoint_inner_left J w u⟩

/-- Cont_inverse_step: 0 <= T <= K⁻¹ with T invertible on W gives K (J J†) <= J T⁻¹ J† on E (Loewner order). -/
theorem Cont_inverse_step (K : ℝ) (hK : 0 < K) (J : W →L[ℂ] E) (T : (W →L[ℂ] W)ˣ)
    (hT0 : 0 ≤ (T : W →L[ℂ] W)) (hTK : (K⁻¹ : ℂ) • (1 : W →L[ℂ] W) ≤ (T : W →L[ℂ] W)) :
    (K : ℂ) • (J ∘L adjoint J) ≤ J ∘L (↑T⁻¹ : W →L[ℂ] W) ∘L adjoint J := by
  have hK' : (K : ℂ) ≠ 0 := by exact_mod_cast hK.ne'
  let U : (W →L[ℂ] W)ˣ :=
    ⟨(K⁻¹ : ℂ) • (1 : W →L[ℂ] W), (K : ℂ) • (1 : W →L[ℂ] W),
      by rw [smul_mul_smul_comm, inv_mul_cancel₀ hK', one_mul, one_smul],
      by rw [smul_mul_smul_comm, mul_inv_cancel₀ hK', one_mul, one_smul]⟩
  have hpos : IsStrictlyPositive (T : W →L[ℂ] W) := (Units.isUnit T).isStrictlyPositive hT0
  have hTU : (T : W →L[ℂ] W) ≤ (U : W →L[ℂ] W) := hTK
  have h := CStarAlgebra.ringInverse_le_ringInverse hTU hpos
  rw [Ring.inverse_unit, Ring.inverse_unit] at h
  have hUi : ((U⁻¹ : (W →L[ℂ] W)ˣ) : W →L[ℂ] W) = (K : ℂ) • (1 : W →L[ℂ] W) := rfl
  rw [hUi, le_def] at h
  have hc := h.conj_adjoint J
  rw [le_def]
  have e : J ∘L ((↑T⁻¹ : W →L[ℂ] W) - (K : ℂ) • (1 : W →L[ℂ] W)) ∘L adjoint J
      = J ∘L (↑T⁻¹ : W →L[ℂ] W) ∘L adjoint J - (K : ℂ) • (J ∘L adjoint J) := by
    ext x
    simp
  rwa [e] at hc

/-- Cont_chain: with c0 <= G, the operator V = J T⁻¹ J† - K J J† + G satisfies G <= V and c0 <= V. -/
theorem Cont_chain (K c0 : ℝ) (hK : 0 < K) (J : W →L[ℂ] E) (T : (W →L[ℂ] W)ˣ)
    (hT0 : 0 ≤ (T : W →L[ℂ] W)) (hTK : (T : W →L[ℂ] W) ≤ (K⁻¹ : ℂ) • (1 : W →L[ℂ] W))
    (G : E →L[ℂ] E) (hG : (c0 : ℂ) • (1 : E →L[ℂ] E) ≤ G) :
    G ≤ J ∘L (↑T⁻¹ : W →L[ℂ] W) ∘L adjoint J - (K : ℂ) • (J ∘L adjoint J) + G ∧
    (c0 : ℂ) • (1 : E →L[ℂ] E) ≤ J ∘L (↑T⁻¹ : W →L[ℂ] W) ∘L adjoint J - (K : ℂ) • (J ∘L adjoint J) + G := by
  have h := Cont_inverse_step K hK J T hT0 hTK
  rw [le_def] at h hG
  refine ⟨?_, ?_⟩
  · rw [le_def]
    have e : J ∘L (↑T⁻¹ : W →L[ℂ] W) ∘L adjoint J - (K : ℂ) • (J ∘L adjoint J) + G - G
        = J ∘L (↑T⁻¹ : W →L[ℂ] W) ∘L adjoint J - (K : ℂ) • (J ∘L adjoint J) := by abel
    rw [e]; exact h
  · rw [le_def]
    have e : J ∘L (↑T⁻¹ : W →L[ℂ] W) ∘L adjoint J - (K : ℂ) • (J ∘L adjoint J) + G - (c0 : ℂ) • (1 : E →L[ℂ] E)
        = (J ∘L (↑T⁻¹ : W →L[ℂ] W) ∘L adjoint J - (K : ℂ) • (J ∘L adjoint J))
          + (G - (c0 : ℂ) • (1 : E →L[ℂ] E)) := by abel
    rw [e]; exact h.add hG

end Continuum

end H2N5

#print axioms H2N5.C1_chain
#print axioms H2N5.C2_chain_from_Y
#print axioms H2N5.code_weight_L
#print axioms H2N5.code_weight_T
#print axioms H2N5.Cont_weak
#print axioms H2N5.Cont_inverse_step
#print axioms H2N5.Cont_chain
