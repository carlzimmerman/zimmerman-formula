import Mathlib
/-!
H2N4 MUTATE (criteria FROZEN_CRITERIA.md, 3ad30f265d). Every theorem below is a planted twin of a theorem in
`H2N4.lean`, with the SAME proof script and one hypothesis dropped or reversed. This file MUST FAIL to compile,
with an error in every mutated theorem.
  M_Tc_drop     T-c with A <= B dropped
  M_Tc_rev      T-c with A <= B reversed (B <= A)
  M_Td_rev      T-d with Ai <= K^-1 F (H >= K) reversed to Ai >= K^-1 F (H <= K)
  M_Ta_MT_drop  T-a (M_T >= 1) with |Y| < 1 dropped
  M_Ta_ML_drop  T-a (M_L >= 1) with |Y| < 1 dropped
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
-/

namespace H2N4M

open Matrix

theorem Tb_congr {m n : Type*} [Fintype m] [Fintype n] (P Q : Matrix m m ℝ) (D : Matrix m n ℝ)
    (h : (Q - P).PosSemidef) : (Dᴴ * Q * D - Dᴴ * P * D).PosSemidef := by
  have e : Dᴴ * Q * D - Dᴴ * P * D = Dᴴ * (Q - P) * D := by
    rw [Matrix.mul_sub, Matrix.sub_mul]
  rw [e]
  exact h.conjTranspose_mul_mul_same D

theorem inv_smul_mat {n : Type*} [Fintype n] [DecidableEq n] (A : Matrix n n ℝ) (hA : IsUnit A.det)
    (k : ℝ) (hk : k ≠ 0) : (k • A)⁻¹ = k⁻¹ • A⁻¹ := by
  apply Matrix.inv_eq_left_inv
  rw [Matrix.smul_mul, Matrix.mul_smul, smul_smul, nonsing_inv_mul A hA, inv_mul_cancel₀ hk, one_smul]

/-- Unmutated T-c (copied from H2N4.lean), used by M_Td_rev. -/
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

/-- M_Tc_drop: the hypothesis (B - A).PosSemidef is dropped; the proof script is unchanged. -/
theorem M_Tc_drop {n : Type*} [Fintype n] [DecidableEq n] {A B : Matrix n n ℝ}
    (hA : A.PosDef) (hB : B.PosDef) : (A⁻¹ - B⁻¹).PosSemidef := by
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

/-- M_Tc_rev: the hypothesis reversed to (A - B).PosSemidef; the proof script is unchanged. -/
theorem M_Tc_rev {n : Type*} [Fintype n] [DecidableEq n] {A B : Matrix n n ℝ}
    (hA : A.PosDef) (hB : B.PosDef) (hAB : (A - B).PosSemidef) : (A⁻¹ - B⁻¹).PosSemidef := by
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

/-- M_Td_rev: T-d with the discrete H >= K reversed (Ai - K^-1 F PSD, i.e. H <= K); proof script of the first
conjunct of Td_assembly unchanged. -/
theorem M_Td_rev {f c : Type*} [Fintype f] [Fintype c] [DecidableEq f] [DecidableEq c]
    (K : ℝ) (hK : 0 < K) (D : Matrix f c ℝ) (hD : Function.Injective D.mulVec)
    (F Ai : Matrix f f ℝ) (hF : F.PosDef) (hAi : Ai.PosDef) (hAiF : (Ai - K⁻¹ • F).PosSemidef)
    (G : Matrix c c ℝ) (hG : G.PosSemidef) :
    ((Dᴴ * Ai * D)⁻¹ - K • (Dᴴ * F * D)⁻¹).PosSemidef := by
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
  exact hinv

/-- M_Ta_MT_drop: |Y| < 1 dropped; proof script unchanged (the hypothesis name is gone). -/
theorem M_Ta_MT_drop (Y : ℝ) : 1 ≤ 1 / (1 - |Y|) := by
  have h0 : 0 < 1 - |Y| := by linarith
  rw [le_div_iff₀ h0]
  linarith [abs_nonneg Y]

/-- M_Ta_ML_drop: |Y| < 1 dropped; proof script unchanged. -/
theorem M_Ta_ML_drop (Y : ℝ) : 1 ≤ 1 / (1 - |Y|) ^ 2 := by
  have h0 : 0 < 1 - |Y| := by linarith
  have h1 : 1 - |Y| ≤ 1 := by linarith [abs_nonneg Y]
  have h2 : (1 - |Y|) ^ 2 ≤ 1 := by nlinarith
  rw [le_div_iff₀ (by positivity)]
  linarith

end H2N4M
