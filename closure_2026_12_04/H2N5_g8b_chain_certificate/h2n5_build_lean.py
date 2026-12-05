#!/usr/bin/env python3
"""Build H2N5.lean: pinned H2N4 / H2N2 declarations copied verbatim (from 5c27df068b) + this lane's chain theorems.

Run: python3 -I -B h2n5_build_lean.py  (writes H2N5.lean next to this file).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from h2n5_sources import pinned, block, H2N4_PATH, H2N2_PATH, H2N4_DECLS, H2N2_DECLS, HERE

HEADER = r"""import Mathlib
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
"""

OWN = r"""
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
    (hT0 : 0 ≤ (T : W →L[ℂ] W)) (hTK : (T : W →L[ℂ] W) ≤ (K⁻¹ : ℂ) • (1 : W →L[ℂ] W)) :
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
"""


def build():
    t4 = pinned(H2N4_PATH).decode()
    t2 = pinned(H2N2_PATH).decode()
    parts = [HEADER, "namespace H2N4\n\nopen Matrix\n"]
    for n in H2N4_DECLS:
        parts.append(block(t4, n) + "\n")
    parts.append("end H2N4\n\nnamespace H2N2\n\nopen Finset\n")
    for n in H2N2_DECLS:
        parts.append(block(t2, n) + "\n")
    parts.append("end H2N2\n")
    parts.append(OWN)
    return "\n".join(parts)


if __name__ == "__main__":
    out = os.path.join(HERE, "H2N5.lean")
    open(out, "w").write(build())
    print("wrote", out)
