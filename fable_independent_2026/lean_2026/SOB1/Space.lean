import SOB1.Box

/-!
# SOB1.Space — H^1_0(Q) by sine series; Poincare (T5) and Rellich (T6) for the realised embedding

V := l^2(Mode) in gradient coordinates. `Grad a = sum_k a_k e_k` (a linear isometry V -> L^2(Q; R^d)) and
`U a = sum_k (a_k / sqrt(lambda_k)) phi_k` (V -> L^2(Q)). Every element is the H^1-limit of sine polynomials, which
are smooth and vanish on the faces (T4, `Grad_hasSum`, `U_hasSum`, with T3). This is H^1_0(Q) defined as the
closure of the Dirichlet sine polynomials in the Dirichlet norm; no other Sobolev space is used.
-/

open MeasureTheory Real Set

namespace SOB1

namespace Box

variable {n : ℕ} (B : Box n)

/-- V = H^1_0(Q) in gradient coordinates -/
abbrev V (n : ℕ) := L2 (Mode n)
/-- L^2(Q) -/
noncomputable abbrev L2Q := Lp ℝ 2 B.μ
/-- L^2(Q; R^d) -/
noncomputable abbrev Y := Lp (Vec n) 2 B.μ

/-- Grad : V -> L^2(Q; R^d), a linear isometry -/
noncomputable def GradI : V n →ₗᵢ[ℝ] B.Y := B.grad_orthonormal.orthogonalFamily.linearIsometry

/-- Grad as a continuous linear map -/
noncomputable def Grad : V n →L[ℝ] B.Y := B.GradI.toContinuousLinearMap

/-- the sine-series map l^2 -> L^2(Q) -/
noncomputable def PhiI : V n →ₗᵢ[ℝ] B.L2Q := B.phi_orthonormal.orthogonalFamily.linearIsometry

/-- U = (sine series) o J : V -> L^2(Q), a |-> sum_k (a_k / sqrt(lambda_k)) phi_k -/
noncomputable def U : V n →L[ℝ] B.L2Q := B.PhiI.toContinuousLinearMap.comp B.W.J

theorem Grad_norm (a : V n) : ‖B.Grad a‖ = ‖a‖ := B.GradI.norm_map a

theorem Grad_injective : Function.Injective B.Grad := B.GradI.injective

/-- T4: Grad a = sum_k a_k e_k (convergent in L^2(Q; R^d)) -/
theorem Grad_hasSum (a : V n) : HasSum (fun k => a k • B.gradL k) (B.Grad a) := by
  have h := B.grad_orthonormal.orthogonalFamily.hasSum_linearIsometry a
  exact h

/-- T4: U a = sum_k (a_k / sqrt(lambda_k)) phi_k (convergent in L^2(Q)) -/
theorem U_hasSum (a : V n) : HasSum (fun k => (a k / sqrt (B.lam k)) • B.phiL k) (B.U a) := by
  have h := B.phi_orthonormal.orthogonalFamily.hasSum_linearIsometry (B.W.J a)
  have e : ∀ k, (B.W.J a) k = a k / sqrt (B.lam k) := fun k => by
    show B.W.m k * a k = _
    unfold Weights.m; simp [W]; ring
  have h' : HasSum (fun k => (B.W.J a) k • B.phiL k) (B.U a) := h
  simpa only [e] using h'

theorem U_norm (a : V n) : ‖B.U a‖ = ‖B.W.J a‖ := B.PhiI.norm_map _

/-- T5 POINCARE: ||u||^2_{L^2(Q)} <= lambda_min^-1 ||grad u||^2_{L^2(Q)} for every u in H^1_0(Q) -/
theorem poincare (a : V n) : ‖B.U a‖ ^ 2 ≤ B.lmin⁻¹ * ‖B.Grad a‖ ^ 2 := by
  rw [B.U_norm, B.Grad_norm]
  exact poincare_l2 B.W a

/-- T6 RELLICH: the embedding H^1_0(Q) -> L^2(Q) is a compact operator -/
theorem rellich : IsCompactOperator B.U := by
  have h := (rellich_l2 B.W B.lam_sublevel_finite).clm_comp B.PhiI.toContinuousLinearMap
  exact h

end Box

end SOB1
