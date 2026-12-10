import SOB1.Functional
import ELV1.Domain3

/-!
# SOB1.Link — T10: the box minimiser and ELV1's weak / strong forms

With c = a0^2/(8 pi G), D(w) = (1/(4 pi G)) mu(|w|/a0) w, so T9 is ELV1's weak form tested on z in H^1_0(Q).
`TestMemH10 B` (the single named lemma `test_mem_H10`): every ELV1 test function eta (C^1, compact support in Q)
lies in H^1_0(Q) as defined here (U b = eta and Grad b = grad eta a.e.). It is the completeness of the Dirichlet
sine system on Q; NOT proved in SOB1.
* `aqual_stationary_ELV1`: if the minimiser has a C^1 representative phi (Grad a = grad phi a.e., g = 0) and
  `TestMemH10 B`, then phi is stationary for ELV1's form B functional on Q (`ELV1.D3.StationaryU`).
* `aqual_strong_ELV1`: if moreover phi is C^2, div(mu(|grad phi|/a0) grad phi) = 4 pi G rho at every point of Q
  (ELV1's `formB_stationaryU_iff`).
-/

open MeasureTheory Real Set Filter

namespace SOB1

namespace Box

variable {n : ℕ} (B : Box n)

/-- the classical gradient as an R^d-valued field -/
noncomputable def gradVec (φ : Pt n → ℝ) (x : Pt n) : Vec n := WithLp.toLp 2 fun i => ELV1.D3.pdi φ i x

/-- the named residual `test_mem_H10`: ELV1's test functions lie in H^1_0(Q) (sine-system completeness) -/
def TestMemH10 : Prop :=
  ∀ η, ELV1.D3.IsTestU B.Q η → ∃ b : V n,
    (B.U b : Pt n → ℝ) =ᵐ[B.μ] η ∧ (B.Grad b : Pt n → Vec n) =ᵐ[B.μ] gradVec η

/-- form B's coefficients from G and a0 -/
noncomputable def formBCoef {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) : Coef where
  c := a0 ^ 2 / (8 * π * G)
  a0 := a0
  c_pos := by have := Real.pi_pos; positivity
  a0_pos := ha

theorem Q_open : IsOpen B.Q := isOpen_set_pi finite_univ fun _ _ => isOpen_Ioo

theorem Q_bounded : Bornology.IsBounded B.Q := B.Qc_compact.isBounded.subset B.Q_sub

theorem norm_gradVec (φ : Pt n → ℝ) (x : Pt n) : ‖gradVec φ x‖ = Real.sqrt (ELV1.D3.gsq φ x) := by
  unfold gradVec ELV1.D3.gsq
  rw [EuclideanSpace.norm_eq]
  congr 1
  refine Finset.sum_congr rfl fun i _ => ?_
  simp [Real.norm_eq_abs, sq_abs]

/-- the pointwise identity <D(grad phi), grad eta> = ELV1's flux integrand -/
theorem Df_gradVec {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) (φ η : Pt n → ℝ) (x : Pt n) :
    inner ℝ ((formBCoef hG ha).Df (gradVec φ x)) (gradVec η x)
      = ∑ i, 1 / (4 * π * G) * (DRV1.muB (Real.sqrt (ELV1.D3.gsq φ x) / a0) * ELV1.D3.pdi φ i x)
          * ELV1.D3.pdi η i x := by
  unfold Coef.Df
  rw [inner_smul_left, (formBCoef hG ha).norm_scale, norm_gradVec, PiLp.inner_apply, Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  simp only [gradVec, PiLp.toLp_apply, inner_real, RCLike.conj_to_real, formBCoef]
  have := Real.pi_pos
  field_simp
  ring

/-- T10: the box minimiser, if C^1 and if `test_mem_H10` holds, is ELV1-stationary on Q -/
theorem aqual_stationary_ELV1 {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {ρ φ : Pt n → ℝ} (hρ : Continuous ρ)
    (hT : B.TestMemH10) {a : V n}
    (hmin : ∀ b, B.Saq (formBCoef hG ha) 0 ((B.memLp_of_continuous hρ 2).toLp ρ) a
      ≤ B.Saq (formBCoef hG ha) 0 ((B.memLp_of_continuous hρ 2).toLp ρ) b)
    (hφ : ContDiff ℝ 1 φ) (hrep : (B.Grad a : Pt n → Vec n) =ᵐ[B.μ] gradVec φ) :
    ELV1.D3.StationaryU (fun s => a0 ^ 2 / (8 * π * G) * DRV1.F (s / a0 ^ 2)) ρ B.Q φ := by
  rw [ELV1.D3.formB_weakU_iff hG ha B.Q_open B.Q_bounded hφ hρ.continuousOn]
  intro η hη
  obtain ⟨b, hUb, hGb⟩ := hT η hη
  set ρL := (B.memLp_of_continuous hρ 2).toLp ρ
  have hEL := B.aqual_weak_EL (formBCoef hG ha) 0 ρL hmin b
  rw [add_zero] at hEL
  have hρL : (ρL : Pt n → ℝ) =ᵐ[B.μ] ρ := MemLp.coeFn_toLp _
  -- the flux part
  have h1 : ∫ x, inner ℝ ((formBCoef hG ha).Df ((B.Grad a) x)) ((B.Grad b) x) ∂B.μ
      = ∫ x, ∑ i, 1 / (4 * π * G) * (DRV1.muB (Real.sqrt (ELV1.D3.gsq φ x) / a0) * ELV1.D3.pdi φ i x)
          * ELV1.D3.pdi η i x ∂B.μ := by
    refine integral_congr_ae ?_
    filter_upwards [hrep, hGb] with x h1 h2
    rw [h1, h2, Df_gradVec]
  -- the source part
  have h2 : inner ℝ ρL (B.U b) = ∫ x, ρ x * η x ∂B.μ := by
    rw [L2.inner_def]
    refine integral_congr_ae ?_
    filter_upwards [hρL, hUb] with x h1 h2
    rw [h1, h2, inner_real]
  have hint1 : Integrable (fun x => ∑ i, 1 / (4 * π * G) *
      (DRV1.muB (Real.sqrt (ELV1.D3.gsq φ x) / a0) * ELV1.D3.pdi φ i x) * ELV1.D3.pdi η i x) B.μ := by
    refine (L2.integrable_inner (𝕜 := ℝ) (B.Dfield (formBCoef hG ha) (B.Grad a)) (B.Grad b)).congr ?_
    filter_upwards [B.Dfield_ae (formBCoef hG ha) (B.Grad a), hrep, hGb] with x h0 h1 h2
    rw [h0, h1, h2, Df_gradVec]
  have hint2 : Integrable (fun x => ρ x * η x) B.μ :=
    B.integrable_of_continuous (hρ.mul hη.1.continuous)
  change ∫ x, (∑ i, 1 / (4 * π * G) * (DRV1.muB (Real.sqrt (ELV1.D3.gsq φ x) / a0) * ELV1.D3.pdi φ i x)
    * ELV1.D3.pdi η i x + ρ x * η x) ∂B.μ = 0
  rw [integral_add hint1 hint2, ← h1, ← h2]
  exact hEL

/-- T10 (strong form): with phi C^2, the field equation holds at every point of the open box -/
theorem aqual_strong_ELV1 {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {ρ φ : Pt n → ℝ} (hρ : Continuous ρ)
    (hT : B.TestMemH10) {a : V n}
    (hmin : ∀ b, B.Saq (formBCoef hG ha) 0 ((B.memLp_of_continuous hρ 2).toLp ρ) a
      ≤ B.Saq (formBCoef hG ha) 0 ((B.memLp_of_continuous hρ 2).toLp ρ) b)
    (hφ : ContDiff ℝ 2 φ) (hrep : (B.Grad a : Pt n → Vec n) =ᵐ[B.μ] gradVec φ) :
    ∀ x ∈ B.Q, ELV1.D3.divV (fun i y => DRV1.muB (Real.sqrt (ELV1.D3.gsq φ y) / a0) * ELV1.D3.pdi φ i y) x
      = 4 * π * G * ρ x :=
  (ELV1.D3.formB_stationaryU_iff hG ha B.Q_open B.Q_bounded hφ hρ.continuousOn).1
    (B.aqual_stationary_ELV1 hG ha hρ hT hmin (hφ.of_le (by norm_num)) hrep)

end Box

end SOB1
