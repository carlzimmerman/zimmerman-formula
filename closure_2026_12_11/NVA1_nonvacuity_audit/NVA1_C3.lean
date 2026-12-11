import NVA1_C2
import SOB1.Lieberman
import SOB1.Exhaust
import SOB1.Forms
import SOB1.Torus

/-!
# NVA1 part C, file 3 — witnesses for SOB1 (S2b on boxes, R^3 uniqueness, S14b on T^3)

Lane NVA1 (closure_2026_12_11/NVA1_nonvacuity_audit/FROZEN_CRITERIA.md).
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Box: the unit cube of R^3 (`B1`, n = 2). Coefficients: form B's at G = a0 = 1 (`K1`). Non-zero data: the first
sine mode (rho = U(e_0), rho = phi_0). A cut-off family `F1 : CutFam B1` is BUILT here (the record has no model of
the structure): the smooth bump of file 2, margin h0 = 1/16, W = the open cube.
-/

open MeasureTheory Real Set Filter Topology

namespace NVA1.C

open SOB1 SOB1.Box

/-- the unit cube -/
def B1 : SOB1.Box 2 := ⟨fun _ => 1, fun _ => one_pos⟩

/-- form B's coefficients at G = a0 = 1 -/
noncomputable def K1 : SOB1.Coef := formBCoef (G := 1) (a0 := 1) one_pos one_pos

/-- the first unit vector of H^1_0 -/
noncomputable def e0v : V 2 := unitv 0

theorem U_e0v_ne : B1.U e0v ≠ 0 := by
  intro h
  have h1 := B1.U_unitv 0
  rw [show unitv (0 : Mode 2) = e0v from rfl, h] at h1
  have hn := congrArg norm h1
  rw [norm_zero, norm_smul, B1.phi_orthonormal.1 0, mul_one] at hn
  have := B1.lam_pos 0
  have : 0 < 1 / sqrt (B1.lam 0) := by positivity
  rw [Real.norm_of_nonneg this.le] at hn
  linarith

theorem phiL0_ne : B1.phiL 0 ≠ 0 := by
  intro h
  have := B1.phi_orthonormal.1 0
  rw [h, norm_zero] at this
  norm_num at this

/-! ## PARAMETERS ONLY: numeric instances -/

theorem w_bw_bounded : ‖B1.U e0v‖ ≤ 1 / sqrt B1.lmin * ‖B1.Grad e0v‖ := B1.bw_bounded e0v

theorem w_aqual_existsUnique : ∃! a : V 2, ∀ b, B1.Saq K1 0 (B1.U e0v) a ≤ B1.Saq K1 0 (B1.U e0v) b :=
  B1.aqual_existsUnique K1 0 (B1.U e0v)

theorem w_box_step : ∃ a : V 2, (∀ b, B1.Saq K1 0 (B1.U e0v) a ≤ B1.Saq K1 0 (B1.U e0v) b) ∧
    ∀ z : V 2, ∫ x, inner ℝ (K1.Df ((B1.Grad a + 0) x)) ((B1.Grad z) x) ∂B1.μ + inner ℝ (B1.U e0v) (B1.U z) = 0 :=
  SOB1.EX.box_step B1 K1 0 (B1.U e0v)

theorem Df_zero (K : SOB1.Coef) : K.Df (0 : Vec 2) = 0 := by simp [SOB1.Coef.Df]

/-- the minimiser for the non-zero source U(e_0) is not zero (the existence class is non-trivial) -/
theorem minimiser_ne_zero {a : V 2} (ha : ∀ b, B1.Saq K1 0 (B1.U e0v) a ≤ B1.Saq K1 0 (B1.U e0v) b) :
    a ≠ 0 := by
  rintro rfl
  have h := B1.formB_weak (G := 1) (a0 := 1) one_pos one_pos (B1.U e0v) ha e0v
  have hz : ∫ x, inner ℝ ((formBCoef (G := 1) (a0 := 1) one_pos one_pos).Df
      ((B1.Grad (0 : V 2) : Pt 2 → Vec 2) x)) ((B1.Grad e0v : Pt 2 → Vec 2) x) ∂B1.μ = 0 := by
    refine integral_eq_zero_of_ae ?_
    have h0 : (B1.Grad (0 : V 2) : Pt 2 → Vec 2) =ᵐ[B1.μ] 0 := by
      rw [map_zero]; exact Lp.coeFn_zero _ _ _
    filter_upwards [h0] with x hx
    rw [hx, Pi.zero_apply, Df_zero, inner_zero_left, Pi.zero_apply]
  rw [hz, zero_add, real_inner_self_eq_norm_sq] at h
  exact U_e0v_ne (norm_eq_zero.1 (pow_eq_zero_iff two_ne_zero |>.1 h))

/-! ## the cut-off family -/

theorem gradVec_eta3_cpt : HasCompactSupport (gradVec eta3) := by
  have h := (eta3_compact.fderiv (𝕜 := ℝ)).comp_left
    (g := fun L : (Pt 2 →L[ℝ] ℝ) => (WithLp.toLp 2 (fun i => L (Pi.single i 1)) : Vec 2)) (by
      simp; rfl)
  exact h

theorem gradVec_eta3_cont : Continuous (gradVec eta3) := by
  have hc : ∀ i : Fin 3, Continuous fun x => ELV1.D3.pdi eta3 i x := fun i =>
    ((eta3_contDiff.continuous_fderiv one_ne_zero).clm_apply continuous_const)
  exact (PiLp.continuous_toLp 2 _).comp (continuous_pi hc)

theorem gradVec_eta3_bdd : ∃ C, ∀ x, ‖gradVec eta3 x‖ ≤ C :=
  gradVec_eta3_cont.bounded_above_of_compact_support gradVec_eta3_cpt

theorem margin_cube : ∀ l : Fin 3, ∀ y ∈ tsupport eta3, ∀ s : ℝ, |s| ≤ 2 * (1 / 16) → y + s • eu l ∈ B1.Q := by
  intro l y hy s hs
  have e : tsupport eta3 = Metric.closedBall bc (1 / 4) := bump3.tsupport_eq
  rw [e] at hy
  simp only [Box.Q, B1, Set.mem_pi, Set.mem_univ, true_implies, Set.mem_Ioo]
  intro i
  have h := (dist_le_pi_dist y bc i).trans (Metric.mem_closedBall.1 hy)
  rw [Real.dist_eq] at h
  have h2 := abs_le.1 h
  have h3 := abs_le.1 hs
  simp only [bc] at h2
  simp only [eu, Pi.add_apply, Pi.smul_apply, smul_eq_mul, Pi.single_apply]
  split_ifs <;> constructor <;> linarith [h2.1, h2.2, h3.1, h3.2]

/-- a model of the record's structure `SOB1.Box.CutFam` -/
noncomputable def F1 : CutFam B1 where
  η := eta3
  smooth := eta3_contDiff
  nonneg := fun _ => bump3.nonneg
  le_one := fun _ => bump3.le_one
  cpt := eta3_compact
  N := Classical.choose gradVec_eta3_bdd
  grad_le := Classical.choose_spec gradVec_eta3_bdd
  W := B1.Q
  W_sub := subset_rfl
  h0 := 1 / 16
  h0_pos := by norm_num
  margin := margin_cube

/-- the model is not the zero cut-off -/
theorem F1_nontrivial : F1.η bc = 1 := eta3_center

/-! ## formB_strong_EL_ae_data, met at once with non-zero data -/

theorem w_formB_strong_EL_ae_data : ∃ a : V 2, a ≠ 0 ∧ ∃ H : Fin 3 → Pt 2 → ℝ, (∀ l, MemLp (H l) 2 volume ∧
      ∀ ψ ∈ TestSp {x | 1 / 2 ≤ F1.η x},
        ∫ x, B1.Ae (formBCoef (G := 1) (a0 := 1) one_pos one_pos).Df a x l * ELV1.D3.pdi ψ l x =
          -∫ x, H l x * ψ x) ∧
      ∀ᵐ x ∂volume, 1 / 2 < F1.η x → ∑ l, H l x = B1.ze (B1.U e0v) x := by
  obtain ⟨a, ha⟩ := B1.aqual_exists K1 0 (B1.U e0v)
  exact ⟨a, minimiser_ne_zero ha,
    B1.formB_strong_EL_ae_data one_pos one_pos F1 (B1.U e0v) e0v (Filter.EventuallyEq.refl _ _) ha⟩

/-! ## LiebermanC1: its premises can be met with non-zero bounded data (the Prop itself is the open item) -/

theorem phi0_bdd : ∃ M : ℝ, ∀ᵐ x ∂B1.μ, |(B1.phiL 0 : Pt 2 → ℝ) x| ≤ M := by
  obtain ⟨C, hC⟩ := B1.Qc_compact.exists_bound_of_continuousOn (B1.phi_continuous 0).continuousOn
  refine ⟨C, ?_⟩
  have h1 : (B1.phiL 0 : Pt 2 → ℝ) =ᵐ[B1.μ] B1.phi 0 := MemLp.coeFn_toLp _
  have h2 : ∀ᵐ x ∂B1.μ, x ∈ B1.Q := ae_restrict_mem B1.Q_meas
  filter_upwards [h1, h2] with x hx hxQ
  rw [hx]
  have := hC x (B1.Q_sub hxQ)
  rwa [Real.norm_eq_abs] at this

theorem w_LiebermanC1_premises : ∃ (a : V 2) (ρ : B1.L2Q), ρ ≠ 0 ∧
    (∃ M : ℝ, ∀ᵐ x ∂B1.μ, |(ρ : Pt 2 → ℝ) x| ≤ M) ∧
    (∀ b : V 2, ∫ x, inner ℝ ((formBCoef (G := 1) (a0 := 1) one_pos one_pos).Df ((B1.Grad a : Pt 2 → Vec 2) x))
      ((B1.Grad b : Pt 2 → Vec 2) x) ∂B1.μ + inner ℝ ρ (B1.U b) = 0) ∧
    ∃ O : Set (Pt 2), IsOpen O ∧ closure O ⊆ B1.Q ∧ O.Nonempty := by
  obtain ⟨a, ha⟩ := B1.aqual_exists K1 0 (B1.phiL 0)
  refine ⟨a, B1.phiL 0, phiL0_ne, phi0_bdd, B1.formB_weak one_pos one_pos (B1.phiL 0) ha,
    Metric.ball bc (1 / 8), Metric.isOpen_ball, ?_, ⟨bc, Metric.mem_ball_self (by norm_num)⟩⟩
  refine (Metric.closure_ball_subset_closedBall).trans ?_
  intro x hx
  have h := closedBall_sub_openBox (Metric.closedBall_subset_closedBall (by norm_num : (1 / 8 : ℝ) ≤ 1 / 4) hx)
  simpa [ELV1.D3.openBox, Box.Q, B1] using h

/-! ## SOB1.R3U.unique_R3: the Riesz flux (strictly monotone), u1 = u2 = x_0 (non-constant), rho = 0 -/

namespace R3w

open SOB1.R3 (E3)
open SOB1.R3U

/-- the Riesz map D3 -> E3: the linear (Newtonian) flux -/
noncomputable def Ariesz : D3 → E3 := fun p => (InnerProductSpace.toDual ℝ E3).symm p

theorem Ariesz_pair (p q : D3) : (p - q) (Ariesz p - Ariesz q) = ‖Ariesz (p - q)‖ ^ 2 := by
  unfold Ariesz
  rw [← map_sub, ← real_inner_self_eq_norm_sq, InnerProductSpace.toDual_symm_apply]

theorem Ariesz_mono (p q : D3) : 0 ≤ (p - q) (Ariesz p - Ariesz q) := by
  rw [Ariesz_pair]; positivity

theorem Ariesz_strict (p q : D3) (h : (p - q) (Ariesz p - Ariesz q) = 0) : p = q := by
  rw [Ariesz_pair] at h
  have h2 : Ariesz (p - q) = 0 := norm_eq_zero.1 (pow_eq_zero_iff two_ne_zero |>.1 h)
  unfold Ariesz at h2
  exact sub_eq_zero.1 ((InnerProductSpace.toDual ℝ E3).symm.map_eq_zero_iff.1 h2)

theorem Ariesz_cont : Continuous Ariesz := (InnerProductSpace.toDual ℝ E3).symm.continuous

/-- the coordinate x_0 -/
noncomputable def ux : E3 → ℝ := ⇑(EuclideanSpace.proj (0 : Fin 3) : E3 →L[ℝ] ℝ)

theorem ux_fderiv (x : E3) : fderiv ℝ ux x = (EuclideanSpace.proj (0 : Fin 3) : E3 →L[ℝ] ℝ) :=
  ContinuousLinearMap.fderiv _

theorem integral_fderiv_zero {φ : E3 → ℝ} (hφ : ContDiff ℝ 1 φ) (hc : HasCompactSupport φ) (v : E3) :
    ∫ x, fderiv ℝ φ x v = 0 := by
  have hfc : Continuous fun x => fderiv ℝ φ x v :=
    (hφ.continuous_fderiv one_ne_zero).clm_apply continuous_const
  have hfcs : HasCompactSupport fun x => fderiv ℝ φ x v :=
    (hc.fderiv (𝕜 := ℝ)).comp_left (g := fun L : E3 →L[ℝ] ℝ => L v) (by simp)
  have i1 : Integrable fun x => fderiv ℝ φ x v * (fun _ => (1 : ℝ)) x := by
    simpa using hfc.integrable_of_hasCompactSupport hfcs
  have hc0 : ∀ y, fderiv ℝ (fun _ : E3 => (1 : ℝ)) y = 0 := fun y => fderiv_const_apply 1
  have i2 : Integrable fun x => φ x * fderiv ℝ (fun _ => (1 : ℝ)) x v := by
    simp only [hc0, zero_apply, mul_zero]
    exact integrable_zero _ _ _
  have i3 : Integrable fun x => φ x * (fun _ => (1 : ℝ)) x := by
    simpa using hφ.continuous.integrable_of_hasCompactSupport hc
  have h := integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable i1 i2 i3
    (fun y _ => (hφ.differentiable one_ne_zero) y) (fun y _ => differentiableAt_const _)
  simp only [hc0, zero_apply, mul_zero, mul_one, integral_zero] at h
  linarith

theorem weak_ux : WeakSol Ariesz 0 ux := by
  refine ⟨(EuclideanSpace.proj (0 : Fin 3) : E3 →L[ℝ] ℝ).contDiff, fun φ hφ hc => ?_⟩
  simp only [ux_fderiv, Pi.zero_apply, zero_mul, integral_zero, neg_zero]
  exact integral_fderiv_zero hφ hc _

theorem ux_nonconst : ux 0 ≠ ux (EuclideanSpace.single 0 1) := by
  simp [ux]

theorem w_unique_R3 : ux = ux :=
  unique_R3 Ariesz_cont Ariesz_mono Ariesz_strict weak_ux weak_ux
    (by simp only [sub_self]; exact tendsto_const_nhds) (K := 0) (R0 := 1) (ε := 1) one_pos
    (fun x _ => by simp)

end R3w

/-! ## SOB1.RN.radial_identity (no hypotheses): an instance -/

theorem w_radial_identity (a b : ℝ) :
    inner ℝ (SOB1.RN.radF (fun r => r) (a + b) - SOB1.RN.radF (fun r => r) a) b =
      (‖a‖ + ‖a + b‖) * ‖b‖ ^ 2 / 2 + (‖a + b‖ - ‖a‖) * (‖a + b‖ ^ 2 - ‖a‖ ^ 2) / 2 :=
  SOB1.RN.radial_identity (fun r => r) a b

/-! ## SOB1.Torus.g8b_chain_T3: identity medium, delta = K = c0 = 1, G = identity -/

namespace Tw

open SOB1.Torus

def Hid : Fin 3 → Fin 3 → ℝ := fun i j => if i = j then 1 else 0

theorem quad_Hid (v : Fin 3 → ℝ) : quadF Hid v = ∑ i, v i ^ 2 := by
  simp [quadF, Hid, Fin.sum_univ_three]; ring

theorem hH_id : ∀ v : Fin 3 → ℝ, (1 : ℝ) * ∑ i, v i ^ 2 ≤ quadF Hid v ∧ quadF Hid v ≤ (1 : ℝ)⁻¹ * ∑ i, v i ^ 2 :=
  fun v => by rw [quad_Hid]; constructor <;> simp

theorem hG_id : (((1 : ℝ) : ℂ)) • (1 : C2 Lam →L[ℂ] C2 Lam) ≤ 1 := by
  rw [Complex.ofReal_one, one_smul]

theorem w_g8b_chain_T3 : True := by
  have h := g8b_chain_T3 (l := 1) one_pos Hid (δ := 1) (K := 1) (c0 := 1) one_pos one_pos (by norm_num) hH_id
    1 hG_id
  trivial

end Tw

end NVA1.C
