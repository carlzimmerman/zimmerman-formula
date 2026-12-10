import ELV1.FormB3
import Mathlib.Analysis.InnerProductSpace.Calculus
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Analysis.Calculus.ContDiff.WithLp

/-!
# ELV1.Nulls3 — form B across field nulls (addendum A2, residual N)

Lane ELV1, addendum A2 (closure_2026_12_10/ELV1_variation_and_bianchi/FROZEN_CRITERIA_A2.md). Carl's decision
(2026-12-10). Information only; kappa = 1/2 and 5.41 FITTED.

A1e assumed grad phi != 0 on the box. The obstruction there was not the action (its density is C^1 on R) but the
flux: as a function of s = |grad phi|^2, Lambda'(s) ~ sqrt s is not differentiable at s = 0. As a function of the
vector v = grad phi, the flux is

  Jv(v) = mu(|v|/a0) v = |v| v / (a0 + |v|),   |Jv(v)| <= |v|^2 / a0,

and it is C^1 on Euclidean R^(n+1) with derivative 0 at v = 0:
* `Jv_hasFDerivAt_zero`, `Jv_hasFDerivAt` (v != 0), `fderiv_Jv_norm_le` (|DJv(v)| <= 2 |v|/a0), `Jv_contDiff` (N2).
* `flux_eq_Jv`: A1's flux is Jv(grad phi)/(4 pi G) at every point, nulls included; `flux_contDiff`: it is C^1 on all
  of R^(n+1) when phi is C^2.
* `formB_stationary3_iff_all` (N3): for phi C^2 and rho continuous on the box, phi is stationary for form B iff
  div( mu(|grad phi|/a0) grad phi ) = 4 pi G rho at EVERY point of the open box. No condition on grad phi.
* `formB_weak3_iff` (N1): for phi only C^1, stationary iff the weak equation holds for every test.
* `null_forces_vacuum` (N4): a C^2 stationary phi with grad phi(x) = 0 at an interior x has rho(x) = 0.
-/

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

open DRV1

variable {n : ℕ}

/-- Euclidean R^(n+1) -/
abbrev Eu (n : ℕ) := EuclideanSpace ℝ (Fin (n + 1))

/-- form B's flux as a function of v = grad phi (without the 1/(4 pi G)): mu(|v|/a0) v = |v| v / (a0 + |v|) -/
noncomputable def Jv (a0 : ℝ) (v : Eu n) : Eu n := (‖v‖ / (a0 + ‖v‖)) • v

theorem Jv_zero (a0 : ℝ) : Jv a0 (0 : Eu n) = 0 := by simp [Jv]

theorem Jv_norm_le {a0 : ℝ} (ha : 0 < a0) (v : Eu n) : ‖Jv a0 v‖ ≤ ‖v‖ ^ 2 / a0 := by
  have hv := norm_nonneg v
  unfold Jv
  rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg (by positivity), div_mul_eq_mul_div,
    div_le_div_iff₀ (by positivity) ha]
  nlinarith [mul_nonneg (mul_nonneg hv hv) hv]

/-- N2 at v = 0: the flux is differentiable with derivative 0 -/
theorem Jv_hasFDerivAt_zero {a0 : ℝ} (ha : 0 < a0) :
    HasFDerivAt (Jv (n := n) a0) (0 : Eu n →L[ℝ] Eu n) 0 := by
  rw [hasFDerivAt_iff_isLittleO_nhds_zero]
  simp only [zero_add, zero_apply, sub_zero, Jv_zero]
  rw [Asymptotics.isLittleO_iff]
  intro c hc
  filter_upwards [Metric.ball_mem_nhds (0 : Eu n) (mul_pos hc ha)] with h hh
  rw [mem_ball_zero_iff] at hh
  have h0 := norm_nonneg h
  calc ‖Jv a0 h‖ ≤ ‖h‖ ^ 2 / a0 := Jv_norm_le ha h
    _ ≤ c * ‖h‖ := by
      rw [div_le_iff₀ ha]
      nlinarith [mul_le_mul_of_nonneg_left hh.le h0]

/-- N2 away from v = 0 -/
theorem Jv_hasFDerivAt {a0 : ℝ} (ha : 0 < a0) {v : Eu n} (hv : v ≠ 0) :
    HasFDerivAt (Jv a0) ((‖v‖ / (a0 + ‖v‖)) • ContinuousLinearMap.id ℝ (Eu n) +
      ((a0 / (a0 + ‖v‖) ^ 2) • fderiv ℝ (fun w : Eu n => ‖w‖) v).smulRight v) v := by
  have hr : 0 ≤ ‖v‖ := norm_nonneg v
  have hd : a0 + ‖v‖ ≠ 0 := by positivity
  have hN : HasFDerivAt (fun w : Eu n => ‖w‖) (fderiv ℝ (fun w : Eu n => ‖w‖) v) v :=
    ((contDiffAt_norm ℝ hv).differentiableAt one_ne_zero).hasFDerivAt
  have hh : HasDerivAt (fun r : ℝ => r / (a0 + r)) (a0 / (a0 + ‖v‖) ^ 2) ‖v‖ := by
    have := (hasDerivAt_id ‖v‖).div ((hasDerivAt_id ‖v‖).const_add a0) hd
    refine this.congr_deriv ?_
    simp only [id]
    ring
  exact (hh.comp_hasFDerivAt v hN).smul (hasFDerivAt_id v)

theorem Jv_contDiffAt {a0 : ℝ} (ha : 0 < a0) {v : Eu n} (hv : v ≠ 0) : ContDiffAt ℝ 1 (Jv a0) v := by
  have hN : ContDiffAt ℝ 1 (fun w : Eu n => ‖w‖) v := contDiffAt_norm ℝ hv
  have hd : a0 + ‖v‖ ≠ 0 := by positivity
  exact (hN.div (contDiffAt_const.add hN) hd).smul contDiffAt_id

theorem Jv_differentiable {a0 : ℝ} (ha : 0 < a0) : Differentiable ℝ (Jv (n := n) a0) := fun v => by
  rcases eq_or_ne v 0 with rfl | hv
  · exact (Jv_hasFDerivAt_zero ha).differentiableAt
  · exact (Jv_hasFDerivAt ha hv).differentiableAt

/-- |DJv(v)| <= 2 |v| / a0 for every v -/
theorem fderiv_Jv_norm_le {a0 : ℝ} (ha : 0 < a0) (v : Eu n) :
    ‖fderiv ℝ (Jv a0) v‖ ≤ 2 * ‖v‖ / a0 := by
  rcases eq_or_ne v 0 with rfl | hv
  · rw [(Jv_hasFDerivAt_zero ha).fderiv]; simp
  rw [(Jv_hasFDerivAt ha hv).fderiv]
  have hr : 0 ≤ ‖v‖ := norm_nonneg v
  have hd : 0 < a0 + ‖v‖ := by positivity
  have hN : ‖fderiv ℝ (fun w : Eu n => ‖w‖) v‖ ≤ 1 := by
    have := norm_fderiv_le_of_lipschitz ℝ (x₀ := v) (lipschitzWith_one_norm (E := Eu n))
    simpa using this
  have hid : ‖ContinuousLinearMap.id ℝ (Eu n)‖ ≤ 1 := ContinuousLinearMap.norm_id_le
  have h1 : ‖(‖v‖ / (a0 + ‖v‖)) • ContinuousLinearMap.id ℝ (Eu n)‖ ≤ ‖v‖ / a0 := by
    rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg (by positivity)]
    calc ‖v‖ / (a0 + ‖v‖) * ‖ContinuousLinearMap.id ℝ (Eu n)‖ ≤ ‖v‖ / (a0 + ‖v‖) * 1 :=
          mul_le_mul_of_nonneg_left hid (by positivity)
      _ ≤ ‖v‖ / a0 := by
          rw [mul_one]; exact div_le_div_of_nonneg_left hr ha (by linarith)
  have h2 : ‖((a0 / (a0 + ‖v‖) ^ 2) • fderiv ℝ (fun w : Eu n => ‖w‖) v).smulRight v‖ ≤ ‖v‖ / a0 := by
    rw [ContinuousLinearMap.norm_smulRight_apply, norm_smul, Real.norm_eq_abs,
      abs_of_nonneg (by positivity)]
    have hk : a0 / (a0 + ‖v‖) ^ 2 ≤ 1 / a0 := by
      rw [div_le_div_iff₀ (by positivity) ha]; nlinarith
    calc a0 / (a0 + ‖v‖) ^ 2 * ‖fderiv ℝ (fun w : Eu n => ‖w‖) v‖ * ‖v‖ ≤ 1 / a0 * 1 * ‖v‖ := by
          gcongr
      _ = ‖v‖ / a0 := by ring
  calc _ ≤ _ := norm_add_le _ _
    _ ≤ ‖v‖ / a0 + ‖v‖ / a0 := add_le_add h1 h2
    _ = 2 * ‖v‖ / a0 := by ring

/-- N2: form B's flux is C^1 on all of Euclidean R^(n+1), nulls included -/
theorem Jv_contDiff {a0 : ℝ} (ha : 0 < a0) : ContDiff ℝ 1 (Jv (n := n) a0) := by
  rw [contDiff_one_iff_fderiv]
  refine ⟨Jv_differentiable ha, continuous_iff_continuousAt.2 fun v => ?_⟩
  rcases eq_or_ne v 0 with rfl | hv
  · rw [ContinuousAt, (Jv_hasFDerivAt_zero ha).fderiv, tendsto_zero_iff_norm_tendsto_zero]
    have ht : Tendsto (fun w : Eu n => 2 * ‖w‖ / a0) (𝓝 0) (𝓝 0) := by
      have : Continuous fun w : Eu n => 2 * ‖w‖ / a0 := by fun_prop
      simpa using this.tendsto 0
    exact squeeze_zero (fun w => norm_nonneg _) (fun w => fderiv_Jv_norm_le ha w) ht
  · exact ((Jv_contDiffAt ha hv).fderiv_right (m := 0) le_rfl).continuousAt

/-- grad phi as a vector of Euclidean R^(n+1) -/
noncomputable def gradE (φ : (Fin (n + 1) → ℝ) → ℝ) (x : Fin (n + 1) → ℝ) : Eu n :=
  WithLp.toLp 2 (fun i => pdi φ i x)

theorem gradE_apply (φ : (Fin (n + 1) → ℝ) → ℝ) (x : Fin (n + 1) → ℝ) (i : Fin (n + 1)) :
    gradE φ x i = pdi φ i x := rfl

theorem contDiff_gradE {φ : (Fin (n + 1) → ℝ) → ℝ} (hφ : ContDiff ℝ 2 φ) : ContDiff ℝ 1 (gradE φ) :=
  (contDiff_piLp 2).2 fun i => contDiff_pdi hφ i

theorem norm_gradE (φ : (Fin (n + 1) → ℝ) → ℝ) (x : Fin (n + 1) → ℝ) :
    ‖gradE φ x‖ = Real.sqrt (gsq φ x) := by
  have h := EuclideanSpace.real_norm_sq_eq (gradE φ x)
  have e : (∑ i, (gradE φ x i) ^ 2) = gsq φ x := rfl
  rw [e] at h
  rw [← h, Real.sqrt_sq (norm_nonneg _)]

/-- form B's mu(|grad phi|/a0) d_i phi is the i-th component of Jv(grad phi), at every point -/
theorem muB_flux_eq {a0 : ℝ} (ha : 0 < a0) (φ : (Fin (n + 1) → ℝ) → ℝ) (i : Fin (n + 1))
    (x : Fin (n + 1) → ℝ) :
    muB (Real.sqrt (gsq φ x) / a0) * pdi φ i x = Jv a0 (gradE φ x) i := by
  rw [← norm_gradE]
  unfold Jv muB
  rw [PiLp.smul_apply, gradE_apply, smul_eq_mul]
  have hr := norm_nonneg (gradE φ x)
  congr 1
  field_simp

/-- A1's flux is Jv(grad phi)/(4 pi G) at every point, nulls included -/
theorem flux_eq_Jv {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) (φ : (Fin (n + 1) → ℝ) → ℝ)
    (i : Fin (n + 1)) (x : Fin (n + 1) → ℝ) :
    flux (LB' G a0) φ i x = 1 / (4 * Real.pi * G) * Jv a0 (gradE φ x) i := by
  rw [← muB_flux_eq ha]
  rcases (gsq_nonneg φ x).lt_or_eq with hx | hx
  · exact flux_eq hG ha hx i
  · unfold flux LB' muB
    rw [← hx]
    simp [FdB]

/-- the flux is C^1 on all of R^(n+1) for phi C^2 -/
theorem flux_contDiff {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {φ : (Fin (n + 1) → ℝ) → ℝ}
    (hφ : ContDiff ℝ 2 φ) (i : Fin (n + 1)) : ContDiff ℝ 1 (flux (LB' G a0) φ i) := by
  have hfe : flux (LB' G a0) φ i = fun x => 1 / (4 * Real.pi * G) * Jv a0 (gradE φ x) i :=
    funext (flux_eq_Jv hG ha φ i)
  rw [hfe]
  have h := (EuclideanSpace.proj (𝕜 := ℝ) i).contDiff.comp ((Jv_contDiff ha).comp (contDiff_gradE hφ))
  exact contDiff_const.mul h

/-- the field equation's divergence and A1's divergence agree everywhere (both forms of the flux) -/
theorem divV_formB {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {φ : (Fin (n + 1) → ℝ) → ℝ}
    (hφ : ContDiff ℝ 2 φ) (x : Fin (n + 1) → ℝ) :
    divV (flux (LB' G a0) φ) x =
      1 / (4 * Real.pi * G) * divV (fun i y => muB (Real.sqrt (gsq φ y) / a0) * pdi φ i y) x := by
  unfold divV
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl (fun i _ => ?_)
  have e1 : flux (LB' G a0) φ i = fun y => 1 / (4 * Real.pi * G) *
      (muB (Real.sqrt (gsq φ y) / a0) * pdi φ i y) := by
    funext y; rw [flux_eq_Jv hG ha, muB_flux_eq ha]
  have hMd : DifferentiableAt ℝ (fun y => muB (Real.sqrt (gsq φ y) / a0) * pdi φ i y) x := by
    have e2 : (fun y => muB (Real.sqrt (gsq φ y) / a0) * pdi φ i y) = fun y => Jv a0 (gradE φ y) i :=
      funext fun y => muB_flux_eq ha φ i y
    rw [e2]
    exact ((EuclideanSpace.proj (𝕜 := ℝ) i).contDiff.comp
      ((Jv_contDiff ha).comp (contDiff_gradE hφ))).differentiable one_ne_zero x
  rw [e1, fderiv_const_mul hMd]
  simp

/-- N3: FORM B ON A BOX, ACROSS FIELD NULLS. For phi C^2 and rho continuous on the closed box: phi is stationary
    iff div( mu(|grad phi|/a0) grad phi ) = 4 pi G rho at every point of the open box. No condition on grad phi. -/
theorem formB_stationary3_iff_all {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {ρ φ : (Fin (n + 1) → ℝ) → ℝ}
    {a b : Fin (n + 1) → ℝ} (hab : a ≤ b) (hφ : ContDiff ℝ 2 φ) (hρ : ContinuousOn ρ (Icc a b)) :
    Stationary3 (fun s => a0 ^ 2 / (8 * Real.pi * G) * F (s / a0 ^ 2)) ρ a b φ ↔
      ∀ x ∈ openBox a b,
        divV (fun i y => muB (Real.sqrt (gsq φ y) / a0) * pdi φ i y) x = 4 * Real.pi * G * ρ x := by
  have hpi := Real.pi_pos
  rw [stationary_lit_iff, stationary3_iff hab (LB_hasDeriv hG ha) (LB'_continuous G a0) hρ
    (hφ.of_le (by norm_num)) isOpen_univ (subset_univ _)
    (fun i => (flux_contDiff hG ha hφ i).contDiffOn)]
  simp only [divV_formB hG ha hφ]
  constructor
  · intro h x hx
    have := h x hx
    field_simp at this
    linarith
  · intro h x hx
    rw [h x hx]
    field_simp

/-- N1: THE WEAK FORM ACROSS NULLS, phi only C^1. Stationary iff for every test eta,
    integral of ( mu(|grad phi|/a0) grad phi . grad eta / (4 pi G) + rho eta ) = 0 -/
theorem formB_weak3_iff {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {ρ φ : (Fin (n + 1) → ℝ) → ℝ}
    {a b : Fin (n + 1) → ℝ} (hφ : ContDiff ℝ 1 φ) (hρ : ContinuousOn ρ (Icc a b)) :
    Stationary3 (fun s => a0 ^ 2 / (8 * Real.pi * G) * F (s / a0 ^ 2)) ρ a b φ ↔
      ∀ η, IsTest3 a b η → ∫ x in Icc a b, ((∑ i, 1 / (4 * Real.pi * G) *
        (muB (Real.sqrt (gsq φ x) / a0) * pdi φ i x) * pdi η i x) + ρ x * η x) = 0 := by
  rw [stationary_lit_iff]
  have hfv : ∀ η, IsTest3 a b η → HasDerivAt (fun t => action3 (LB G a0) ρ a b (fun x => φ x + t * η x))
      (∫ x in Icc a b, ((∑ i, 1 / (4 * Real.pi * G) *
        (muB (Real.sqrt (gsq φ x) / a0) * pdi φ i x) * pdi η i x) + ρ x * η x)) 0 := by
    intro η hT
    have h := first_variation3 (LB_hasDeriv hG ha) (LB'_continuous G a0) hρ hφ hT.1
    simp only [flux_eq_Jv hG ha, ← muB_flux_eq ha] at h
    exact h
  constructor
  · intro h η hT
    exact (hfv η hT).unique (h η hT)
  · intro h η hT
    have := hfv η hT
    rwa [h η hT] at this

/-- the derivative of the flux vanishes at a field null -/
theorem fderiv_flux_null {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {φ : (Fin (n + 1) → ℝ) → ℝ}
    (hφ : ContDiff ℝ 2 φ) {x : Fin (n + 1) → ℝ} (hx : gsq φ x = 0) (i : Fin (n + 1)) :
    fderiv ℝ (flux (LB' G a0) φ i) x = 0 := by
  have hg0 : gradE φ x = 0 := by
    rw [← norm_eq_zero, norm_gradE, hx, Real.sqrt_zero]
  have hfe : flux (LB' G a0) φ i = fun x => 1 / (4 * Real.pi * G) *
      (EuclideanSpace.proj (𝕜 := ℝ) i) (Jv a0 (gradE φ x)) :=
    funext (flux_eq_Jv hG ha φ i)
  have hgd : HasFDerivAt (gradE φ) (fderiv ℝ (gradE φ) x) x :=
    ((contDiff_gradE hφ).differentiable one_ne_zero x).hasFDerivAt
  have hJ : HasFDerivAt (Jv a0) (0 : Eu n →L[ℝ] Eu n) (gradE φ x) := by
    rw [hg0]; exact Jv_hasFDerivAt_zero ha
  have hc := (((EuclideanSpace.proj (𝕜 := ℝ) i).hasFDerivAt).comp x (hJ.comp x hgd)).const_mul
    (1 / (4 * Real.pi * G))
  simp only [Function.comp_def] at hc
  rw [hfe, hc.fderiv]
  simp

/-- N4: NO C^2 FIELD NULL INSIDE MATTER. A C^2 stationary phi with grad phi(x) = 0 at a point x of the open box
    has rho(x) = 0. -/
theorem null_forces_vacuum {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {ρ φ : (Fin (n + 1) → ℝ) → ℝ}
    {a b : Fin (n + 1) → ℝ} (hab : a ≤ b) (hφ : ContDiff ℝ 2 φ) (hρ : ContinuousOn ρ (Icc a b))
    (hst : Stationary3 (fun s => a0 ^ 2 / (8 * Real.pi * G) * F (s / a0 ^ 2)) ρ a b φ)
    {x : Fin (n + 1) → ℝ} (hx : x ∈ openBox a b) (hnull : gsq φ x = 0) : ρ x = 0 := by
  have hpi := Real.pi_pos
  have h := (formB_stationary3_iff_all hG ha hab hφ hρ).1 hst x hx
  have hd : divV (flux (LB' G a0) φ) x = 0 := by
    unfold divV
    simp [fderiv_flux_null hG ha hφ hnull]
  rw [divV_formB hG ha hφ] at hd
  have : divV (fun i y => muB (Real.sqrt (gsq φ y) / a0) * pdi φ i y) x = 0 := by
    have h4 : (0 : ℝ) < 1 / (4 * Real.pi * G) := by positivity
    rcases mul_eq_zero.1 hd with h' | h'
    · exact absurd h' h4.ne'
    · exact h'
  rw [this] at h
  have : (0 : ℝ) < 4 * Real.pi * G := by positivity
  nlinarith [h]

end ELV1.D3
