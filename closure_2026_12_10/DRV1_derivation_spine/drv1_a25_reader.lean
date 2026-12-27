import drv1_a25_join
import FEX5_Sharp
import FEX1_Tied
/-! independent reader: own definitions, Euclidean space only, action DIFFERENCE over all of space -/
noncomputable section
open MeasureTheory Metric Filter Topology
open scoped ContDiff
namespace Reader
abbrev E3 := EuclideanSpace ℝ (Fin 3)
def mu (x : ℝ) : ℝ := x / (1 + x)
/-- F' = mu(sqrt s), F(0) = 0, as an integral -/
def Fm (y : ℝ) : ℝ := ∫ s in (0:ℝ)..y, mu (Real.sqrt s)
def Lag (G a0 : ℝ) (w : E3) : ℝ := a0 ^ 2 / (8 * Real.pi * G) * Fm (‖w‖ ^ 2 / a0 ^ 2)
def dens (G a0 : ℝ) (ρ φ : E3 → ℝ) (x : E3) : ℝ := Lag G a0 (gradient φ x) + ρ x * φ x
def Diff (G a0 : ℝ) (ρ φ η : E3 → ℝ) (t : ℝ) : ℝ := ∫ x, (dens G a0 ρ (fun y => φ y + t * η y) x - dens G a0 ρ φ x)
def Rest (G a0 : ℝ) (ρ φ : E3 → ℝ) : Prop := ∀ η : E3 → ℝ, ContDiff ℝ 1 η → HasCompactSupport η → HasDerivAt (Diff G a0 ρ φ η) 0 0
def Eqn (G a0 : ℝ) (ρ φ : E3 → ℝ) : Prop := ∀ η : E3 → ℝ, ContDiff ℝ 1 η → HasCompactSupport η →
  (∫ x, inner ℝ (mu (‖gradient φ x‖ / a0) • gradient φ x) (gradient η x)) = - (4 * Real.pi * G * ∫ x, ρ x * η x)

lemma Fm_eq {y : ℝ} (hy : 0 ≤ y) : Fm y = DRV1.F y := by
  have hc : Continuous fun s : ℝ => mu (Real.sqrt s) := by
    unfold mu
    exact Real.continuous_sqrt.div (continuous_const.add Real.continuous_sqrt) fun s => by have := Real.sqrt_nonneg s; positivity
  unfold Fm
  change (∫ s in (0:ℝ)..y, Real.sqrt s / (1 + Real.sqrt s)) = _
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt_of_le hy ELV1.D3.F_continuous.continuousOn
    (fun s hs => DRV1.F_hasDeriv hs.1) (hc.intervalIntegrable _ _)]
  simp [DRV1.F]

open DRV1.A25 ELV1.D3 in
lemma gsq_eq {φ : E3 → ℝ} (h : ContDiff ℝ 1 φ) (x : Fin 3 → ℝ) : gsq (n := 2) (fun y => φ (pt y)) x = ‖gradient φ (pt x)‖ ^ 2 := by
  rw [EuclideanSpace.real_norm_sq_eq]
  unfold gsq
  exact Finset.sum_congr rfl fun i _ => by rw [pdi_pt h]

open DRV1.A25 ELV1.D3 in
/-- the frozen action over U and mine differ by a number that does not depend on the variation -/
lemma action_eq {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {ρ φ ψ : E3 → ℝ} (hρ : FEX6.Body ρ) (hφ : ContDiff ℝ 1 φ) (hψ : ContDiff ℝ 1 ψ)
    {U : Set (Fin 3 → ℝ)} (hb : Bornology.IsBounded U) (hs : tsupport (fun x => ψ (pt x)) ⊆ U) (t : ℝ) :
    actionU (n := 2) (lagrangian G a0) (fun x => ρ (pt x)) U (fun x => φ (pt x) + t * ψ (pt x)) =
      actionU (n := 2) (lagrangian G a0) (fun x => ρ (pt x)) U (fun x => φ (pt x)) + Diff G a0 ρ φ ψ t := by
  have key : ∀ χ : E3 → ℝ, ContDiff ℝ 1 χ → ∀ x, lagrangian G a0 (gsq (n := 2) (fun y => χ (pt y)) x) + ρ (pt x) * χ (pt x) = dens G a0 ρ χ (pt x) := by
    intro χ hχ x
    unfold dens Lag lagrangian
    rw [gsq_eq hχ, Fm_eq (by positivity)]
  have hint : ∀ χ : E3 → ℝ, ContDiff ℝ 1 χ → IntegrableOn (fun x => dens G a0 ρ χ (pt x)) U volume := by
    intro χ hχ
    have c1 : Continuous (lagrangian G a0) := by
      unfold lagrangian; exact continuous_const.mul (F_continuous.comp (continuous_id.div_const _))
    have := (cont_int hb (c1.comp (gsq_cont (comp_pt hχ)))).add (matter_int hρ hb (comp_pt hχ).continuous)
    exact this.congr (Eventually.of_forall fun x => key χ hχ x)
  have ht : ContDiff ℝ 1 fun y => φ y + t * ψ y := hφ.add (contDiff_const.mul hψ)
  have e1 : actionU (n := 2) (lagrangian G a0) (fun x => ρ (pt x)) U (fun x => φ (pt x) + t * ψ (pt x)) = ∫ x in U, dens G a0 ρ (fun y => φ y + t * ψ y) (pt x) :=
    integral_congr_ae (Eventually.of_forall fun x => key _ ht x)
  have e2 : actionU (n := 2) (lagrangian G a0) (fun x => ρ (pt x)) U (fun x => φ (pt x)) = ∫ x in U, dens G a0 ρ φ (pt x) :=
    integral_congr_ae (Eventually.of_forall fun x => key _ hφ x)
  have e3 : Diff G a0 ρ φ ψ t = ∫ x in U, (dens G a0 ρ (fun y => φ y + t * ψ y) (pt x) - dens G a0 ρ φ (pt x)) := by
    unfold Diff
    rw [setIntegral_eq_integral_of_forall_compl_eq_zero, ← (PiLp.volume_preserving_toLp (Fin 3)).integral_comp pt_emb]
    · rfl
    intro x hx
    have hx' : x ∉ tsupport (fun x => ψ (pt x)) := fun h => hx (hs h)
    have z0 : ψ (pt x) = 0 := testU_zero_off (n := 2) (η := fun x => ψ (pt x)) hx'
    have z1 : ∀ i, gradient ψ (pt x) i = 0 := fun i => by rw [← pdi_pt hψ]; exact pdi_zero_off (n := 2) hx' i
    have z2 : gradient ψ (pt x) = 0 := by ext i; simpa using z1 i
    have z3 : gradient (fun y => φ y + t * ψ y) (pt x) = gradient φ (pt x) := by
      apply ext_inner_right ℝ; intro v
      have d1 := hφ.differentiable one_ne_zero (pt x)
      have d2 := hψ.differentiable one_ne_zero (pt x)
      have z4 : fderiv ℝ ψ (pt x) v = 0 := by rw [← FEX6.D.grad_inner, z2, inner_zero_left]
      rw [FEX6.D.grad_inner, FEX6.D.grad_inner, fderiv_fun_add d1 (d2.const_mul t), fderiv_const_mul d2]
      simp [z4]
    unfold dens
    rw [z3]; beta_reduce; rw [z0]; ring
  rw [e1, e2, e3, integral_sub (hint _ ht) (hint _ hφ)]; ring

open DRV1.A25 ELV1.D3 in
theorem rest_iff {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {ρ φ : E3 → ℝ} (hρ : FEX6.Body ρ) (hφ : ContDiff ℝ 1 φ) : Rest G a0 ρ φ ↔ AtRest G a0 ρ φ := by
  constructor
  · intro h U _ hb η hη
    set ψ : E3 → ℝ := fun y => η (ptL.symm y)
    have e : (fun x => ψ (pt x)) = η := funext fun x => by change η (ptL.symm (ptL x)) = η x; rw [ptL.symm_apply_apply]
    have hψ : ContDiff ℝ 1 ψ := hη.1.comp ptL.symm.contDiff
    have cψ : HasCompactSupport ψ := hη.2.1.comp_homeomorph ptL.symm.toHomeomorph
    have a := fun t => action_eq hG ha hρ hφ hψ hb (by rw [e]; exact hη.2.2) t
    have e' : ∀ x, ψ (pt x) = η x := fun x => congrFun e x
    simp only [e'] at a
    exact ((h ψ hψ cψ).const_add _).congr_of_eventuallyEq (Eventually.of_forall a)
  · intro h ψ hψ cψ
    have cη : HasCompactSupport fun x => ψ (pt x) := cψ.comp_homeomorph ptL.toHomeomorph
    obtain ⟨R, hR⟩ := cη.isCompact.isBounded.subset_ball (0 : Fin 3 → ℝ)
    have a := fun t => action_eq hG ha hρ hφ hψ (isBounded_ball (x := (0 : Fin 3 → ℝ)) (r := R)) hR t
    have k := h _ isOpen_ball isBounded_ball _ ⟨comp_pt hψ, cη, hR⟩
    refine (k.sub_const (actionU (n := 2) (lagrangian G a0) (fun x => ρ (pt x)) (ball 0 R) (fun x => φ (pt x)))).congr_of_eventuallyEq (Eventually.of_forall fun t => ?_)
    have := a t
    simp only [this]; ring

lemma Df_mine {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) (w : E3) : (FEX2.law G a0 hG ha).Df w = (4 * Real.pi * G)⁻¹ • (mu (‖w‖ / a0) • w) := by
  have := norm_nonneg w
  rw [DRV1.A25.Df_law hG ha]; congr 2; unfold mu; field_simp

theorem eqn_iff {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {ρ φ : E3 → ℝ} (hρ : FEX6.Body ρ) (hφ : ContDiff ℝ 1 φ) :
    Eqn G a0 ρ φ ↔ FEX1.Solves (FEX2.law G a0 hG ha) ρ (fun x => gradient φ x) := by
  have hp : (4 * Real.pi * G) ≠ 0 := by have := Real.pi_pos; positivity
  obtain ⟨m, hm⟩ := hρ.2.2
  have e : ∀ η : E3 → ℝ, (∫ x, inner ℝ ((FEX2.law G a0 hG ha).Df (gradient φ x)) (gradient η x)) =
      (4 * Real.pi * G)⁻¹ * ∫ x, inner ℝ (mu (‖gradient φ x‖ / a0) • gradient φ x) (gradient η x) := fun η => by
    rw [← integral_const_mul]; congr 1; funext x; rw [Df_mine hG ha, real_inner_smul_left]
  constructor
  · rintro h η ⟨h1, h2⟩
    have h1' : ContDiff ℝ 1 η := h1.of_le (by simp)
    refine ⟨FEX6.D.int_of (((FEX2.law G a0 hG ha).Df_continuous.comp (FEX6.D.grad_cont hφ)).inner (FEX6.D.grad_cont h1')) (FEX6.D.grad_supp h2)
      fun y h0 => by simp only [h0, inner_zero_right], ?_⟩
    rw [e, h η h1' h2]; field_simp
  · intro h η h1 h2
    have := FEX6.D.test1 hρ.1 hm (FEX6.D.grad_cont hφ) h h1 h2
    rw [e] at this
    field_simp at this
    linarith

/-- my J1 -/
theorem myJ1 {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {ρ φ : E3 → ℝ} (hρ : FEX6.Body ρ) (hφ : ContDiff ℝ 1 φ) : Rest G a0 ρ φ ↔ Eqn G a0 ρ φ :=
  (rest_iff hG ha hρ hφ).trans ((DRV1.A25.restIsEquation G a0 hG ha ρ φ hρ hφ).trans (eqn_iff hG ha hρ hφ).symm)

/-- links the row text uses but no cited theorem states: flat far away, for the state of rest -/
theorem rest_flat {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {ρ φ : E3 → ℝ} (hρ : FEX6.Body ρ) (h0 : ∀ x, 0 ≤ ρ x) (hφ : ContDiff ℝ 1 φ)
    (hr : DRV1.A25.AtRest G a0 ρ φ) (hA : DRV1.A25.Alone G a0 hG ha ρ φ) :
    Tendsto (fun x : E3 => ‖x‖ • gradient φ x - √(G * (∫ y, ρ y) * a0) • (‖x‖⁻¹ • x)) (cocompact E3) (𝓝 0) := by
  have := FEX6.flatFarAway_all _ ρ _ hρ h0 (DRV1.A25.isolated hG ha hρ hφ hr hA) (FEX6.D.grad_cont hφ)
  rwa [FEX6.law_flat] at this

theorem rest_noC2 {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {ρ φ : E3 → ℝ} (h1 : ContDiff ℝ ∞ ρ) (h2 : HasCompactSupport ρ) (h0 : ∀ x, 0 ≤ ρ x)
    (h3 : ∀ x y, ‖x‖ = ‖y‖ → ρ x = ρ y) (hp : 0 < ρ 0) (hφ : ContDiff ℝ 1 φ)
    (hr : DRV1.A25.AtRest G a0 ρ φ) (hA : DRV1.A25.Alone G a0 hG ha ρ φ) : ¬ ContDiff ℝ 2 φ :=
  FEX5.Sh.no_C2_potential _ ρ h1 h2 h0 h3 hp φ (DRV1.A25.isolated hG ha (DRV1.A25.body_of_continuous h1.continuous h2) hφ hr hA)

/-- least energy, for the state of rest, continuous matter -/
theorem rest_least {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {ρ φ : E3 → ℝ} (h1 : Continuous ρ) (h2 : HasCompactSupport ρ) (h0 : ∀ x, 0 ≤ ρ x)
    (hφ : ContDiff ℝ 1 φ) (hr : DRV1.A25.AtRest G a0 ρ φ) (hA : DRV1.A25.Alone G a0 hG ha ρ φ) :
    ∃ (f0 : E3 → ℝ) (p H r : E3 → E3), FEX2.RoundLump (FEX2.law G a0 hG ha) (∫ x, ρ x) f0 p ∧
      Astra63.Gap.Minimizer (FEX2.law G a0 hG ha) volume Astra63.Gap.gradients p H r ∧ (fun x => gradient φ x - p x) =ᵐ[volume] r := by
  obtain ⟨u, g, f0, p, H, ⟨a1, a2, a3, a4, -⟩, b1, b2, b3, b4, b5, b6, -⟩ := FEX1.tied (FEX2.law G a0 hG ha) ρ h1 h2 h0
  have L : FEX2.RoundLump (FEX2.law G a0 hG ha) (∫ x, ρ x) f0 p := ⟨a1, a2, a3, a4, b3, b4, b5⟩
  obtain ⟨g1, -, one⟩ := FEX2.oneField (FEX2.law G a0 hG ha) ρ h1 h2 h0
  have e1 := one _ (DRV1.A25.isolated hG ha (DRV1.A25.body_of_continuous h1 h2) hφ hr hA)
  have e2 := one g ⟨⟨u, b1⟩, b2, f0, p, L, b6.1.finite⟩
  refine ⟨f0, p, H, _, L, b6, ?_⟩
  filter_upwards [e1, e2] with x c d
  rw [c, d]
end Reader
#print axioms Reader.rest_least
#print axioms Reader.rest_iff
#print axioms Reader.eqn_iff
#print axioms FEX2.oneField
#print axioms Reader.myJ1
#print axioms Reader.rest_flat
#print axioms Reader.rest_noC2
#check @FEX2.oneField
