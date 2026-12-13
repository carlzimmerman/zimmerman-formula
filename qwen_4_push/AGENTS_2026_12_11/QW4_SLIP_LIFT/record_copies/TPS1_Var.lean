import TPS1_Defs

/-! # TPS1_Var: block 4 (variational meaning of the two equations, one radial dimension)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

`dS` is the difference of the integral of r^2 (L2 - rho phi) along (Phi + eps dPhi, Psi + eps dPsi) with the
derivatives of the jet varied accordingly. V1 is the weak form (no integration by parts), V2 the strong form, V3 the
equations, V4 and V5 the witnesses.

Proof notes: the integrand of `dS` vanishes off the compact support Kc of the variation (there the variation and its
derivative are zero), so values of the potentials off U never enter. The derivative in eps is taken under the
integral by dominated differentiation (`hasDerivAt_integral_of_dominated_loc_of_deriv_le`), with the eps-derivative of
the integrand bounded on the compact set [-1, 1] x Kc. The law term (a0^2/K) h(|q|/a0) is differentiated at every
real q through FPC1 A5's `Lgrad_hasDeriv` (no derivative of |q| is taken). The strong form integrates the two flux
terms by parts on R (`integral_mul_deriv_eq_deriv_mul_of_integrable`); the equations follow by the fundamental lemma
(`IsOpen.ae_eq_zero_of_integral_contDiff_smul_eq_zero`).
-/

noncomputable section
namespace TPS1
open Set MeasureTheory
open scoped ContDiff

variable {U : Set ℝ} {Φ Ψ ρ : ℝ → ℝ}

/-! ## Helpers (tag `tv_`) -/

lemma tv_law_eq {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (x : ℝ) :
    a0 ^ 2 / K * SRA1.legH (|x| / a0) = FPC1A5.Lgrad a0 K x + x ^ 2 / (2 * K) := by
  unfold FPC1A5.Lgrad FPC1A5.Fj SRA1.legH
  rw [SRA1.wk_sqrt ha x]
  field_simp
  ring

/-- the law term of L2 has derivative (a0 x/(a0 + |x|))/K at every real x. -/
lemma tv_law_hasDeriv {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (x : ℝ) :
    HasDerivAt (fun y => a0 ^ 2 / K * SRA1.legH (|y| / a0)) (a0 * x / (a0 + |x|) / K) x := by
  have h := (FPC1A5.Lgrad_hasDeriv ha hK x).add (((hasDerivAt_id' x).mul (hasDerivAt_id' x)).div_const (2 * K))
  have e : (fun y => a0 ^ 2 / K * SRA1.legH (|y| / a0)) = fun y => FPC1A5.Lgrad a0 K y + y * y / (2 * K) := by
    funext y; rw [tv_law_eq ha hK y]; ring
  rw [e]
  refine h.congr_deriv ?_
  unfold DRV1.muB
  have h1 : 0 < a0 + |x| := by positivity
  field_simp
  ring

lemma tv_law_cont {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) :
    Continuous (fun y => a0 ^ 2 / K * SRA1.legH (|y| / a0)) :=
  continuous_iff_continuousAt.2 fun x => (tv_law_hasDeriv ha hK x).continuousAt

lemma tv_flux_cont {a0 : ℝ} (ha : 0 < a0) : Continuous (fun y : ℝ => a0 * y / (a0 + |y|)) :=
  (continuous_const.mul continuous_id).div (continuous_const.add continuous_abs)
    fun y => (by positivity : (0:ℝ) < a0 + |y|).ne'

lemma tv_L2_cont {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (mu Lam : ℝ) {S : Set ℝ} {g1 g2 g3 g4 : ℝ → ℝ}
    (h1 : ContinuousOn g1 S) (h2 : ContinuousOn g2 S) (h3 : ContinuousOn g3 S) (h4 : ContinuousOn g4 S) :
    ContinuousOn (fun r => L2 a0 K mu Lam (g1 r) (g2 r) (g3 r) (g4 r)) S := by
  have hl : ContinuousOn (fun r => a0 ^ 2 / K * SRA1.legH (|g3 r| / a0)) S :=
    (tv_law_cont ha hK).comp_continuousOn h3
  unfold L2
  exact (((((h3.mul h4).neg.div_const K).add ((h4.pow 2).div_const _)).sub
    ((continuousOn_const.mul ((continuousOn_const.add h1).sub (continuousOn_const.mul h2))).div_const _)).add
    ((continuousOn_const.mul (h1.pow 2)).div_const _)).add hl

/-- the pointwise eps-derivative of the integrand of `dS` (fixed numbers in every slot). -/
lemma tv_pt {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (mu Lam p ψ q s a b c d ρ r ε : ℝ) :
    HasDerivAt (fun e => r ^ 2 * (L2 a0 K mu Lam (p + e * a) (ψ + e * b) (q + e * c) (s + e * d) - ρ * (p + e * a))
        - r ^ 2 * (L2 a0 K mu Lam p ψ q s - ρ * p))
      (r ^ 2 * ((-(Lam / (2 * K)) + mu ^ 2 * (p + ε * a) / K - ρ) * a + 3 * Lam / (2 * K) * b
        + (-(s + ε * d) + a0 * (q + ε * c) / (a0 + |q + ε * c|)) / K * c
        + ((s + ε * d) - (q + ε * c)) / K * d)) ε := by
  have hlaw : HasDerivAt (fun e => a0 ^ 2 / K * SRA1.legH (|q + e * c| / a0))
      (a0 * (q + ε * c) / (a0 + |q + ε * c|) / K * (1 * c)) ε :=
    HasDerivAt.comp (h₂ := fun y => a0 ^ 2 / K * SRA1.legH (|y| / a0)) (h := fun e => q + e * c) ε
      (tv_law_hasDeriv ha hK (q + ε * c)) (((hasDerivAt_id' ε).mul_const c).const_add q)
  have e1 : (fun e => r ^ 2 * (L2 a0 K mu Lam (p + e * a) (ψ + e * b) (q + e * c) (s + e * d) - ρ * (p + e * a))
        - r ^ 2 * (L2 a0 K mu Lam p ψ q s - ρ * p)) = fun e =>
      (r ^ 2 * (-(q * s) / K + s ^ 2 / (2 * K) - Lam * (1 + p - 3 * ψ) / (2 * K) + mu ^ 2 * p ^ 2 / (2 * K) - ρ * p)
        - r ^ 2 * (L2 a0 K mu Lam p ψ q s - ρ * p))
      + (r ^ 2 * (-(q * d + c * s) / K + s * d / K - Lam * (a - 3 * b) / (2 * K) + mu ^ 2 * p * a / K - ρ * a)) * e
      + (r ^ 2 * (-(c * d) / K + d ^ 2 / (2 * K) + mu ^ 2 * a ^ 2 / (2 * K))) * (e * e)
      + r ^ 2 * (a0 ^ 2 / K * SRA1.legH (|q + e * c| / a0)) := by
    funext e
    simp only [L2]
    ring
  rw [e1]
  have h := (((hasDerivAt_const ε (r ^ 2 * (-(q * s) / K + s ^ 2 / (2 * K) - Lam * (1 + p - 3 * ψ) / (2 * K)
      + mu ^ 2 * p ^ 2 / (2 * K) - ρ * p) - r ^ 2 * (L2 a0 K mu Lam p ψ q s - ρ * p))).add
    ((hasDerivAt_id' ε).const_mul (r ^ 2 * (-(q * d + c * s) / K + s * d / K - Lam * (a - 3 * b) / (2 * K)
      + mu ^ 2 * p * a / K - ρ * a)))).add
    (((hasDerivAt_id' ε).mul (hasDerivAt_id' ε)).const_mul
      (r ^ 2 * (-(c * d) / K + d ^ 2 / (2 * K) + mu ^ 2 * a ^ 2 / (2 * K))))).add (hlaw.const_mul (r ^ 2))
  refine h.congr_deriv ?_
  ring

/-- a function continuous on a compact Kc and zero off Kc is integrable. -/
lemma tv_int {Kc : Set ℝ} (hK : IsCompact Kc) {g : ℝ → ℝ} (hg : ContinuousOn g Kc)
    (h0 : ∀ r, r ∉ Kc → g r = 0) : Integrable g := by
  refine (integrableOn_iff_integrable_of_support_subset ?_).mp (hg.integrableOn_compact hK)
  intro r hr
  by_contra h
  exact hr (h0 r h)

/-- off the support set, a variation and its derivative vanish. -/
lemma tv_off {δ : ℝ → ℝ} {Kc : Set ℝ} (h : tsupport δ ⊆ Kc) {r : ℝ} (hr : r ∉ Kc) :
    δ r = 0 ∧ deriv δ r = 0 := by
  have hev : δ =ᶠ[nhds r] 0 := notMem_tsupport_iff_eventuallyEq.mp fun h' => hr (h h')
  refine ⟨hev.eq_of_nhds, ?_⟩
  rw [hev.deriv_eq]
  simp

/-- differentiation under the integral for an integrand supported in a compact Kc. -/
lemma tv_dint {Kc : Set ℝ} (hKc : IsCompact Kc) {f F' : ℝ → ℝ → ℝ}
    (hoff : ∀ ε r, r ∉ Kc → f ε r = 0) (hF'off : ∀ ε r, r ∉ Kc → F' ε r = 0)
    (hfc : ∀ ε, ContinuousOn (f ε) Kc) (hd : ∀ ε r, HasDerivAt (fun e => f e r) (F' ε r) ε)
    (hF'c : ContinuousOn (fun z : ℝ × ℝ => F' z.1 z.2) (Metric.closedBall 0 1 ×ˢ Kc)) :
    HasDerivAt (fun ε => ∫ r, f ε r) (∫ r, F' 0 r) 0 := by
  obtain ⟨M, hM⟩ := ((isCompact_closedBall (0:ℝ) 1).prod hKc).exists_bound_of_continuousOn hF'c
  have hF'0c : ContinuousOn (F' 0) Kc :=
    hF'c.comp (continuous_const.prodMk continuous_id).continuousOn (fun r hr => ⟨by simp, hr⟩)
  have hbound : Integrable (Kc.indicator fun _ => M) :=
    (continuousOn_const.integrableOn_compact hKc).integrable_indicator hKc.measurableSet
  have key := hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := volume) (F := f) (F' := F') (x₀ := 0)
    (bound := Kc.indicator fun _ => M) (Metric.ball_mem_nhds 0 one_pos)
    (Filter.Eventually.of_forall fun ε => (tv_int hKc (hfc ε) (fun r hr => hoff ε r hr)).aestronglyMeasurable)
    (tv_int hKc (hfc 0) (fun r hr => hoff 0 r hr))
    (tv_int hKc hF'0c (fun r hr => hF'off 0 r hr)).aestronglyMeasurable
    (Filter.Eventually.of_forall fun r ε hε => by
      by_cases hr : r ∈ Kc
      · rw [Set.indicator_of_mem hr]
        exact hM (ε, r) ⟨Metric.ball_subset_closedBall hε, hr⟩
      · rw [Set.indicator_of_notMem hr, hF'off ε r hr, norm_zero])
    hbound (Filter.Eventually.of_forall fun r ε _ => hd ε r)
  exact key.2

/-- the law's flux x -> a0 x/(a0 + |x|) has derivative a0^2/(a0 + |x|)^2 at every real x (branches x > 0, x < 0
and the two one-sided derivatives at 0). -/
lemma tv_flux_hasDeriv {a0 : ℝ} (ha : 0 < a0) (x : ℝ) :
    HasDerivAt (fun y => a0 * y / (a0 + |y|)) (a0 ^ 2 / (a0 + |x|) ^ 2) x := by
  have hd1 : ∀ z : ℝ, 0 ≤ z → HasDerivAt (fun y => a0 * y / (a0 + y)) (a0 ^ 2 / (a0 + |z|) ^ 2) z := by
    intro z hz
    have hne : a0 + z ≠ 0 := by positivity
    refine (((hasDerivAt_id' z).const_mul a0).div ((hasDerivAt_id' z).const_add a0) hne).congr_deriv ?_
    rw [abs_of_nonneg hz]; field_simp; ring
  have hd2 : ∀ z : ℝ, z ≤ 0 → HasDerivAt (fun y => a0 * y / (a0 - y)) (a0 ^ 2 / (a0 + |z|) ^ 2) z := by
    intro z hz
    have hne : a0 - z ≠ 0 := by linarith
    refine (((hasDerivAt_id' z).const_mul a0).div ((hasDerivAt_id' z).const_sub a0) hne).congr_deriv ?_
    rw [abs_of_nonpos hz, show a0 + -z = a0 - z by ring]; field_simp; ring
  rcases lt_trichotomy x 0 with hx | hx | hx
  · refine (hd2 x hx.le).congr_of_eventuallyEq ?_
    filter_upwards [gt_mem_nhds hx] with y hy
    rw [abs_of_neg hy, sub_eq_add_neg]
  · subst hx
    have w1 : HasDerivWithinAt (fun y => a0 * y / (a0 + |y|)) (a0 ^ 2 / (a0 + |0|) ^ 2) (Set.Ici 0) 0 :=
      (hd1 0 le_rfl).hasDerivWithinAt.congr (fun y hy => by rw [abs_of_nonneg (Set.mem_Ici.mp hy)])
        (by simp)
    have w2 : HasDerivWithinAt (fun y => a0 * y / (a0 + |y|)) (a0 ^ 2 / (a0 + |0|) ^ 2) (Set.Iic 0) 0 :=
      (hd2 0 le_rfl).hasDerivWithinAt.congr
        (fun y hy => by rw [abs_of_nonpos (Set.mem_Iic.mp hy), sub_eq_add_neg]) (by simp)
    have w := w2.union w1
    rw [Set.Iic_union_Ici] at w
    exact hasDerivWithinAt_univ.mp w
  · refine (hd1 x hx.le).congr_of_eventuallyEq ?_
    filter_upwards [lt_mem_nhds hx] with y hy
    rw [abs_of_pos hy]

/-- the law's flux is C^1 on R. -/
lemma tv_flux_C1 {a0 : ℝ} (ha : 0 < a0) : ContDiff ℝ 1 (fun y : ℝ => a0 * y / (a0 + |y|)) := by
  rw [contDiff_one_iff_deriv]
  refine ⟨fun x => (tv_flux_hasDeriv ha x).differentiableAt, ?_⟩
  have e : deriv (fun y : ℝ => a0 * y / (a0 + |y|)) = fun x => a0 ^ 2 / (a0 + |x|) ^ 2 :=
    funext fun x => (tv_flux_hasDeriv ha x).deriv
  rw [e]
  exact continuous_const.div ((continuous_const.add continuous_abs).pow 2)
    fun x => pow_ne_zero 2 (by positivity : (0:ℝ) < a0 + |x|).ne'

/-- the fundamental lemma on an open set of radii, for a density continuous there. -/
lemma tv_fund {U : Set ℝ} (hU : IsOpen U) {g : ℝ → ℝ} (hg : ContinuousOn g U)
    (h : ∀ φ : ℝ → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ → tsupport φ ⊆ U → ∫ x, φ x * g x = 0) :
    ∀ x ∈ U, g x = 0 := by
  intro x0 hx0
  have key : ∀ φ : ℝ → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ → tsupport φ ⊆ U → ∫ x, φ x • g x = 0 := by
    intro φ hφ hcs hsU
    simpa [smul_eq_mul] using h φ hφ hcs hsU
  have hae := hU.ae_eq_zero_of_integral_contDiff_smul_eq_zero (μ := volume)
    (hg.locallyIntegrableOn hU.measurableSet) key
  have hres : g =ᵐ[volume.restrict U] 0 := (ae_restrict_iff' hU.measurableSet).mpr hae
  exact Measure.eqOn_open_of_ae_eq hres hU hg continuousOn_const hx0

/-- the two Euler-Lagrange expressions are continuous on U for admissible data. -/
lemma tv_E_cont {a0 K : ℝ} (ha : 0 < a0) (mu Lam : ℝ) (hT : TData U Φ Ψ) (hρ : ContinuousOn ρ U) :
    ContinuousOn (EPhi a0 K mu Lam ρ Φ Ψ) U ∧ ContinuousOn (EPsi K Lam Φ Ψ) U := by
  have hU := hT.hU
  have cΦ : ContinuousOn Φ U := hT.Φ2.continuousOn
  have dΦ1 : ContDiffOn ℝ 1 (deriv Φ) U := hT.Φ2.deriv_of_isOpen hU (by norm_num)
  have dΨ1 : ContDiffOn ℝ 1 (deriv Ψ) U := hT.Ψ2.deriv_of_isOpen hU (by norm_num)
  have hJ1 : ContDiffOn ℝ 1 (fun t => t ^ 2 * (-deriv Ψ t + a0 * deriv Φ t / (a0 + |deriv Φ t|)) / K) U :=
    ((contDiffOn_id.pow 2).mul (dΨ1.neg.add ((tv_flux_C1 ha).comp_contDiffOn dΦ1))).div_const K
  have hJ2 : ContDiffOn ℝ 1 (fun t => t ^ 2 * (deriv Ψ t - deriv Φ t) / K) U :=
    ((contDiffOn_id.pow 2).mul (dΨ1.sub dΦ1)).div_const K
  refine ⟨?_, ?_⟩
  · unfold EPhi
    exact (hJ1.continuousOn_deriv_of_isOpen hU le_rfl).sub ((continuous_pow 2).continuousOn.mul
      (((continuousOn_const (c := -(Lam / (2 * K)))).add
        (((continuousOn_const (c := mu ^ 2)).mul cΦ).div_const K)).sub hρ))
  · unfold EPsi
    exact (hJ2.continuousOn_deriv_of_isOpen hU le_rfl).sub
      (((continuousOn_const (c := 3 * Lam)).mul (continuous_pow 2).continuousOn).div_const (2 * K))

/-- V1 (weak form): for Phi, Psi C^1 on open U, rho continuous on U and every admissible variation, the action
difference has derivative at eps = 0 equal to the integral of r^2 times the slot derivatives of L2 - rho phi against
dPhi, dPsi, dPhi', dPsi'. -/
theorem tvar_weak {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (mu Lam : ℝ) (hU : IsOpen U) (hΦ : ContDiffOn ℝ 1 Φ U)
    (hΨ : ContDiffOn ℝ 1 Ψ U) (hρ : ContinuousOn ρ U) {δΦ δΨ : ℝ → ℝ} {Kc : Set ℝ} (hv : TVar U δΦ δΨ Kc) :
    HasDerivAt (dS a0 K mu Lam ρ Φ Ψ δΦ δΨ)
      (∫ r, r ^ 2 * ((-(Lam / (2 * K)) + mu ^ 2 * Φ r / K - ρ r) * δΦ r + 3 * Lam / (2 * K) * δΨ r
        + (-deriv Ψ r + a0 * deriv Φ r / (a0 + |deriv Φ r|)) / K * deriv δΦ r
        + (deriv Ψ r - deriv Φ r) / K * deriv δΨ r)) 0 := by
  have cΦ := hΦ.continuousOn
  have cΨ := hΨ.continuousOn
  have cdΦ : ContinuousOn (deriv Φ) U := hΦ.continuousOn_deriv_of_isOpen hU le_rfl
  have cdΨ : ContinuousOn (deriv Ψ) U := hΨ.continuousOn_deriv_of_isOpen hU le_rfl
  have ca : Continuous δΦ := hv.cΦ.continuous
  have cb : Continuous δΨ := hv.cΨ.continuous
  have cc : Continuous (deriv δΦ) := hv.cΦ.continuous_deriv (by simp)
  have cd : Continuous (deriv δΨ) := hv.cΨ.continuous_deriv (by simp)
  have key := tv_dint hv.hK
    (f := fun ε r => r ^ 2 * (L2 a0 K mu Lam (Φ r + ε * δΦ r) (Ψ r + ε * δΨ r) (deriv Φ r + ε * deriv δΦ r)
          (deriv Ψ r + ε * deriv δΨ r) - ρ r * (Φ r + ε * δΦ r))
        - r ^ 2 * (L2 a0 K mu Lam (Φ r) (Ψ r) (deriv Φ r) (deriv Ψ r) - ρ r * Φ r))
    (F' := fun ε r => r ^ 2 * ((-(Lam / (2 * K)) + mu ^ 2 * (Φ r + ε * δΦ r) / K - ρ r) * δΦ r
        + 3 * Lam / (2 * K) * δΨ r
        + (-(deriv Ψ r + ε * deriv δΨ r) + a0 * (deriv Φ r + ε * deriv δΦ r) / (a0 + |deriv Φ r + ε * deriv δΦ r|))
          / K * deriv δΦ r
        + ((deriv Ψ r + ε * deriv δΨ r) - (deriv Φ r + ε * deriv δΦ r)) / K * deriv δΨ r))
    (fun ε r hr => by
      obtain ⟨h1, h2⟩ := tv_off hv.sΦ hr
      obtain ⟨h3, h4⟩ := tv_off hv.sΨ hr
      simp only [h1, h2, h3, h4, mul_zero, add_zero, sub_self])
    (fun ε r hr => by
      obtain ⟨h1, h2⟩ := tv_off hv.sΦ hr
      obtain ⟨h3, h4⟩ := tv_off hv.sΨ hr
      simp only [h1, h2, h3, h4, mul_zero, add_zero])
    (fun ε => by
      have g1 : ContinuousOn (fun r => Φ r + ε * δΦ r) U := cΦ.add (continuousOn_const.mul ca.continuousOn)
      have g2 : ContinuousOn (fun r => Ψ r + ε * δΨ r) U := cΨ.add (continuousOn_const.mul cb.continuousOn)
      have g3 : ContinuousOn (fun r => deriv Φ r + ε * deriv δΦ r) U :=
        cdΦ.add (continuousOn_const.mul cc.continuousOn)
      have g4 : ContinuousOn (fun r => deriv Ψ r + ε * deriv δΨ r) U :=
        cdΨ.add (continuousOn_const.mul cd.continuousOn)
      exact ((((continuous_pow 2).continuousOn.mul ((tv_L2_cont ha hK mu Lam g1 g2 g3 g4).sub (hρ.mul g1))).sub
        ((continuous_pow 2).continuousOn.mul ((tv_L2_cont ha hK mu Lam cΦ cΨ cdΦ cdΨ).sub (hρ.mul cΦ))))).mono
        hv.hKU)
    (fun ε r => tv_pt ha hK mu Lam (Φ r) (Ψ r) (deriv Φ r) (deriv Ψ r) (δΦ r) (δΨ r) (deriv δΦ r) (deriv δΨ r)
      (ρ r) r ε)
    (by
      have p2 : ∀ {g : ℝ → ℝ}, ContinuousOn g U →
          ContinuousOn (fun z : ℝ × ℝ => g z.2) (Metric.closedBall 0 1 ×ˢ Kc) :=
        fun hg => hg.comp continuous_snd.continuousOn (fun z hz => hv.hKU hz.2)
      have q2 : ∀ {g : ℝ → ℝ}, Continuous g →
          ContinuousOn (fun z : ℝ × ℝ => g z.2) (Metric.closedBall 0 1 ×ˢ Kc) :=
        fun hg => (hg.comp continuous_snd).continuousOn
      have e1 : ContinuousOn (fun z : ℝ × ℝ => z.1) (Metric.closedBall 0 1 ×ˢ Kc) := continuous_fst.continuousOn
      have r1 : ContinuousOn (fun z : ℝ × ℝ => z.2) (Metric.closedBall 0 1 ×ˢ Kc) := continuous_snd.continuousOn
      have gq : ContinuousOn (fun z : ℝ × ℝ => deriv Φ z.2 + z.1 * deriv δΦ z.2) (Metric.closedBall 0 1 ×ˢ Kc) :=
        (p2 cdΦ).add (e1.mul (q2 cc))
      have gs : ContinuousOn (fun z : ℝ × ℝ => deriv Ψ z.2 + z.1 * deriv δΨ z.2) (Metric.closedBall 0 1 ×ˢ Kc) :=
        (p2 cdΨ).add (e1.mul (q2 cd))
      have gfl : ContinuousOn (fun z : ℝ × ℝ => a0 * (deriv Φ z.2 + z.1 * deriv δΦ z.2) /
          (a0 + |deriv Φ z.2 + z.1 * deriv δΦ z.2|)) (Metric.closedBall 0 1 ×ˢ Kc) :=
        (tv_flux_cont ha).comp_continuousOn gq
      have X0 := ((continuousOn_const (c := mu ^ 2)).mul ((p2 cΦ).add (e1.mul (q2 ca)))).div_const K
      have X1 := (((continuousOn_const (c := -(Lam / (2 * K)))).add X0).sub (p2 hρ)).mul (q2 ca)
      have X2 := (continuousOn_const (c := 3 * Lam / (2 * K))).mul (q2 cb)
      have X3 := ((gs.neg.add gfl).div_const K).mul (q2 cc)
      have X4 := ((gs.sub gq).div_const K).mul (q2 cd)
      exact (r1.pow 2).mul (((X1.add X2).add X3).add X4))
  simp only [zero_mul, add_zero] at key
  exact key

/-- V2 (strong form): for admissible (C^2) data, rho continuous on U and every admissible variation, the derivative
at eps = 0 is -integral (EPhi dPhi + EPsi dPsi). -/
theorem tvar_value {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (mu Lam : ℝ) (hT : TData U Φ Ψ) (hρ : ContinuousOn ρ U)
    {δΦ δΨ : ℝ → ℝ} {Kc : Set ℝ} (hv : TVar U δΦ δΨ Kc) :
    HasDerivAt (dS a0 K mu Lam ρ Φ Ψ δΦ δΨ)
      (-∫ r, (EPhi a0 K mu Lam ρ Φ Ψ r * δΦ r + EPsi K Lam Φ Ψ r * δΨ r)) 0 := by
  have hU := hT.hU
  have hΦ1 : ContDiffOn ℝ 1 Φ U := hT.Φ2.of_le (by norm_num)
  have hΨ1 : ContDiffOn ℝ 1 Ψ U := hT.Ψ2.of_le (by norm_num)
  have hw := tvar_weak ha hK mu Lam hU hΦ1 hΨ1 hρ hv
  have dΦ1 : ContDiffOn ℝ 1 (deriv Φ) U := hT.Φ2.deriv_of_isOpen hU (by norm_num)
  have dΨ1 : ContDiffOn ℝ 1 (deriv Ψ) U := hT.Ψ2.deriv_of_isOpen hU (by norm_num)
  have hJ1 : ContDiffOn ℝ 1 (fun t => t ^ 2 * (-deriv Ψ t + a0 * deriv Φ t / (a0 + |deriv Φ t|)) / K) U :=
    ((contDiffOn_id.pow 2).mul (dΨ1.neg.add ((tv_flux_C1 ha).comp_contDiffOn dΦ1))).div_const K
  have hJ2 : ContDiffOn ℝ 1 (fun t => t ^ 2 * (deriv Ψ t - deriv Φ t) / K) U :=
    ((contDiffOn_id.pow 2).mul (dΨ1.sub dΦ1)).div_const K
  unfold EPhi EPsi
  set JΦ : ℝ → ℝ := fun t => t ^ 2 * (-deriv Ψ t + a0 * deriv Φ t / (a0 + |deriv Φ t|)) / K with hJΦ
  set JΨ : ℝ → ℝ := fun t => t ^ 2 * (deriv Ψ t - deriv Φ t) / K with hJΨ
  have cΦ := hΦ1.continuousOn
  have ca : Continuous δΦ := hv.cΦ.continuous
  have cb : Continuous δΨ := hv.cΨ.continuous
  have cc : Continuous (deriv δΦ) := hv.cΦ.continuous_deriv (by simp)
  have cd : Continuous (deriv δΨ) := hv.cΨ.continuous_deriv (by simp)
  have cJ1 := hJ1.continuousOn
  have cJ2 := hJ2.continuousOn
  have cJ1' : ContinuousOn (deriv JΦ) U := hJ1.continuousOn_deriv_of_isOpen hU le_rfl
  have cJ2' : ContinuousOn (deriv JΨ) U := hJ2.continuousOn_deriv_of_isOpen hU le_rfl
  have dJ1 : ∀ x ∈ U, HasDerivAt JΦ (deriv JΦ x) x := fun x hx =>
    ((hJ1.differentiableOn one_ne_zero).differentiableAt (hU.mem_nhds hx)).hasDerivAt
  have dJ2 : ∀ x ∈ U, HasDerivAt JΨ (deriv JΨ x) x := fun x hx =>
    ((hJ2.differentiableOn one_ne_zero).differentiableAt (hU.mem_nhds hx)).hasDerivAt
  have offΦ : ∀ r, r ∉ Kc → δΦ r = 0 ∧ deriv δΦ r = 0 := fun r hr => tv_off hv.sΦ hr
  have offΨ : ∀ r, r ∉ Kc → δΨ r = 0 ∧ deriv δΨ r = 0 := fun r hr => tv_off hv.sΨ hr
  -- the five integrable pieces
  have cA : ContinuousOn (fun r => r ^ 2 * (-(Lam / (2 * K)) + mu ^ 2 * Φ r / K - ρ r) * δΦ r
      + 3 * Lam * r ^ 2 / (2 * K) * δΨ r) U :=
    (((continuous_pow 2).continuousOn.mul (((continuousOn_const (c := -(Lam / (2 * K)))).add
      (((continuousOn_const (c := mu ^ 2)).mul cΦ).div_const K)).sub hρ)).mul ca.continuousOn).add
      ((((continuousOn_const (c := 3 * Lam)).mul (continuous_pow 2).continuousOn).div_const (2 * K)).mul
        cb.continuousOn)
  have iA : Integrable (fun r => r ^ 2 * (-(Lam / (2 * K)) + mu ^ 2 * Φ r / K - ρ r) * δΦ r
      + 3 * Lam * r ^ 2 / (2 * K) * δΨ r) :=
    tv_int hv.hK (cA.mono hv.hKU) fun r hr => by simp [(offΦ r hr).1, (offΨ r hr).1]
  have iJ1 : Integrable (fun r => JΦ r * deriv δΦ r) :=
    tv_int hv.hK ((cJ1.mul cc.continuousOn).mono hv.hKU) fun r hr => by simp [(offΦ r hr).2]
  have iJ2 : Integrable (fun r => JΨ r * deriv δΨ r) :=
    tv_int hv.hK ((cJ2.mul cd.continuousOn).mono hv.hKU) fun r hr => by simp [(offΨ r hr).2]
  have iD1 : Integrable (fun r => deriv JΦ r * δΦ r) :=
    tv_int hv.hK ((cJ1'.mul ca.continuousOn).mono hv.hKU) fun r hr => by simp [(offΦ r hr).1]
  have iD2 : Integrable (fun r => deriv JΨ r * δΨ r) :=
    tv_int hv.hK ((cJ2'.mul cb.continuousOn).mono hv.hKU) fun r hr => by simp [(offΨ r hr).1]
  have iP1 : Integrable (fun r => JΦ r * δΦ r) :=
    tv_int hv.hK ((cJ1.mul ca.continuousOn).mono hv.hKU) fun r hr => by simp [(offΦ r hr).1]
  have iP2 : Integrable (fun r => JΨ r * δΨ r) :=
    tv_int hv.hK ((cJ2.mul cb.continuousOn).mono hv.hKU) fun r hr => by simp [(offΨ r hr).1]
  have iAD : Integrable (fun r => r ^ 2 * (-(Lam / (2 * K)) + mu ^ 2 * Φ r / K - ρ r) * δΦ r + 3 * Lam * r ^ 2 / (2 * K) * δΨ r - deriv JΦ r * δΦ r) := iA.sub iD1
  have iAJ : Integrable (fun r => r ^ 2 * (-(Lam / (2 * K)) + mu ^ 2 * Φ r / K - ρ r) * δΦ r + 3 * Lam * r ^ 2 / (2 * K) * δΨ r + JΦ r * deriv δΦ r) := iA.add iJ1
  -- integration by parts of the two flux terms
  have ibp1 : ∫ r, JΦ r * deriv δΦ r = -∫ r, deriv JΦ r * δΦ r :=
    integral_mul_deriv_eq_deriv_mul_of_integrable (fun x hx => dJ1 x (hv.hKU (hv.sΦ hx)))
      (fun x _ => (hv.cΦ.differentiable (by simp) x).hasDerivAt) iJ1 iD1 iP1
  have ibp2 : ∫ r, JΨ r * deriv δΨ r = -∫ r, deriv JΨ r * δΨ r :=
    integral_mul_deriv_eq_deriv_mul_of_integrable (fun x hx => dJ2 x (hv.hKU (hv.sΨ hx)))
      (fun x _ => (hv.cΨ.differentiable (by simp) x).hasDerivAt) iJ2 iD2 iP2
  convert hw using 1
  calc -∫ r, ((deriv JΦ r - r ^ 2 * (-(Lam / (2 * K)) + mu ^ 2 * Φ r / K - ρ r)) * δΦ r
          + (deriv JΨ r - 3 * Lam * r ^ 2 / (2 * K)) * δΨ r)
      = ∫ r, ((r ^ 2 * (-(Lam / (2 * K)) + mu ^ 2 * Φ r / K - ρ r) * δΦ r + 3 * Lam * r ^ 2 / (2 * K) * δΨ r)
          - deriv JΦ r * δΦ r) - deriv JΨ r * δΨ r := by
        rw [← integral_neg]; congr 1; funext r; ring
    _ = (∫ r, (r ^ 2 * (-(Lam / (2 * K)) + mu ^ 2 * Φ r / K - ρ r) * δΦ r + 3 * Lam * r ^ 2 / (2 * K) * δΨ r))
          - (∫ r, deriv JΦ r * δΦ r) - ∫ r, deriv JΨ r * δΨ r := by
        rw [integral_sub iAD iD2, integral_sub iA iD1]
    _ = (∫ r, (r ^ 2 * (-(Lam / (2 * K)) + mu ^ 2 * Φ r / K - ρ r) * δΦ r + 3 * Lam * r ^ 2 / (2 * K) * δΨ r))
          + (∫ r, JΦ r * deriv δΦ r) + ∫ r, JΨ r * deriv δΨ r := by
        rw [ibp1, ibp2]; ring
    _ = _ := by
        rw [← integral_add iA iJ1, ← integral_add iAJ iJ2]
        congr 1; funext r
        simp only [hJΦ, hJΨ]
        ring

/-- V3 (main of block 4): stationary under every admissible variation iff both equations hold on U. -/
theorem tvar_equations {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (mu Lam : ℝ) (hT : TData U Φ Ψ)
    (hρ : ContinuousOn ρ U) :
    (∀ (δΦ δΨ : ℝ → ℝ) (Kc : Set ℝ), TVar U δΦ δΨ Kc → HasDerivAt (dS a0 K mu Lam ρ Φ Ψ δΦ δΨ) 0 0) ↔
      ∀ r ∈ U, EPhi a0 K mu Lam ρ Φ Ψ r = 0 ∧ EPsi K Lam Φ Ψ r = 0 := by
  obtain ⟨cE1, cE2⟩ := tv_E_cont (K := K) ha mu Lam hT hρ
  constructor
  · intro hall
    have h1 : ∀ r ∈ U, EPhi a0 K mu Lam ρ Φ Ψ r = 0 := tv_fund hT.hU cE1 fun φ hφ hcs hsU => by
      have hv : TVar U φ (fun _ => 0) (tsupport φ) := ⟨hφ, contDiff_const, hcs, hsU, subset_rfl, by simp⟩
      have h := (tvar_value ha hK mu Lam hT hρ hv).unique (hall _ _ _ hv)
      simp only [mul_zero, add_zero, neg_eq_zero] at h
      rw [← h]; congr 1; funext x; ring
    have h2 : ∀ r ∈ U, EPsi K Lam Φ Ψ r = 0 := tv_fund hT.hU cE2 fun φ hφ hcs hsU => by
      have hv : TVar U (fun _ => 0) φ (tsupport φ) := ⟨contDiff_const, hφ, hcs, hsU, by simp, subset_rfl⟩
      have h := (tvar_value ha hK mu Lam hT hρ hv).unique (hall _ _ _ hv)
      simp only [mul_zero, zero_add, neg_eq_zero] at h
      rw [← h]; congr 1; funext x; ring
    intro r hr
    simp [h1 r hr, h2 r hr]
  · intro hE δΦ δΨ Kc hv
    have h := tvar_value ha hK mu Lam hT hρ hv
    have hz : ∀ r, EPhi a0 K mu Lam ρ Φ Ψ r * δΦ r + EPsi K Lam Φ Ψ r * δΨ r = 0 := by
      intro r
      by_cases hr : r ∈ U
      · have hEr := hE r hr
        simp [hEr]
      · have hrK : r ∉ Kc := fun h' => hr (hv.hKU h')
        simp [(tv_off hv.sΦ hrK).1, (tv_off hv.sΨ hrK).1]
    simp only [hz, integral_zero, neg_zero] at h
    exact h

/-- V4 (witness): at any point of an open U the class TVar has a member non-zero in both slots there. -/
theorem tvar_nontrivial (hU : IsOpen U) {r0 : ℝ} (hr0 : r0 ∈ U) :
    ∃ (δΦ δΨ : ℝ → ℝ) (Kc : Set ℝ), TVar U δΦ δΨ Kc ∧ δΦ r0 ≠ 0 ∧ δΨ r0 ≠ 0 := by
  obtain ⟨f, hfs, hfc, hfd, -, hf1⟩ := exists_contDiff_tsupport_subset (n := ⊤) (hU.mem_nhds hr0)
  exact ⟨f, f, tsupport f, ⟨hfd, hfd, hfc.isCompact, hfs, subset_rfl, subset_rfl⟩, by simp [hf1], by simp [hf1]⟩

/-- V5 (witness): V3 is not vacuous: Phi = Psi = 0, rho = 0, a0 = K = mu = Lam = 1 on r > 0 is not stationary
(EPsi = -3 r^2/2 there). -/
theorem tvar_not_stationary :
    ¬ ∀ (δΦ δΨ : ℝ → ℝ) (Kc : Set ℝ), TVar (Ioi 0) δΦ δΨ Kc →
      HasDerivAt (dS 1 1 1 1 (fun _ => 0) (fun _ => 0) (fun _ => 0) δΦ δΨ) 0 0 := by
  intro hall
  obtain ⟨f, hfs, hfc, hfd, hfr, hf1⟩ := exists_contDiff_tsupport_subset (n := ⊤) (x := (1:ℝ))
    (Ioi_mem_nhds one_pos)
  have hv : TVar (Ioi 0) (fun _ => 0) f (tsupport f) :=
    ⟨contDiff_const, hfd, hfc.isCompact, hfs, by simp, subset_rfl⟩
  have hw := tvar_weak (U := Ioi 0) (Φ := fun _ => 0) (Ψ := fun _ => 0) (ρ := fun _ => 0) one_pos one_pos 1 1
    isOpen_Ioi contDiffOn_const contDiffOn_const continuousOn_const hv
  have h0 := hw.unique (hall _ _ _ hv)
  have hpos : 0 < ∫ r, 3 / 2 * (r ^ 2 * f r) := by
    refine Continuous.integral_pos_of_hasCompactSupport_nonneg_nonzero (x := 1)
      (continuous_const.mul ((continuous_pow 2).mul hfd.continuous)) ?_ ?_ (by simp [hf1])
    · exact hfc.mono (Function.support_subset_iff'.mpr fun r hr => by simp [Function.notMem_support.mp hr])
    · exact fun r => mul_nonneg (by norm_num) (mul_nonneg (sq_nonneg r) (hfr (Set.mem_range_self r)).1)
  refine hpos.ne' (Eq.trans ?_ h0)
  congr 1
  funext r
  simp
  ring

end TPS1
end
