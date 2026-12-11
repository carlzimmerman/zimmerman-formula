import HIL1_Pointwise

/-!
# HIL1_Main: Hilbert's variation on a chart of R^4 (H1, H2) and the regularity exports

Lane HIL1 (Hilbert's variation, Carroll gr-qc/9712019v1 eqs. (4.65)-(4.66), in Lean). For a smooth background
inverse metric on an open chart domain U and a smooth symmetric variation supported in a compact Kc inside U, the
action difference dS(eps) = int (L(G + eps dG) - L(G)) d^4x has derivative at eps = 0 equal to
int sqrt(-g)(G_mn - ... + Lam g_mn) dG^mn/(4K) d^4x (H2). Ingredients: H1 (module `HIL1_Pointwise`); locality (off Kc
the varied geometry equals the background near the point); a window [-e0, e0] x Kc inside the open set where the
varied field is a metric (tube lemma); a uniform bound on the eps-derivative there (joint smoothness, compactness);
differentiation under the integral (`hasDerivAt_integral_of_dominated_loc_of_deriv_le`); the integral of each
coordinate derivative of the compactly supported C^1 flux is zero.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
-/

noncomputable section
namespace HIL1
open BHS1.A5 BHS1.A6
open scoped ContDiff

/-! ## locality -/

section locality
variable {G1 G2 : Field} {x : X}

lemma GamG_ev (h : ∀ a b, G1 a b =ᶠ[nhds x] G2 a b) (a b c : Fin 4) :
    GamG G1 a b c =ᶠ[nhds x] GamG G2 a b c := by
  have he : ∀ᶠ y in nhds x, ∀ a b, G1 a b y = G2 a b y :=
    Filter.eventually_all.2 fun a => Filter.eventually_all.2 fun b => h a b
  have hm : ∀ᶠ y in nhds x, mat G1 y = mat G2 y := he.mono fun y hy => funext fun a => funext fun b => hy a b
  have hl : ∀ a b, low G1 a b =ᶠ[nhds x] low G2 a b := fun a b => hm.mono fun y hy => by
    show gl (mat G1 y) a b = gl (mat G2 y) a b
    rw [hy]
  have hp : ∀ᶠ y in nhds x, ∀ i a b, pd i (low G1 a b) y = pd i (low G2 a b) y :=
    Filter.eventually_all.2 fun i => Filter.eventually_all.2 fun a => Filter.eventually_all.2 fun b =>
      pd_ev' (hl a b) i
  filter_upwards [hp, he] with y hy1 hy2
  simp only [GamG, hy1, hy2]

lemma RicG_ev (h : ∀ a b, G1 a b =ᶠ[nhds x] G2 a b) (b c : Fin 4) :
    RicG G1 b c =ᶠ[nhds x] RicG G2 b c := by
  have hΓ : ∀ᶠ y in nhds x, ∀ a b c, GamG G1 a b c y = GamG G2 a b c y :=
    Filter.eventually_all.2 fun a => Filter.eventually_all.2 fun b => Filter.eventually_all.2 fun c =>
      GamG_ev h a b c
  have hp : ∀ᶠ y in nhds x, ∀ i a b c, pd i (GamG G1 a b c) y = pd i (GamG G2 a b c) y :=
    Filter.eventually_all.2 fun i => Filter.eventually_all.2 fun a => Filter.eventually_all.2 fun b =>
      Filter.eventually_all.2 fun c => pd_ev' (GamG_ev h a b c) i
  filter_upwards [hΓ, hp] with y hy1 hy2
  simp only [RicG, hy1, hy2]

lemma LEH_eq_of_ev (h : ∀ a b, G1 a b =ᶠ[nhds x] G2 a b) (Lam K : ℝ) : LEH Lam K G1 x = LEH Lam K G2 x := by
  have he : ∀ a b, G1 a b x = G2 a b x := fun a b => (h a b).self_of_nhds
  have hr : ∀ b c, RicG G1 b c x = RicG G2 b c x := fun b c => (RicG_ev h b c).self_of_nhds
  have hm : mat G1 x = mat G2 x := funext fun a => funext fun b => he a b
  simp only [LEH, RsG, sq, hm, he, hr]

end locality

section main
variable {U Kc : Set X} {Gf dG : Field}

lemma dG_off (hV : Variation U dG Kc) {x : X} (hx : x ∉ Kc) (a b : Fin 4) : dG a b x = 0 :=
  image_eq_zero_of_notMem_tsupport fun h => hx (hV.supp a b h)

lemma vary_off (hV : Variation U dG Kc) {x : X} (hx : x ∉ Kc) (ε : ℝ) (a b : Fin 4) :
    vary Gf dG ε a b =ᶠ[nhds x] Gf a b := by
  have hz : dG a b =ᶠ[nhds x] 0 := notMem_tsupport_iff_eventuallyEq.mp fun h => hx (hV.supp a b h)
  filter_upwards [hz] with y hy
  show Gf a b y + ε * dG a b y = Gf a b y
  rw [hy]; simp

lemma LEH_off (hV : Variation U dG Kc) {x : X} (hx : x ∉ Kc) (Lam K ε : ℝ) :
    LEH Lam K (vary Gf dG ε) x = LEH Lam K Gf x :=
  LEH_eq_of_ev (vary_off hV hx ε) Lam K

lemma dGam_off (hV : Variation U dG Kc) {x : X} (hx : x ∉ Kc) (a b c : Fin 4) : dGam Gf dG a b c x = 0 := by
  have h : (fun ε => GamG (vary Gf dG ε) a b c x) = fun _ => GamG Gf a b c x :=
    funext fun ε => (GamG_ev (vary_off hV hx ε) a b c).self_of_nhds
  show deriv (fun ε => GamG (vary Gf dG ε) a b c x) 0 = 0
  rw [h]; exact deriv_const _ _

lemma flux_off (hV : Variation U dG Kc) {x : X} (hx : x ∉ Kc) (K : ℝ) (a : Fin 4) : flux K Gf dG a x = 0 := by
  simp [flux, dGam_off hV hx]

lemma flux_supp (hV : Variation U dG Kc) (K : ℝ) (a : Fin 4) : tsupport (flux K Gf dG a) ⊆ Kc := by
  refine closure_minimal (fun y hy => ?_) hV.hK.isClosed
  by_contra hyK
  exact hy (flux_off hV hyK K a)

lemma flux_cd (hB : Background U Gf) (hV : Variation U dG Kc) (K : ℝ) (a : Fin 4) :
    ContDiffOn ℝ ∞ (flux K Gf dG a) U := by
  have h1 : ContDiffOn ℝ ∞ (fun y => sq Gf y * ((∑ b, ∑ c, Gf b c y * dGam Gf dG a b c y) -
      ∑ b, ∑ c, Gf a b y * dGam Gf dG c c b y) / (4 * K)) U :=
    ((sq_cd hB).mul ((ContDiffOn.sum fun b _ => ContDiffOn.sum fun c _ =>
        (hB.smooth b c).mul (dGam_cd hB hV a b c)).sub
      (ContDiffOn.sum fun b _ => ContDiffOn.sum fun c _ => (hB.smooth a b).mul (dGam_cd hB hV c c b)))).div_const _
  exact h1

lemma tsupport_pd_sub {J : X → ℝ} (hK : IsClosed Kc) (h : tsupport J ⊆ Kc) (b : Fin 4) :
    tsupport (fun y => pd b J y) ⊆ Kc := by
  refine closure_minimal (fun y hy => ?_) hK
  by_contra hyK
  exact hy (pd_zero_of_ev (notMem_tsupport_iff_eventuallyEq.mp fun h' => hyK (h h')) b)

lemma pd_flux_off (hV : Variation U dG Kc) {x : X} (hx : x ∉ Kc) (K : ℝ) (a : Fin 4) :
    pd a (flux K Gf dG a) x = 0 :=
  pd_zero_of_ev (notMem_tsupport_iff_eventuallyEq.mp fun h => hx (flux_supp hV K a h)) a

lemma pd_flux_cont (hB : Background U Gf) (hV : Variation U dG Kc) (K : ℝ) (a : Fin 4) :
    Continuous (fun y => pd a (flux K Gf dG a) y) :=
  (pd_contDiffOn hB.hU (flux_cd hB hV K a) a).continuousOn.continuous_of_tsupport_subset hB.hU
    ((tsupport_pd_sub hV.hK.isClosed (flux_supp hV K a) a).trans hV.hKU)

lemma ein_cont (hB : Background U Gf) (hV : Variation U dG Kc) (Lam K : ℝ) :
    Continuous (fun x => ∑ m, ∑ n, sq Gf x * EinG Gf Lam m n x / (4 * K) * dG m n x) := by
  have hco : ContinuousOn (fun x => ∑ m, ∑ n, sq Gf x * EinG Gf Lam m n x / (4 * K) * dG m n x) U :=
    continuousOn_finsetSum _ fun m _ => continuousOn_finsetSum _ fun n _ =>
      (((sq_cd hB).continuousOn.mul (EinG_cd hB Lam m n).continuousOn).div_const _).mul
        (hV.smooth m n).continuous.continuousOn
  refine hco.continuous_of_tsupport_subset hB.hU (Set.Subset.trans ?_ hV.hKU)
  refine closure_minimal (fun y hy => ?_) hV.hK.isClosed
  by_contra hyK
  apply hy
  simp [dG_off hV hyK]

lemma ein_supp (hV : Variation U dG Kc) (Lam K : ℝ) :
    tsupport (fun x => ∑ m, ∑ n, sq Gf x * EinG Gf Lam m n x / (4 * K) * dG m n x) ⊆ Kc := by
  refine closure_minimal (fun y hy => ?_) hV.hK.isClosed
  by_contra hyK
  apply hy
  simp [dG_off hV hyK]

/-- the window: a closed eps-interval times Kc inside the open set where G + eps dG is a metric on U. -/
lemma vary_window (hB : Background U Gf) (hV : Variation U dG Kc) :
    ∃ e0 > 0, ∀ ε, |ε| ≤ e0 → ∀ x ∈ Kc, (ε, x) ∈ VW U Gf dG := by
  have hF := vary_fam hB hV.smooth
  have hev : ∀ᶠ ε in nhds (0:ℝ), ∀ x ∈ Kc, (ε, x) ∈ VW U Gf dG :=
    hV.hK.eventually_forall_of_forall_eventually fun x hx =>
      (hF.hW.eventually_mem (mem_VW_zero hB (hV.hKU hx))).mono fun z hz => by exact hz
  obtain ⟨e, he, h⟩ := Metric.eventually_nhds_iff.mp hev
  refine ⟨e / 2, by positivity, fun ε hε x hx => h ?_ x hx⟩
  rw [Real.dist_eq, sub_zero]; linarith

/-- **H2 (Hilbert's variation, (4.66) with the Lambda term of (4.65)).** -/
theorem hilbert_variation (hB : Background U Gf) (hV : Variation U dG Kc) (Lam K : ℝ) :
    HasDerivAt (dS Lam K Gf dG) (∫ x, ∑ m, ∑ n, sq Gf x * EinG Gf Lam m n x / (4 * K) * dG m n x) 0 := by
  have hU := hB.hU
  have hF := vary_fam hB hV.smooth
  obtain ⟨e0, he0, hwin⟩ := vary_window hB hV
  have hoff : ∀ x, x ∉ Kc → ∀ ε, LEH Lam K (vary Gf dG ε) x - LEH Lam K Gf x = 0 := fun x hx ε => by
    rw [LEH_off hV hx Lam K ε, sub_self]
  have hfun_off : ∀ x, x ∉ Kc → (fun t => LEH Lam K (vary Gf dG t) x - LEH Lam K Gf x) = fun _ => 0 :=
    fun x hx => funext (hoff x hx)
  -- uniform bound of the eps-derivative on the window
  have hsub : Metric.closedBall (0:ℝ) e0 ×ˢ Kc ⊆ VW U Gf dG := by
    rintro ⟨ε, x⟩ ⟨hε, hx⟩
    refine hwin ε ?_ x hx
    rw [Metric.mem_closedBall, Real.dist_eq, sub_zero] at hε; exact hε
  have hΨ : ContinuousOn (fun q : ℝ × X => deriv (fun t => LEH Lam K (vary Gf dG t) q.2) q.1) (VW U Gf dG) :=
    fun q hq => (JS_deriv hF.hW (fam_LEH hF Lam K) q hq).continuousAt.continuousWithinAt
  obtain ⟨C, hC⟩ := ((isCompact_closedBall (0:ℝ) e0).prod hV.hK).exists_bound_of_continuousOn (hΨ.mono hsub)
  have hball : ∀ ε ∈ Metric.ball (0:ℝ) e0, |ε| ≤ e0 := fun ε hε => by
    rw [Metric.mem_ball, Real.dist_eq, sub_zero] at hε; exact hε.le
  -- pointwise differentiability and the value at 0
  have hdiff : ∀ x, ∀ ε ∈ Metric.ball (0:ℝ) e0,
      DifferentiableAt ℝ (fun t => LEH Lam K (vary Gf dG t) x - LEH Lam K Gf x) ε := by
    intro x ε hε
    by_cases hx : x ∈ Kc
    · exact (JS_hasDerivAt (fam_LEH hF Lam K) (hwin ε (hball ε hε) x hx)).differentiableAt.sub_const _
    · rw [hfun_off x hx]; exact differentiableAt_const _
  have hderiv_off : ∀ x, x ∉ Kc → ∀ ε, deriv (fun t => LEH Lam K (vary Gf dG t) x - LEH Lam K Gf x) ε = 0 := by
    intro x hx ε
    rw [hfun_off x hx]; exact deriv_const _ _
  have hT : ∀ x, deriv (fun t => LEH Lam K (vary Gf dG t) x - LEH Lam K Gf x) 0 =
      (∑ m, ∑ n, sq Gf x * EinG Gf Lam m n x / (4 * K) * dG m n x) + ∑ a, pd a (flux K Gf dG a) x := by
    intro x
    by_cases hx : x ∈ Kc
    · rw [deriv_sub_const]; exact (first_variation_density hB hV Lam K (hV.hKU hx)).deriv
    · rw [hderiv_off x hx 0]
      simp [dG_off hV hx, pd_flux_off hV hx]
  have hEc := ein_cont hB hV Lam K
  have hTc : Continuous (fun x => (∑ m, ∑ n, sq Gf x * EinG Gf Lam m n x / (4 * K) * dG m n x) +
      ∑ a, pd a (flux K Gf dG a) x) :=
    hEc.add (continuous_finsetSum _ fun a _ => pd_flux_cont hB hV K a)
  -- measurability of the integrands near 0
  have hFcont : ∀ ε, |ε| ≤ e0 → Continuous (fun x => LEH Lam K (vary Gf dG ε) x - LEH Lam K Gf x) := by
    intro ε hε
    have hO : IsOpen {y : X | (ε, y) ∈ VW U Gf dG} := hF.hW.preimage (continuous_const.prodMk continuous_id)
    have hco : ContinuousOn (fun x => LEH Lam K (vary Gf dG ε) x - LEH Lam K Gf x) {y : X | (ε, y) ∈ VW U Gf dG} :=
      (JS_slice (fam_LEH hF Lam K) (ε0 := ε) (O := {y : X | (ε, y) ∈ VW U Gf dG}) (fun y hy => hy)).continuousOn.sub
        ((LEH_cd hB Lam K).continuousOn.mono fun y hy => hy.1)
    refine hco.continuous_of_tsupport_subset hO ?_
    refine (closure_minimal (fun y hy => ?_) hV.hK.isClosed).trans fun y hy => hwin ε hε y hy
    by_contra hyK
    exact hy (hoff y hyK ε)
  have hmeas : ∀ᶠ ε in nhds (0:ℝ),
      MeasureTheory.AEStronglyMeasurable (fun x => LEH Lam K (vary Gf dG ε) x - LEH Lam K Gf x) :=
    Filter.eventually_of_mem (Metric.ball_mem_nhds 0 he0) fun ε hε => (hFcont ε (hball ε hε)).aestronglyMeasurable
  have hint0 : MeasureTheory.Integrable (fun x => LEH Lam K (vary Gf dG 0) x - LEH Lam K Gf x) := by
    have h0 : (fun x => LEH Lam K (vary Gf dG 0) x - LEH Lam K Gf x) = fun _ => 0 := by
      funext x; rw [vary_zero, sub_self]
    rw [h0]; exact MeasureTheory.integrable_zero _ _ _
  have hmeas' : MeasureTheory.AEStronglyMeasurable
      (fun x => deriv (fun t => LEH Lam K (vary Gf dG t) x - LEH Lam K Gf x) 0) :=
    (hTc.congr fun x => (hT x).symm).aestronglyMeasurable
  have hbint : MeasureTheory.Integrable (Kc.indicator fun _ => C) :=
    (continuousOn_const.integrableOn_compact hV.hK).integrable_indicator hV.hK.measurableSet
  obtain ⟨-, key⟩ := hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := MeasureTheory.volume)
    (F := fun ε x => LEH Lam K (vary Gf dG ε) x - LEH Lam K Gf x)
    (F' := fun ε x => deriv (fun t => LEH Lam K (vary Gf dG t) x - LEH Lam K Gf x) ε)
    (x₀ := (0:ℝ)) (bound := Kc.indicator fun _ => C) (s := Metric.ball 0 e0) (Metric.ball_mem_nhds 0 he0)
    hmeas hint0 hmeas'
    (Filter.Eventually.of_forall fun x ε hε => by
      by_cases hx : x ∈ Kc
      · rw [Set.indicator_of_mem hx, deriv_sub_const]
        refine hC (ε, x) ⟨?_, hx⟩
        rw [Metric.mem_closedBall, Real.dist_eq, sub_zero]; exact hball ε hε
      · rw [Set.indicator_of_notMem hx, hderiv_off x hx ε, norm_zero])
    hbint
    (Filter.Eventually.of_forall fun x ε hε => (hdiff x ε hε).hasDerivAt)
  simp only [hT] at key
  have hpfint : ∀ a, MeasureTheory.Integrable (fun y => pd a (flux K Gf dG a) y) := fun a =>
    (pd_flux_cont hB hV K a).integrable_of_hasCompactSupport
      (hV.hK.of_isClosed_subset (isClosed_tsupport _) (tsupport_pd_sub hV.hK.isClosed (flux_supp hV K a) a))
  have hEint : MeasureTheory.Integrable
      (fun x => ∑ m, ∑ n, sq Gf x * EinG Gf Lam m n x / (4 * K) * dG m n x) :=
    hEc.integrable_of_hasCompactSupport (hV.hK.of_isClosed_subset (isClosed_tsupport _) (ein_supp hV Lam K))
  rw [MeasureTheory.integral_add hEint (MeasureTheory.integrable_finsetSum _ fun a _ => hpfint a),
    MeasureTheory.integral_finsetSum _ fun a _ => hpfint a] at key
  have hz : ∀ a, ∫ y, pd a (flux K Gf dG a) y = 0 := fun a =>
    div_integral_zero' hU (flux_cd hB hV K a) hV.hK hV.hKU (flux_supp hV K a) a
  simp only [hz, Finset.sum_const_zero, add_zero] at key
  exact key

end main

/-! ## regularity exports -/

theorem low_symm {U : Set X} {Gf : Field} (hB : Background U Gf) {x : X} (hx : x ∈ U) (a b : Fin 4) :
    low Gf a b x = low Gf b a x := low_symm' hB hx a b
theorem low_contDiffOn {U : Set X} {Gf : Field} (hB : Background U Gf) (a b : Fin 4) :
    ContDiffOn ℝ ∞ (low Gf a b) U := low_cd hB a b
theorem sq_contDiffOn {U : Set X} {Gf : Field} (hB : Background U Gf) : ContDiffOn ℝ ∞ (sq Gf) U := sq_cd hB
theorem GamG_contDiffOn {U : Set X} {Gf : Field} (hB : Background U Gf) (a b c : Fin 4) :
    ContDiffOn ℝ ∞ (GamG Gf a b c) U := GamG_cd hB a b c
theorem RicG_contDiffOn {U : Set X} {Gf : Field} (hB : Background U Gf) (b c : Fin 4) :
    ContDiffOn ℝ ∞ (RicG Gf b c) U := RicG_cd hB b c

end HIL1
end
