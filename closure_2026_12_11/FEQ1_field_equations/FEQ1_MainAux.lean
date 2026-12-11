import FEQ1_Jet

/-!
# FEQ1_MainAux: analysis behind blocks M, T, E (helper module of FEQ1_Main)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

The joint jet family along a variation (`Jq`), its continuity in (eps, x), a uniform eps-window over the support on
which det G < 0 and -G^ab d_a tau d_b tau > 0 (tube lemma), the continuity of the carriers of the density, a
mean-value bound for the smooth mu part (`Psi`), the Lipschitz bound of the matter integrand at eps = 0
(`lip_bound`), the divergence integral of a C^1 compactly supported flux, and the matter first variation
(`matter_variation_aux`, by Mathlib's `hasFDerivAt_integral_of_dominated_loc_of_lip'`). Test variations and the
fundamental lemma used by E and N. The model proof is HIL1's `HIL1.A7s` (the stealth hole); here every bound is
redone for a general smooth background of the P = 0 sector.
-/

noncomputable section
namespace FEQ1
open BHS1.A5 BHS1.A6 HIL1
open scoped ContDiff

variable {U : Set X} {Gf : Field} {tau lam : X → ℝ} {δ : BHS1.A7.Var} {Kc : Set X}

lemma bj_P (Gf : Field) (tau lam : X → ℝ) (x : X) : (bj Gf tau lam x).P = 0 := rfl

lemma bj_dP (Gf : Field) (tau lam : X → ℝ) (x : X) : (bj Gf tau lam x).dP = 0 := by
  funext b c; exact pd_const 0 b x

lemma pd_smooth' {f : X → ℝ} (hf : ContDiff ℝ ∞ f) (i : Fin 4) : ContDiff ℝ ∞ (fun y => pd i f y) :=
  contDiffOn_univ.mp (pd_contDiffOn isOpen_univ hf.contDiffOn i)

/-- the joint family of jets along the variation. -/
def Jq (Gf : Field) (tau lam : X → ℝ) (δ : BHS1.A7.Var) (q : ℝ × X) : Jet :=
  BHS1.A7.jline (bj Gf tau lam q.2) (BHS1.A7.kj δ q.2) q.1

lemma Jq_zero (Gf : Field) (tau lam : X → ℝ) (δ : BHS1.A7.Var) (x : X) :
    Jq Gf tau lam δ (0, x) = bj Gf tau lam x := BHS1.A7.jline_zero _ _

section joint
variable (hbg : MBg U Gf tau lam) (hV : MVar U δ Kc)
include hbg hV
variable {mu gam K : ℝ} {W F : ℝ → ℝ} (hWc : Continuous W) (hFc : Continuous F)

lemma Jq_cont {p : ℝ × X} (hp : p.2 ∈ U) :
    (∀ a b, ContinuousAt (fun q => (Jq Gf tau lam δ q).G a b) p) ∧
    (∀ c a b, ContinuousAt (fun q => (Jq Gf tau lam δ q).dG c a b) p) ∧
    (∀ a, ContinuousAt (fun q => (Jq Gf tau lam δ q).T1 a) p) ∧
    (∀ a b, ContinuousAt (fun q => (Jq Gf tau lam δ q).T2 a b) p) ∧
    (∀ a, ContinuousAt (fun q => (Jq Gf tau lam δ q).P a) p) ∧
    (∀ a b, ContinuousAt (fun q => (Jq Gf tau lam δ q).dP a b) p) ∧
    ContinuousAt (fun q => (Jq Gf tau lam δ q).lam) p := by
  have hU := hbg.bg.hU
  have hn := hU.mem_nhds hp
  have lin : ∀ {f g : X → ℝ}, ContinuousAt f p.2 → Continuous g →
      ContinuousAt (fun q : ℝ × X => f q.2 + q.1 * g q.2) p := fun hf hg =>
    (hf.comp continuousAt_snd).add (continuousAt_fst.mul (hg.continuousAt.comp continuousAt_snd))
  have cG : ∀ a b, ContinuousAt (Gf a b) p.2 := fun a b => (hbg.bg.smooth a b).continuousOn.continuousAt hn
  have cdG : ∀ c a b, ContinuousAt (fun y => pd c (Gf a b) y) p.2 := fun c a b =>
    (pd_contDiffOn hU (hbg.bg.smooth a b) c).continuousOn.continuousAt hn
  have cT1 : ∀ a, ContinuousAt (fun y => pd a tau y) p.2 := fun a =>
    (pd_contDiffOn hU hbg.tau_smooth a).continuousOn.continuousAt hn
  have cT2 : ∀ a b, ContinuousAt (fun y => pd a (fun z => pd b tau z) y) p.2 := fun a b =>
    (pd_contDiffOn hU (pd_contDiffOn hU hbg.tau_smooth b) a).continuousOn.continuousAt hn
  have cl : ContinuousAt lam p.2 := hbg.lam_smooth.continuousOn.continuousAt hn
  have c0 : ∀ a, ContinuousAt (fun y : X => pd a (fun _ => (0:ℝ)) y) p.2 := fun a => by
    have : (fun y : X => pd a (fun _ => (0:ℝ)) y) = fun _ => 0 := funext fun y => pd_const 0 a y
    rw [this]; exact continuousAt_const
  refine ⟨fun a b => ?_, fun c a b => ?_, fun a => ?_, fun a b => ?_, fun a => ?_, fun a b => ?_, ?_⟩
  · exact lin (cG a b) (hV.hG.smooth a b).continuous
  · exact lin (cdG c a b) (pd_smooth' (hV.hG.smooth a b) c).continuous
  · exact lin (cT1 a) (pd_smooth' hV.cT a).continuous
  · exact lin (cT2 a b) (pd_smooth' (pd_smooth' hV.cT b) a).continuous
  · exact lin (f := fun _ => 0) continuousAt_const (hV.cP a).continuous
  · exact lin (c0 a) (pd_smooth' (hV.cP b) a).continuous
  · exact lin cl hV.cl.continuous

/-- a uniform eps-window over Kc on which det G < 0 and Q^2 > 0 along the variation. -/
lemma window : ∀ᶠ ε in nhds (0:ℝ), ∀ x ∈ Kc,
    det4 (Jq Gf tau lam δ (ε, x)).G < 0 ∧
      0 < -∑ a, ∑ b, (Jq Gf tau lam δ (ε, x)).G a b * (Jq Gf tau lam δ (ε, x)).T1 a *
        (Jq Gf tau lam δ (ε, x)).T1 b := by
  refine hV.hG.hK.eventually_forall_of_forall_eventually fun x hx => ?_
  have hxU := hV.hG.hKU hx
  obtain ⟨cG, -, cT1, -⟩ := Jq_cont hbg hV (p := (0, x)) hxU
  have h0 := Jq_zero Gf tau lam δ x
  have hdet := BHS1.A7.cont_det (Jq Gf tau lam δ) (0, x) cG
  have hq : ContinuousAt (fun q => -∑ a, ∑ b, (Jq Gf tau lam δ q).G a b * (Jq Gf tau lam δ q).T1 a *
      (Jq Gf tau lam δ q).T1 b) (0, x) :=
    (BHS1.A7.cfs fun a _ => BHS1.A7.cfs fun b _ => ((cG a b).mul (cT1 a)).mul (cT1 b)).neg
  have e1 := hdet.eventually (gt_mem_nhds (a := (0:ℝ)) (by
    show det4 (Jq Gf tau lam δ (0, x)).G < 0
    rw [h0]; exact hbg.bg.det x hxU))
  have e2 := hq.eventually (lt_mem_nhds (a := (0:ℝ)) (by
    show (0:ℝ) < -∑ a, ∑ b, (Jq Gf tau lam δ (0, x)).G a b * (Jq Gf tau lam δ (0, x)).T1 a *
      (Jq Gf tau lam δ (0, x)).T1 b
    rw [h0]; exact hbg.timelike x hxU))
  exact e1.and e2

include hWc hFc in
lemma carriers_cont {p : ℝ × X} (hp : p.2 ∈ U) (hdn : det4 (Jq Gf tau lam δ p).G < 0)
    (hqp : 0 < -∑ a, ∑ b, (Jq Gf tau lam δ p).G a b * (Jq Gf tau lam δ p).T1 a * (Jq Gf tau lam δ p).T1 b) :
    ContinuousAt (fun q => Sg (Jq Gf tau lam δ q).G) p ∧
    ContinuousAt (fun q : ℝ × X => BHS1.A7.aL (bj Gf tau lam q.2) (BHS1.A7.kj δ q.2) q.1) p ∧
    ContinuousAt (fun q : ℝ × X => BHS1.A7.cL (bj Gf tau lam q.2) (BHS1.A7.kj δ q.2) q.1) p ∧
    ContinuousAt (fun q : ℝ × X => BHS1.A7.pL (bj Gf tau lam q.2) (BHS1.A7.kj δ q.2) q.1) p ∧
    ContinuousAt (fun q : ℝ × X => BHS1.A7.bL (bj Gf tau lam q.2) (BHS1.A7.kj δ q.2) q.1) p ∧
    ContinuousAt (fun q => Ldens mu gam K W F (Jq Gf tau lam δ q)) p := by
  obtain ⟨cG, cdG, cT1, cT2, cP0, cdP0, cl0⟩ := Jq_cont hbg hV hp
  have hQ : (Jq Gf tau lam δ p).Q ≠ 0 := (Real.sqrt_pos.mpr hqp).ne'
  have cA := BHS1.A7.cont_A (Jq Gf tau lam δ) p cG cdG cT1 cT2 hdn.ne hQ
  have cGm := BHS1.A7.cont_Gm (Jq Gf tau lam δ) p cG cdG hdn.ne
  have cnu := BHS1.A7.cont_nu (Jq Gf tau lam δ) p cG cT1 hQ
  have sn : ContinuousAt (fun q : ℝ × X => q.2) p := continuousAt_snd
  have cP : ∀ c, ContinuousAt (fun q : ℝ × X => δ.P c q.2) p := fun c =>
    (hV.cP c).continuous.continuousAt.comp sn
  have cdP : ∀ b c, ContinuousAt (fun q : ℝ × X => pd b (δ.P c) q.2) p := fun b c =>
    (pd_smooth' (hV.cP c) b).continuous.continuousAt.comp sn
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · unfold Sg
    exact ((BHS1.A7.cont_det _ p cG).neg.sqrt).inv₀ (Real.sqrt_pos.mpr (neg_pos.mpr hdn)).ne'
  · show ContinuousAt (fun q => ∑ x, ∑ y, (Jq Gf tau lam δ q).G x y * δ.P x q.2 * (Jq Gf tau lam δ q).A y) p
    exact BHS1.A7.cfs fun x _ => BHS1.A7.cfs fun y _ => ((cG x y).mul (cP x)).mul (cA y)
  · show ContinuousAt (fun q => ∑ x, ∑ y, (Jq Gf tau lam δ q).G x y * δ.P x q.2 * δ.P y q.2) p
    exact BHS1.A7.cfs fun x _ => BHS1.A7.cfs fun y _ => ((cG x y).mul (cP x)).mul (cP y)
  · show ContinuousAt (fun q => (∑ x, ∑ y, (Jq Gf tau lam δ q).G x y * (pd x (δ.P y) q.2 -
      ∑ d, (Jq Gf tau lam δ q).Gm d x y * δ.P d q.2)) -
        ∑ x, ∑ y, (Jq Gf tau lam δ q).G x y * δ.P x q.2 * (Jq Gf tau lam δ q).A y) p
    exact (BHS1.A7.cfs fun x _ => BHS1.A7.cfs fun y _ => (cG x y).mul ((cdP x y).sub
      (BHS1.A7.cfs fun d _ => (cGm d x y).mul (cP d)))).sub
      (BHS1.A7.cfs fun x _ => BHS1.A7.cfs fun y _ => ((cG x y).mul (cP x)).mul (cA y))
  · show ContinuousAt (fun q => ∑ x, (Jq Gf tau lam δ q).nu x * δ.P x q.2) p
    exact BHS1.A7.cfs fun x _ => (cnu x).mul (cP x)
  · exact BHS1.A7.cont_Ldens (Jq Gf tau lam δ) p cG cdG cT1 cT2 hdn.ne hQ mu gam K hWc hFc cP0 cdP0 cl0 hdn

end joint

/-! ## the smooth part and its mean-value bound -/

/-- the mu term of the density as a function of (G, T1). -/
def Psi (mu K : ℝ) (z : M4 × (Fin 4 → ℝ)) : ℝ := Lmu mu K z.1 z.2

/-- the open set det G < 0, -G^ab T_a T_b > 0. -/
def Oset : Set (M4 × (Fin 4 → ℝ)) := {z | det4 z.1 < 0 ∧ 0 < -∑ a, ∑ b, z.1 a b * z.2 a * z.2 b}

lemma Oset_open : IsOpen Oset := by
  have h1 : Continuous (fun z : M4 × (Fin 4 → ℝ) => det4 z.1) := contDiff_det4.continuous.comp continuous_fst
  have h2 : Continuous (fun z : M4 × (Fin 4 → ℝ) => -∑ a, ∑ b, z.1 a b * z.2 a * z.2 b) := by fun_prop
  exact (isOpen_lt h1 continuous_const).inter (isOpen_lt continuous_const h2)

lemma Psi_cd (mu K : ℝ) : ContDiffOn ℝ 1 (Psi mu K) Oset := by
  intro z hz
  refine ContDiffAt.contDiffWithinAt ?_
  have hS : ContDiffAt ℝ 1 (fun z : M4 × (Fin 4 → ℝ) => Sg z.1) z :=
    ((contDiffAt_Sg hz.1).of_le (by simp)).comp z contDiffAt_fst
  have hq0 : ContDiff ℝ 1 (fun z : M4 × (Fin 4 → ℝ) => -∑ a, ∑ b, z.1 a b * z.2 a * z.2 b) := by fun_prop
  have hQ : ContDiffAt ℝ 1 (fun z : M4 × (Fin 4 → ℝ) => Qf z.1 z.2) z := hq0.contDiffAt.sqrt hz.2.ne'
  show ContDiffAt ℝ 1 (fun z : M4 × (Fin 4 → ℝ) => Sg z.1 * (mu ^ 2 * (Qf z.1 z.2 - 1) ^ 2 / (2 * K))) z
  exact hS.mul ((contDiffAt_const.mul ((hQ.sub contDiffAt_const).pow 2)).div_const _)


/-- the mean-value bound of the smooth part along the variation. -/
lemma psi_bound (hbg : MBg U Gf tau lam) (hV : MVar U δ Kc) (mu K : ℝ) {e2 : ℝ}
    (hgood : ∀ ε, |ε| ≤ e2 → ∀ x ∈ Kc, det4 (Jq Gf tau lam δ (ε, x)).G < 0 ∧
      0 < -∑ a, ∑ b, (Jq Gf tau lam δ (ε, x)).G a b * (Jq Gf tau lam δ (ε, x)).T1 a *
        (Jq Gf tau lam δ (ε, x)).T1 b) :
    ∃ C, ∀ x ∈ Kc, ∀ ε, |ε| ≤ e2 →
      |Psi mu K ((Jq Gf tau lam δ (ε, x)).G, (Jq Gf tau lam δ (ε, x)).T1) -
        Psi mu K ((Jq Gf tau lam δ (0, x)).G, (Jq Gf tau lam δ (0, x)).T1)| ≤ C * |ε| := by
  set S := Set.Icc (-e2) e2 ×ˢ Kc
  have hSc : IsCompact S := isCompact_Icc.prod hV.hG.hK
  set ζ : ℝ × X → M4 × (Fin 4 → ℝ) := fun q => ((Jq Gf tau lam δ q).G, (Jq Gf tau lam δ q).T1) with hζ
  have hmem : ∀ p ∈ S, |p.1| ≤ e2 ∧ p.2 ∈ Kc := by
    rintro ⟨ε, x⟩ ⟨⟨h1, h2⟩, hx⟩
    exact ⟨abs_le.mpr ⟨h1, h2⟩, hx⟩
  have hζc : ContinuousOn ζ S := fun p hp => by
    obtain ⟨cG, -, cT1, -⟩ := Jq_cont hbg hV (hV.hG.hKU (hmem p hp).2)
    exact (ContinuousAt.prodMk (continuousAt_pi.2 fun a => continuousAt_pi.2 fun b => cG a b)
      (continuousAt_pi.2 cT1)).continuousWithinAt
  have hζO : Set.MapsTo ζ S Oset := fun p hp => hgood p.1 (hmem p hp).1 p.2 (hmem p hp).2
  have hDc : ContinuousOn (fun p => fderiv ℝ (Psi mu K) (ζ p)) S :=
    ((Psi_cd mu K).continuousOn_fderiv_of_isOpen Oset_open le_rfl).comp hζc hζO
  obtain ⟨CD, hCD⟩ := hSc.exists_bound_of_continuousOn hDc
  set v : X → M4 × (Fin 4 → ℝ) := fun x => ((BHS1.A7.kj δ x).G, (BHS1.A7.kj δ x).T1) with hv
  have hvc : Continuous v := by
    refine Continuous.prodMk (continuous_pi fun a => continuous_pi fun b => (hV.hG.smooth a b).continuous)
      (continuous_pi fun a => (pd_smooth' hV.cT a).continuous)
  obtain ⟨Cv, hCv⟩ := hV.hG.hK.exists_bound_of_continuousOn hvc.continuousOn
  refine ⟨CD * Cv, fun x hx ε hε => ?_⟩
  have hl : ∀ t, ζ (t, x) = ζ (0, x) + t • v x := fun t => by
    refine Prod.ext (funext fun a => funext fun b => ?_) (funext fun a => ?_)
    · simp [hζ, hv, Jq, BHS1.A7.jline, BHS1.A7.kj, lineM]
    · simp [hζ, hv, Jq, BHS1.A7.jline, BHS1.A7.kj]
  have hder : ∀ t ∈ Set.Icc (-e2) e2, HasDerivWithinAt (fun t => Psi mu K (ζ (t, x)))
      (fderiv ℝ (Psi mu K) (ζ (t, x)) (v x)) (Set.Icc (-e2) e2) t := by
    intro t ht
    have htS : (t, x) ∈ S := ⟨ht, hx⟩
    have hO : ζ (t, x) ∈ Oset := hζO htS
    have hd : DifferentiableAt ℝ (Psi mu K) (ζ (t, x)) :=
      ((Psi_cd mu K).differentiableOn one_ne_zero).differentiableAt (Oset_open.mem_nhds hO)
    have hline : HasDerivAt (fun t => ζ (t, x)) (v x) t := by
      have h1 : HasDerivAt (fun t : ℝ => ζ (0, x) + t • v x) (v x) t := by
        simpa using ((hasDerivAt_id t).smul_const (v x)).const_add (ζ (0, x))
      exact h1.congr_of_eventuallyEq (Filter.Eventually.of_forall fun s => hl s)
    exact (hd.hasFDerivAt.comp_hasDerivAt t hline).hasDerivWithinAt
  have hbd : ∀ t ∈ Set.Icc (-e2) e2, ‖fderiv ℝ (Psi mu K) (ζ (t, x)) (v x)‖ ≤ CD * Cv := by
    intro t ht
    have h1 := hCD (t, x) ⟨ht, hx⟩
    have h2 := hCv x hx
    calc ‖fderiv ℝ (Psi mu K) (ζ (t, x)) (v x)‖ ≤ ‖fderiv ℝ (Psi mu K) (ζ (t, x))‖ * ‖v x‖ :=
          ContinuousLinearMap.le_opNorm _ _
      _ ≤ CD * Cv := mul_le_mul h1 h2 (norm_nonneg _) ((norm_nonneg _).trans h1)
  have he2 : 0 ≤ e2 := (abs_nonneg ε).trans hε
  have := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le hder hbd (convex_Icc (-e2) e2)
    (x := 0) (y := ε) ⟨by linarith, he2⟩ (abs_le.mp hε)
  simpa [Real.norm_eq_abs] using this


lemma abs_sub_le' (a b : ℝ) : |a - b| ≤ |a| + |b| := by
  simpa [sub_eq_add_neg, abs_neg] using abs_add_le a (-b)

lemma Ldens_Jq_split (mu gam K : ℝ) (W F : ℝ → ℝ) (Gf : Field) (tau lam : X → ℝ) (δ : BHS1.A7.Var) (x : X)
    (ε : ℝ) :
    Ldens mu gam K W F (Jq Gf tau lam δ (ε, x)) =
      Psi mu K ((Jq Gf tau lam δ (ε, x)).G, (Jq Gf tau lam δ (ε, x)).T1) + Sg (Jq Gf tau lam δ (ε, x)).G *
        (ε * BHS1.A7.aL (bj Gf tau lam x) (BHS1.A7.kj δ x) ε -
          W (K * Real.sqrt (ε ^ 2 * BHS1.A7.cL (bj Gf tau lam x) (BHS1.A7.kj δ x) ε)) -
          gam * F (ε * BHS1.A7.pL (bj Gf tau lam x) (BHS1.A7.kj δ x) ε) +
          (lam x + ε * δ.lam x) * (ε * BHS1.A7.bL (bj Gf tau lam x) (BHS1.A7.kj δ x) ε)) := by
  show Ldens mu gam K W F (BHS1.A7.jline (bj Gf tau lam x) (BHS1.A7.kj δ x) ε) = _
  rw [BHS1.A7.Ldens_line mu gam K W F _ _ (bj_P Gf tau lam x) (bj_dP Gf tau lam x) ε]
  simp only [Psi, Lmu, Jet.Q, Jq]
  have h1 : (bj Gf tau lam x).lam = lam x := rfl
  have h2 : (BHS1.A7.kj δ x).lam = δ.lam x := rfl
  rw [h1, h2]
  ring

lemma Ldens_Jq_zero (mu gam K : ℝ) {W F : ℝ → ℝ} (hW0 : W 0 = 0) (hF0 : F 0 = 0) (Gf : Field)
    (tau lam : X → ℝ) (δ : BHS1.A7.Var) (x : X) :
    Ldens mu gam K W F (Jq Gf tau lam δ (0, x)) =
      Psi mu K ((Jq Gf tau lam δ (0, x)).G, (Jq Gf tau lam δ (0, x)).T1) := by
  rw [Ldens_Jq_split]
  simp [hW0, hF0]

/-- **the Lipschitz bound at the base point**: |Ldens(eps) - Ldens(0)| <= C |eps| uniformly on Kc for small eps. -/
lemma lip_bound (hbg : MBg U Gf tau lam) (hV : MVar U δ Kc) (mu gam K : ℝ) {W F : ℝ → ℝ} {dF0 : ℝ}
    (hWc : Continuous W) (hFc : Continuous F) (hW : HasDerivAt W 0 0)
    (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) :
    ∃ e > 0, ∃ C, ∀ x ∈ Kc, ∀ ε : ℝ, |ε| < e →
      |Ldens mu gam K W F (Jq Gf tau lam δ (ε, x)) - Ldens mu gam K W F (Jq Gf tau lam δ (0, x))| ≤ C * |ε| := by
  obtain ⟨e0, he0, hwin⟩ := Metric.eventually_nhds_iff.mp (window hbg hV)
  set e2 := min (e0 / 2) 1 with he2
  have e2pos : 0 < e2 := lt_min (by linarith) one_pos
  have e2le : e2 ≤ 1 := min_le_right _ _
  have hgood' : ∀ ε, |ε| ≤ e2 → ∀ x ∈ Kc, det4 (Jq Gf tau lam δ (ε, x)).G < 0 ∧
      0 < -∑ a, ∑ b, (Jq Gf tau lam δ (ε, x)).G a b * (Jq Gf tau lam δ (ε, x)).T1 a *
        (Jq Gf tau lam δ (ε, x)).T1 b := fun ε hε x hx =>
    hwin (by rw [Real.dist_eq, sub_zero]; linarith [min_le_left (e0 / 2) 1]) x hx
  set S := Set.Icc (-e2) e2 ×ˢ Kc
  have hSc : IsCompact S := isCompact_Icc.prod hV.hG.hK
  have hgood : ∀ p ∈ S, p.2 ∈ U ∧ det4 (Jq Gf tau lam δ p).G < 0 ∧
      0 < -∑ a, ∑ b, (Jq Gf tau lam δ p).G a b * (Jq Gf tau lam δ p).T1 a * (Jq Gf tau lam δ p).T1 b := by
    rintro ⟨ε, x⟩ ⟨⟨h1, h2⟩, hx⟩
    exact ⟨hV.hG.hKU hx, hgood' ε (abs_le.mpr ⟨h1, h2⟩) x hx⟩
  have cc := fun p (hp : p ∈ S) => carriers_cont hbg hV hWc hFc (mu := mu) (gam := gam) (K := K)
    (hgood p hp).1 (hgood p hp).2.1 (hgood p hp).2.2
  obtain ⟨BS, hBS⟩ := hSc.exists_bound_of_continuousOn fun p hp => (cc p hp).1.continuousWithinAt
  obtain ⟨Ba, hBa⟩ := hSc.exists_bound_of_continuousOn fun p hp => (cc p hp).2.1.continuousWithinAt
  obtain ⟨Bc, hBc⟩ := hSc.exists_bound_of_continuousOn fun p hp => (cc p hp).2.2.1.continuousWithinAt
  obtain ⟨Bp, hBp⟩ := hSc.exists_bound_of_continuousOn fun p hp => (cc p hp).2.2.2.1.continuousWithinAt
  obtain ⟨Bb, hBb⟩ := hSc.exists_bound_of_continuousOn fun p hp => (cc p hp).2.2.2.2.1.continuousWithinAt
  obtain ⟨Bl, hBl⟩ := hV.hG.hK.exists_bound_of_continuousOn (hbg.lam_smooth.continuousOn.mono hV.hG.hKU)
  obtain ⟨Bk, hBk⟩ := hV.hG.hK.exists_bound_of_continuousOn hV.cl.continuous.continuousOn
  obtain ⟨CP, hCP⟩ := psi_bound hbg hV mu K hgood'
  obtain ⟨dW, hdW, hWs⟩ := BHS1.A7.small_W hW hW0
  obtain ⟨dF, hdF, hFs⟩ := BHS1.A7.small_F hF hF0
  set e := min e2 (min (dW / (|K| * Real.sqrt |Bc| + 1)) (dF / (|Bp| + 1)))
  have epos : 0 < e := lt_min e2pos (lt_min (div_pos hdW (by positivity)) (div_pos hdF (by positivity)))
  refine ⟨e, epos, |CP| + |BS| * (|Ba| + |K| * Real.sqrt |Bc| + |gam| * ((|dF0| + 1) * |Bp|) +
    (|Bl| + |Bk|) * |Bb|), fun x hx ε hε => ?_⟩
  have hεe2 : |ε| ≤ e2 := le_trans hε.le (min_le_left _ _)
  have hε1 : |ε| ≤ 1 := hεe2.trans e2le
  have hpS : ((ε, x) : ℝ × X) ∈ S := ⟨⟨by linarith [neg_abs_le ε], by linarith [le_abs_self ε]⟩, hx⟩
  have bS := (hBS _ hpS).trans (le_abs_self BS)
  have ba := (hBa _ hpS).trans (le_abs_self Ba)
  have bc := (hBc _ hpS).trans (le_abs_self Bc)
  have bp := (hBp _ hpS).trans (le_abs_self Bp)
  have bb := (hBb _ hpS).trans (le_abs_self Bb)
  have bl := (hBl x hx).trans (le_abs_self Bl)
  have bk := (hBk x hx).trans (le_abs_self Bk)
  simp only [Real.norm_eq_abs] at bS ba bc bp bb bl bk
  have hpsi := hCP x hx ε hεe2
  rw [Ldens_Jq_split mu gam K W F Gf tau lam δ x ε, Ldens_Jq_zero mu gam K hW0 hF0 Gf tau lam δ x]
  set j := bj Gf tau lam x
  set k := BHS1.A7.kj δ x
  -- the a term
  have t2 : |ε * BHS1.A7.aL j k ε| ≤ |ε| * |Ba| := by
    rw [abs_mul]; exact mul_le_mul_of_nonneg_left ba (abs_nonneg ε)
  -- the W term
  have hsq : Real.sqrt (ε ^ 2 * BHS1.A7.cL j k ε) ≤ |ε| * Real.sqrt |Bc| := by
    calc Real.sqrt (ε ^ 2 * BHS1.A7.cL j k ε) ≤ Real.sqrt (ε ^ 2 * |Bc|) :=
          Real.sqrt_le_sqrt (mul_le_mul_of_nonneg_left ((le_abs_self _).trans bc) (sq_nonneg ε))
      _ = |ε| * Real.sqrt |Bc| := by rw [Real.sqrt_mul (sq_nonneg ε), Real.sqrt_sq_eq_abs]
  have hyW : |K * Real.sqrt (ε ^ 2 * BHS1.A7.cL j k ε)| ≤ |ε| * (|K| * Real.sqrt |Bc|) := by
    rw [abs_mul, abs_of_nonneg (Real.sqrt_nonneg _)]
    calc |K| * Real.sqrt (ε ^ 2 * BHS1.A7.cL j k ε) ≤ |K| * (|ε| * Real.sqrt |Bc|) :=
          mul_le_mul_of_nonneg_left hsq (abs_nonneg _)
      _ = _ := by ring
  have t3 : |W (K * Real.sqrt (ε ^ 2 * BHS1.A7.cL j k ε))| ≤ |ε| * (|K| * Real.sqrt |Bc|) := by
    refine (hWs _ ?_).trans hyW
    have hlt : |ε| < dW / (|K| * Real.sqrt |Bc| + 1) :=
      lt_of_lt_of_le hε ((min_le_right _ _).trans (min_le_left _ _))
    have hpos : 0 < |K| * Real.sqrt |Bc| + 1 := by positivity
    rw [lt_div_iff₀ hpos] at hlt
    nlinarith [abs_nonneg ε, mul_nonneg (abs_nonneg K) (Real.sqrt_nonneg |Bc|)]
  -- the F term
  have hyF : |ε * BHS1.A7.pL j k ε| ≤ |ε| * |Bp| := by
    rw [abs_mul]; exact mul_le_mul_of_nonneg_left bp (abs_nonneg ε)
  have t4 : |gam * F (ε * BHS1.A7.pL j k ε)| ≤ |ε| * (|gam| * ((|dF0| + 1) * |Bp|)) := by
    have hlt : |ε| < dF / (|Bp| + 1) := lt_of_lt_of_le hε ((min_le_right _ _).trans (min_le_right _ _))
    rw [lt_div_iff₀ (by positivity)] at hlt
    have hsm : |ε * BHS1.A7.pL j k ε| < dF := by nlinarith [abs_nonneg ε, abs_nonneg Bp]
    have := hFs _ hsm
    rw [abs_mul]
    calc |gam| * |F (ε * BHS1.A7.pL j k ε)| ≤ |gam| * ((|dF0| + 1) * (|ε| * |Bp|)) :=
          mul_le_mul_of_nonneg_left (this.trans (mul_le_mul_of_nonneg_left hyF (by positivity))) (abs_nonneg _)
      _ = _ := by ring
  -- the lambda term
  have t5 : |(lam x + ε * δ.lam x) * (ε * BHS1.A7.bL j k ε)| ≤ |ε| * ((|Bl| + |Bk|) * |Bb|) := by
    have h1 : |lam x + ε * δ.lam x| ≤ |Bl| + |Bk| := by
      calc |lam x + ε * δ.lam x| ≤ |lam x| + |ε| * |δ.lam x| := by
            rw [← abs_mul]; exact abs_add_le _ _
        _ ≤ |Bl| + 1 * |Bk| := by gcongr
        _ = |Bl| + |Bk| := by ring
    have h2 : |ε * BHS1.A7.bL j k ε| ≤ |ε| * |Bb| := by
      rw [abs_mul]; exact mul_le_mul_of_nonneg_left bb (abs_nonneg ε)
    rw [abs_mul]
    calc |lam x + ε * δ.lam x| * |ε * BHS1.A7.bL j k ε| ≤ (|Bl| + |Bk|) * (|ε| * |Bb|) :=
          mul_le_mul h1 h2 (abs_nonneg _) (by positivity)
      _ = _ := by ring
  set R := ε * BHS1.A7.aL j k ε - W (K * Real.sqrt (ε ^ 2 * BHS1.A7.cL j k ε)) -
    gam * F (ε * BHS1.A7.pL j k ε) + (lam x + ε * δ.lam x) * (ε * BHS1.A7.bL j k ε) with hR
  have hRb : |R| ≤ |ε| * (|Ba| + |K| * Real.sqrt |Bc| + |gam| * ((|dF0| + 1) * |Bp|) + (|Bl| + |Bk|) * |Bb|) := by
    have h : |R| ≤ |ε * BHS1.A7.aL j k ε| + |W (K * Real.sqrt (ε ^ 2 * BHS1.A7.cL j k ε))| +
        |gam * F (ε * BHS1.A7.pL j k ε)| + |(lam x + ε * δ.lam x) * (ε * BHS1.A7.bL j k ε)| := by
      calc |R| ≤ |ε * BHS1.A7.aL j k ε - W (K * Real.sqrt (ε ^ 2 * BHS1.A7.cL j k ε)) -
            gam * F (ε * BHS1.A7.pL j k ε)| + |(lam x + ε * δ.lam x) * (ε * BHS1.A7.bL j k ε)| := abs_add_le _ _
        _ ≤ |ε * BHS1.A7.aL j k ε - W (K * Real.sqrt (ε ^ 2 * BHS1.A7.cL j k ε))| +
            |gam * F (ε * BHS1.A7.pL j k ε)| + |(lam x + ε * δ.lam x) * (ε * BHS1.A7.bL j k ε)| := by
            gcongr; exact abs_sub_le' _ _
        _ ≤ _ := by gcongr; exact abs_sub_le' _ _
    linarith [t2, t3, t4, t5]
  have hSR : |Sg (Jq Gf tau lam δ (ε, x)).G * R| ≤ |BS| * (|ε| * (|Ba| + |K| * Real.sqrt |Bc| +
      |gam| * ((|dF0| + 1) * |Bp|) + (|Bl| + |Bk|) * |Bb|)) := by
    rw [abs_mul]; exact mul_le_mul bS hRb (abs_nonneg _) (abs_nonneg _)
  have hCPa : CP * |ε| ≤ |CP| * |ε| := mul_le_mul_of_nonneg_right (le_abs_self _) (abs_nonneg _)
  calc |Psi mu K ((Jq Gf tau lam δ (ε, x)).G, (Jq Gf tau lam δ (ε, x)).T1) + Sg (Jq Gf tau lam δ (ε, x)).G * R -
        Psi mu K ((Jq Gf tau lam δ (0, x)).G, (Jq Gf tau lam δ (0, x)).T1)|
      = |(Psi mu K ((Jq Gf tau lam δ (ε, x)).G, (Jq Gf tau lam δ (ε, x)).T1) -
        Psi mu K ((Jq Gf tau lam δ (0, x)).G, (Jq Gf tau lam δ (0, x)).T1)) + Sg (Jq Gf tau lam δ (ε, x)).G * R| := by
          ring_nf
    _ ≤ _ := abs_add_le _ _
    _ ≤ |CP| * |ε| + |BS| * (|ε| * (|Ba| + |K| * Real.sqrt |Bc| + |gam| * ((|dF0| + 1) * |Bp|) +
        (|Bl| + |Bk|) * |Bb|)) := add_le_add (hpsi.trans hCPa) hSR
    _ = _ := by ring


lemma zero_off {f : X → ℝ} (h : tsupport f ⊆ Kc) {x : X} (hx : x ∉ Kc) : f x = 0 :=
  image_eq_zero_of_notMem_tsupport fun h' => hx (h h')

lemma tsupport_sub_of_off {f : X → ℝ} (hK : IsClosed Kc) (h : ∀ x, x ∉ Kc → f x = 0) : tsupport f ⊆ Kc :=
  closure_minimal (fun y hy => by by_contra hyK; exact hy (h y hyK)) hK

lemma DmVal_off (mu gam K : ℝ) (W F : ℝ → ℝ) (dF0 : ℝ) (hV : MVar U δ Kc) {x : X} (hx : x ∉ Kc) :
    DmVal mu gam K W F dF0 Gf tau lam δ x = 0 := by
  simp [DmVal, dG_off hV.hG hx, zero_off hV.sT hx, zero_off (hV.sP _) hx]

lemma DVal_off (Lam mu gam K : ℝ) (W F : ℝ → ℝ) (dF0 : ℝ) (hV : MVar U δ Kc) {x : X} (hx : x ∉ Kc) :
    DVal Lam mu gam K W F dF0 Gf tau lam δ x = 0 := by
  simp [DVal, dG_off hV.hG hx, zero_off hV.sT hx, zero_off (hV.sP _) hx]

lemma sqTm_cont (mu gam K : ℝ) (W F : ℝ → ℝ) (hbg : MBg U Gf tau lam) (m n : Fin 4) :
    ContinuousOn (fun x => sq Gf x * TmF mu gam K W F Gf tau lam m n x) U := by
  have h1 := (densities_continuousOn 0 mu gam K W F 0 hbg).1 m n
  have h2 : ContinuousOn (fun x => sq Gf x * EinG Gf 0 m n x / (4 * K)) U :=
    ((sq_contDiffOn hbg.bg).continuousOn.mul (EinG_continuousOn hbg.bg 0 m n)).div_const _
  refine (h1.sub h2).congr fun x _ => ?_
  show sq Gf x * TmF mu gam K W F Gf tau lam m n x =
    EG 0 mu gam K W F Gf tau lam m n x - sq Gf x * EinG Gf 0 m n x / (4 * K)
  unfold EG; ring

lemma DmVal_cont (mu gam K : ℝ) (W F : ℝ → ℝ) (dF0 : ℝ) (hbg : MBg U Gf tau lam) (hV : MVar U δ Kc) :
    Continuous (DmVal mu gam K W F dF0 Gf tau lam δ) := by
  have hd := densities_continuousOn 0 mu gam K W F dF0 hbg
  have hco : ContinuousOn (DmVal mu gam K W F dF0 Gf tau lam δ) U := by
    show ContinuousOn (fun x => (∑ m, ∑ n, sq Gf x * TmF mu gam K W F Gf tau lam m n x * δ.G m n x) +
      Etau mu K Gf tau x * δ.T x + ∑ c, EP gam dF0 Gf tau lam c x * δ.P c x) U
    exact ((continuousOn_finsetSum _ fun m _ => continuousOn_finsetSum _ fun n _ =>
      (sqTm_cont mu gam K W F hbg m n).mul (hV.hG.smooth m n).continuous.continuousOn).add
      (hd.2.1.mul hV.cT.continuous.continuousOn)).add
      (continuousOn_finsetSum _ fun c _ => (hd.2.2 c).mul (hV.cP c).continuous.continuousOn)
  exact hco.continuous_of_tsupport_subset hbg.bg.hU
    ((tsupport_sub_of_off hV.hG.hK.isClosed fun x hx => DmVal_off mu gam K W F dF0 hV hx).trans hV.hG.hKU)

lemma DVal_cont (Lam mu gam K : ℝ) (W F : ℝ → ℝ) (dF0 : ℝ) (hbg : MBg U Gf tau lam) (hV : MVar U δ Kc) :
    Continuous (DVal Lam mu gam K W F dF0 Gf tau lam δ) := by
  have hd := densities_continuousOn Lam mu gam K W F dF0 hbg
  have hco : ContinuousOn (DVal Lam mu gam K W F dF0 Gf tau lam δ) U := by
    show ContinuousOn (fun x => (∑ m, ∑ n, EG Lam mu gam K W F Gf tau lam m n x * δ.G m n x) +
      Etau mu K Gf tau x * δ.T x + ∑ c, EP gam dF0 Gf tau lam c x * δ.P c x) U
    exact ((continuousOn_finsetSum _ fun m _ => continuousOn_finsetSum _ fun n _ =>
      (hd.1 m n).mul (hV.hG.smooth m n).continuous.continuousOn).add
      (hd.2.1.mul hV.cT.continuous.continuousOn)).add
      (continuousOn_finsetSum _ fun c _ => (hd.2.2 c).mul (hV.cP c).continuous.continuousOn)
  exact hco.continuous_of_tsupport_subset hbg.bg.hU
    ((tsupport_sub_of_off hV.hG.hK.isClosed fun x hx => DVal_off Lam mu gam K W F dF0 hV hx).trans hV.hG.hKU)

lemma integrable_of_cont_off {f : X → ℝ} (hc : Continuous f) (hK : IsCompact Kc) (h : ∀ x, x ∉ Kc → f x = 0) :
    MeasureTheory.Integrable f :=
  hc.integrable_of_hasCompactSupport (hK.of_isClosed_subset (isClosed_tsupport _)
    (tsupport_sub_of_off hK.isClosed h))

/-! ## the divergence of a C^1 compactly supported flux integrates to zero -/

lemma pd_C1_cont {J : X → ℝ} (hJ : ContDiff ℝ 1 J) (b : Fin 4) : Continuous (fun y => pd b J y) := by
  have : (fun y => pd b J y) = fun y => fderiv ℝ J y (Pi.single b 1) :=
    funext fun y => pd_eq_fderiv' (hJ.differentiable one_ne_zero y) b
  rw [this]
  exact (hJ.continuous_fderiv one_ne_zero).clm_apply continuous_const

lemma pd_off {J : X → ℝ} (h : tsupport J ⊆ Kc) {x : X} (hx : x ∉ Kc) (b : Fin 4) : pd b J x = 0 :=
  pd_zero_of_ev (notMem_tsupport_iff_eventuallyEq.mp fun h' => hx (h h')) b

lemma div_integral_zero_C1 {J : X → ℝ} (hJ : ContDiff ℝ 1 J) (hK : IsCompact Kc) (hsupp : tsupport J ⊆ Kc)
    (b : Fin 4) : ∫ x, pd b J x = 0 := by
  have iJ : MeasureTheory.Integrable J :=
    hJ.continuous.integrable_of_hasCompactSupport (hK.of_isClosed_subset (isClosed_tsupport _) hsupp)
  have idJ : MeasureTheory.Integrable (fun y => pd b J y) :=
    integrable_of_cont_off (pd_C1_cont hJ b) hK fun x hx => pd_off hsupp hx b
  have hline : ∀ x, HasLineDerivAt ℝ J (pd b J x) x (Pi.single b 1) := by
    intro x
    have hd := hJ.differentiable one_ne_zero x
    rw [pd_eq_fderiv' hd b]
    exact hd.hasFDerivAt.hasLineDerivAt _
  have h := integral_bilinear_hasLineDerivAt_right_eq_neg_left_of_integrable (μ := MeasureTheory.volume)
    (f := J) (f' := fun x => pd b J x)
    (g := fun _ => (1:ℝ)) (g' := fun _ => (0:ℝ)) (v := Pi.single b 1) (B := ContinuousLinearMap.mul ℝ ℝ)
    (by simpa using idJ) (by simp) (by simpa using iJ) (fun x _ => hline x)
    (fun x _ => by simpa using ((hasFDerivAt_const (1:ℝ) x).hasLineDerivAt (Pi.single b (1:ℝ))))
  simp at h
  linarith

/-! ## M -/

theorem matter_variation_aux (mu gam K : ℝ) {W F : ℝ → ℝ} {dF0 : ℝ} (hWc : Continuous W) (hFc : Continuous F)
    (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0)
    (hbg : MBg U Gf tau lam) (hV : MVar U δ Kc) :
    HasDerivAt (dSm mu gam K W F Gf tau lam δ) (∫ x, DmVal mu gam K W F dF0 Gf tau lam δ x) 0 := by
  have hU := hbg.bg.hU
  set f : ℝ → X → ℝ := fun ε x => Ldens mu gam K W F (vj Gf tau lam δ ε x) - Ldens mu gam K W F (bj Gf tau lam x)
    with hfdef
  set Fp : X → ℝ := fun x => DmVal mu gam K W F dF0 Gf tau lam δ x + ∑ b, pd b (Jm mu gam K dF0 Gf tau δ b) x
    with hFp
  have hJm := fun b => Jm_smooth mu gam K dF0 hbg hV b
  have hoff : ∀ x, x ∉ Kc → ∀ ε, f ε x = 0 := by
    intro x hx ε; simp only [hfdef, vj_off Gf tau lam hV hx ε, sub_self]
  have hon : ∀ x ∈ U, ∀ ε, f ε x = Ldens mu gam K W F (Jq Gf tau lam δ (ε, x)) -
      Ldens mu gam K W F (Jq Gf tau lam δ (0, x)) := by
    intro x hx ε
    simp only [hfdef, vj_line hbg hV hx ε, Jq_zero]
    rfl
  have hFp_off : ∀ x, x ∉ Kc → Fp x = 0 := by
    intro x hx
    simp only [hFp, DmVal_off mu gam K W F dF0 hV hx, fun b => pd_off (hJm b).2 hx b, Finset.sum_const_zero,
      add_zero]
  have hderiv : ∀ x, HasDerivAt (fun ε => f ε x) (Fp x) 0 := by
    intro x
    by_cases hx : x ∈ U
    · exact (matter_density_variation mu gam K hW hF hbg hV hx).sub_const _
    · have hxK : x ∉ Kc := fun h => hx (hV.hG.hKU h)
      rw [hFp_off x hxK, show (fun ε => f ε x) = fun _ => 0 from funext (hoff x hxK)]
      exact hasDerivAt_const _ _
  obtain ⟨e, he, C, hC⟩ := lip_bound hbg hV mu gam K hWc hFc hW hW0 hF hF0
  obtain ⟨e0, he0, hwin⟩ := Metric.eventually_nhds_iff.mp (window hbg hV)
  set e1 := min e e0
  have he1 : 0 < e1 := lt_min he he0
  -- continuity of the integrand for small eps
  have hfc : ∀ ε, |ε| < e0 → Continuous (f ε) := by
    intro ε hε
    refine continuous_iff_continuousAt.2 fun x => ?_
    by_cases hx : x ∈ Kc
    · have hxU := hV.hG.hKU hx
      have hw1 := hwin (show dist ε 0 < e0 by rw [Real.dist_eq, sub_zero]; exact hε) x hx
      have hw0 := hwin (show dist (0:ℝ) 0 < e0 by simpa using he0) x hx
      have c1 := (carriers_cont hbg hV hWc hFc (mu := mu) (gam := gam) (K := K) (p := (ε, x)) hxU hw1.1 hw1.2).2.2.2.2.2
      have c0 := (carriers_cont hbg hV hWc hFc (mu := mu) (gam := gam) (K := K) (p := (0, x)) hxU hw0.1 hw0.2).2.2.2.2.2
      have i1 : ContinuousAt (fun y : X => ((ε, y) : ℝ × X)) x := (continuous_const.prodMk continuous_id).continuousAt
      have i0 : ContinuousAt (fun y : X => (((0:ℝ), y) : ℝ × X)) x := (continuous_const.prodMk continuous_id).continuousAt
      refine ((c1.comp i1).sub (c0.comp i0)).congr ?_
      filter_upwards [hU.mem_nhds hxU] with y hy
      exact (hon y hy ε).symm
    · refine (continuousAt_const (y := (0:ℝ))).congr ?_
      filter_upwards [hV.hG.hK.isClosed.isOpen_compl.mem_nhds hx] with y hy
      exact (hoff y hy ε).symm
  have hFpc : Continuous Fp :=
    (DmVal_cont mu gam K W F dF0 hbg hV).add (continuous_finsetSum _ fun b _ => pd_C1_cont (hJm b).1 b)
  have hFpint : MeasureTheory.Integrable Fp := integrable_of_cont_off hFpc hV.hG.hK hFp_off
  set L : ℝ →L[ℝ] ℝ →L[ℝ] ℝ := ContinuousLinearMap.smulRightL ℝ ℝ ℝ 1
  have hbound : MeasureTheory.Integrable (Kc.indicator fun _ => C) :=
    (continuousOn_const.integrableOn_compact hV.hG.hK).integrable_indicator hV.hG.hK.measurableSet
  have hf0 : ∀ x, f 0 x = 0 := fun x => by simp only [hfdef, vj_zero, sub_self]
  obtain ⟨-, key⟩ := hasFDerivAt_integral_of_dominated_loc_of_lip' (μ := MeasureTheory.volume)
    (F := f) (x₀ := (0:ℝ)) (F' := fun x => L (Fp x)) (bound := Kc.indicator fun _ => C)
    (s := Metric.ball 0 e1) (Metric.ball_mem_nhds 0 he1)
    (fun ε hε => (hfc ε (by
      have := Metric.mem_ball.mp hε; rw [Real.dist_eq, sub_zero] at this
      exact lt_of_lt_of_le this (min_le_right _ _))).aestronglyMeasurable)
    (by rw [show f 0 = fun _ => 0 from funext hf0]; exact MeasureTheory.integrable_zero _ _ _)
    ((L.continuous.comp hFpc).aestronglyMeasurable)
    (Filter.Eventually.of_forall fun x ε hε => by
      have hε' : |ε| < e := by
        have := Metric.mem_ball.mp hε; rw [Real.dist_eq, sub_zero] at this
        exact lt_of_lt_of_le this (min_le_left _ _)
      rw [hf0, sub_zero, sub_zero, Real.norm_eq_abs, Real.norm_eq_abs]
      by_cases hx : x ∈ Kc
      · rw [Set.indicator_of_mem hx, hon x (hV.hG.hKU hx) ε]; exact hC x hx ε hε'
      · rw [Set.indicator_of_notMem hx, hoff x hx ε]; simp)
    hbound (Filter.Eventually.of_forall fun x => (hderiv x).hasFDerivAt)
  rw [ContinuousLinearMap.integral_comp_comm L hFpint] at key
  have hD : HasDerivAt (fun ε => ∫ x, f ε x) (∫ x, Fp x) 0 := by
    rw [hasDerivAt_iff_hasFDerivAt]; exact key
  have hpint : ∀ b, MeasureTheory.Integrable (fun y => pd b (Jm mu gam K dF0 Gf tau δ b) y) := fun b =>
    integrable_of_cont_off (pd_C1_cont (hJm b).1 b) hV.hG.hK fun x hx => pd_off (hJm b).2 hx b
  have hDint : MeasureTheory.Integrable (DmVal mu gam K W F dF0 Gf tau lam δ) :=
    integrable_of_cont_off (DmVal_cont mu gam K W F dF0 hbg hV) hV.hG.hK
      fun x hx => DmVal_off mu gam K W F dF0 hV hx
  have hval : ∫ x, Fp x = ∫ x, DmVal mu gam K W F dF0 Gf tau lam δ x := by
    simp only [hFp]
    rw [MeasureTheory.integral_add hDint (MeasureTheory.integrable_finsetSum _ fun b _ => hpint b),
      MeasureTheory.integral_finsetSum _ fun b _ => hpint b]
    simp [div_integral_zero_C1 (hJm _).1 hV.hG.hK (hJm _).2]
  rw [hval] at hD
  exact hD


/-! ## helpers for T, E, N -/

lemma DVal_split (Lam mu gam K : ℝ) (W F : ℝ → ℝ) (dF0 : ℝ) (Gf : Field) (tau lam : X → ℝ)
    (δ : BHS1.A7.Var) (x : X) :
    DVal Lam mu gam K W F dF0 Gf tau lam δ x =
      (∑ m, ∑ n, sq Gf x * EinG Gf Lam m n x / (4 * K) * δ.G m n x) + DmVal mu gam K W F dF0 Gf tau lam δ x := by
  have e : ∀ m n, EG Lam mu gam K W F Gf tau lam m n x * δ.G m n x =
      sq Gf x * EinG Gf Lam m n x / (4 * K) * δ.G m n x + sq Gf x * TmF mu gam K W F Gf tau lam m n x * δ.G m n x := by
    intro m n; unfold EG; ring
  simp only [DVal, DmVal, e, Finset.sum_add_distrib]
  ring

/-- the fundamental lemma on the chart, for a density continuous on U. -/
lemma fund_lemma (hU : IsOpen U) {g : X → ℝ} (hg : ContinuousOn g U)
    (h : ∀ φ : X → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ → tsupport φ ⊆ U → ∫ x, φ x * g x = 0) :
    ∀ x ∈ U, g x = 0 := by
  intro x0 hx0
  have key : ∀ φ : X → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ → tsupport φ ⊆ U → ∫ x, φ x • g x = 0 := by
    intro φ hφ hcs hsU
    simpa [smul_eq_mul] using h φ hφ hcs hsU
  have hae := hU.ae_eq_zero_of_integral_contDiff_smul_eq_zero (μ := MeasureTheory.volume)
    (hg.locallyIntegrableOn hU.measurableSet) key
  have hres : g =ᵐ[MeasureTheory.volume.restrict U] 0 := (MeasureTheory.ae_restrict_iff' hU.measurableSet).mpr hae
  exact MeasureTheory.Measure.eqOn_open_of_ae_eq hres hU hg continuousOn_const hx0

/-- the metric test variation: a bump on the symmetric pair (m, n), (n, m). -/
def varG (φ : X → ℝ) (m n : Fin 4) : BHS1.A7.Var := ⟨fun a b x => φ x * upair m n a b, 0, fun _ => 0, 0⟩
/-- the clock test variation. -/
def varT (φ : X → ℝ) : BHS1.A7.Var := ⟨fun _ _ => 0, φ, fun _ => 0, 0⟩
/-- the P test variation on the component c. -/
def varP (φ : X → ℝ) (c : Fin 4) : BHS1.A7.Var := ⟨fun _ _ => 0, 0, fun c' x => (if c' = c then 1 else 0) * φ x, 0⟩

section tests
variable {φ : X → ℝ} (hφ : ContDiff ℝ ∞ φ) (hcs : HasCompactSupport φ) (hsU : tsupport φ ⊆ U)
include hφ hcs hsU

omit hφ in
lemma zeroVariation : Variation U (fun _ _ => (0 : X → ℝ)) (tsupport φ) where
  smooth := fun _ _ => contDiff_const
  symm := fun _ _ _ => rfl
  hK := hcs
  hKU := hsU
  supp := fun _ _ => by simp

lemma mvar_varG (m n : Fin 4) : MVar U (varG φ m n) (tsupport φ) where
  hG := { smooth := fun a b => hφ.mul contDiff_const
          symm := fun a b x => by simp only [varG, upair_symm m n a b]
          hK := hcs
          hKU := hsU
          supp := fun a b => tsupport_mul_subset_left }
  cT := contDiff_const
  cP := fun _ => contDiff_const
  cl := contDiff_const
  sT := by simp [varG]
  sP := fun _ => by simp [varG]
  sl := by simp [varG]

lemma mvar_varT : MVar U (varT φ) (tsupport φ) where
  hG := zeroVariation hcs hsU
  cT := hφ
  cP := fun _ => contDiff_const
  cl := contDiff_const
  sT := subset_rfl
  sP := fun _ => by simp [varT]
  sl := by simp [varT]

lemma mvar_varP (c : Fin 4) : MVar U (varP φ c) (tsupport φ) where
  hG := zeroVariation hcs hsU
  cT := contDiff_const
  cP := fun _ => contDiff_const.mul hφ
  cl := contDiff_const
  sT := by simp [varP]
  sP := fun _ => tsupport_mul_subset_right
  sl := by simp [varP]

end tests

lemma DVal_varG (Lam mu gam K : ℝ) (W F : ℝ → ℝ) (dF0 : ℝ) (φ : X → ℝ) (m n : Fin 4) (x : X) :
    DVal Lam mu gam K W F dF0 Gf tau lam (varG φ m n) x =
      φ x * (EG Lam mu gam K W F Gf tau lam m n x + EG Lam mu gam K W F Gf tau lam n m x) := by
  have h0 : DVal Lam mu gam K W F dF0 Gf tau lam (varG φ m n) x =
      ∑ a, ∑ b, EG Lam mu gam K W F Gf tau lam a b x * (φ x * upair m n a b) := by
    simp [DVal, varG]
  rw [h0, ← sum_upair m n (fun a b => EG Lam mu gam K W F Gf tau lam a b x), Finset.mul_sum]
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun b _ => ?_
  ring

lemma DVal_varT (Lam mu gam K : ℝ) (W F : ℝ → ℝ) (dF0 : ℝ) (φ : X → ℝ) (x : X) :
    DVal Lam mu gam K W F dF0 Gf tau lam (varT φ) x = φ x * Etau mu K Gf tau x := by
  simp [DVal, varT]; ring

lemma DVal_varP (Lam mu gam K : ℝ) (W F : ℝ → ℝ) (dF0 : ℝ) (φ : X → ℝ) (c : Fin 4) (x : X) :
    DVal Lam mu gam K W F dF0 Gf tau lam (varP φ c) x = φ x * EP gam dF0 Gf tau lam c x := by
  simp [DVal, varP]; ring

end FEQ1
end
