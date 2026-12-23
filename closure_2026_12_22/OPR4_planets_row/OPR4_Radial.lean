import OPR4_Defs

/-!
# OPR4_Radial: first variation of a radial Lagrangian nonlinear in the field (T4), `coeff2_zero` repaired (T5)

Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED.
-/

noncomputable section
namespace OPR4
open Set Filter Topology MeasureTheory
open scoped ContDiff

section radial
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {L : ℝ × E × E → ℝ} {a b : ℝ} {V : Set ℝ} {y η : ℝ → E}

/-- the field and its derivative as a curve in the domain of L. -/
def cur (y : ℝ → E) (r : ℝ) : ℝ × E × E := (r, y r, deriv y r)

lemma cur_cont (hV : IsOpen V) (hy : ContDiffOn ℝ 1 y V) : ContinuousOn (cur y) V :=
  continuousOn_id.prodMk (hy.continuousOn.prodMk (hy.continuousOn_deriv_of_isOpen hV le_rfl))

theorem radial_first_variation (hL : ContDiff ℝ 1 L) (hab : a ≤ b) (hV : IsOpen V) (hI : Set.Icc a b ⊆ V)
    (hy : ContDiffOn ℝ 1 y V) (hη : ContDiff ℝ 1 η) :
    HasDerivAt (fun ε : ℝ => actR L a b (fun r => y r + ε • η r))
      (∫ r in a..b, (Lpsi L y (η r) r + Lpr L y (deriv η r) r)) 0 := by
  have hu : uIcc a b = Icc a b := uIcc_of_le hab
  have hdy : ∀ r ∈ Icc a b, HasDerivAt y (deriv y r) r := fun r hr =>
    ((hy.differentiableOn one_ne_zero r (hI hr)).differentiableAt (hV.mem_nhds (hI hr))).hasDerivAt
  have hdη : ∀ r, HasDerivAt η (deriv η r) r := fun r => (hη.differentiable one_ne_zero r).hasDerivAt
  set c : ℝ × ℝ → ℝ × E × E := fun q => (q.2, y q.2 + q.1 • η q.2, deriv y q.2 + q.1 • deriv η q.2) with hc
  have hfun : (fun ε : ℝ => actR L a b (fun r => y r + ε • η r)) = fun ε => ∫ r in a..b, L (c (ε, r)) := by
    funext ε
    refine intervalIntegral.integral_congr fun r hr => ?_
    rw [hu] at hr
    have : deriv (fun r => y r + ε • η r) r = deriv y r + ε • deriv η r :=
      ((hdy r hr).add ((hdη r).const_smul ε)).deriv
    simp only [hc, this]
  rw [hfun]
  have hyc : ContinuousOn y (Icc a b) := hy.continuousOn.mono hI
  have hy'c : ContinuousOn (deriv y) (Icc a b) := (hy.continuousOn_deriv_of_isOpen hV le_rfl).mono hI
  have hηc := hη.continuous
  have hη'c : Continuous (deriv η) := hη.continuous_deriv le_rfl
  have hcc : ContinuousOn c (univ ×ˢ Icc a b) := by
    have m : MapsTo Prod.snd (univ ×ˢ Icc a b : Set (ℝ × ℝ)) (Icc a b) := fun q hq => hq.2
    refine continuousOn_snd.prodMk (ContinuousOn.prodMk ?_ ?_)
    · exact (hyc.comp continuousOn_snd m).add (by fun_prop)
    · exact (hy'c.comp continuousOn_snd m).add (by fun_prop)
  set D : ℝ × ℝ → ℝ := fun q => fderiv ℝ L (c q) (0, η q.2, deriv η q.2) with hD
  have hDc : ContinuousOn D (univ ×ˢ Icc a b) :=
    ((hL.continuous_fderiv one_ne_zero).comp_continuousOn hcc).clm_apply
      (by fun_prop : Continuous fun q : ℝ × ℝ => ((0 : ℝ), η q.2, deriv η q.2)).continuousOn
  obtain ⟨C, hC⟩ := ((isCompact_closedBall (0 : ℝ) 1).prod (isCompact_Icc (a := a) (b := b))).exists_bound_of_continuousOn
    (hDc.mono (prod_mono (subset_univ _) subset_rfl))
  have sl : ∀ ε : ℝ, MapsTo (fun r => (ε, r)) (Icc a b) (univ ×ˢ Icc a b : Set (ℝ × ℝ)) := fun ε r hr => ⟨trivial, hr⟩
  have hFc : ∀ ε : ℝ, ContinuousOn (fun r => L (c (ε, r))) (uIcc a b) := fun ε => by
    rw [hu]; exact hL.continuous.comp_continuousOn (hcc.comp (by fun_prop) (sl ε))
  have hDc' : ∀ ε : ℝ, ContinuousOn (fun r => D (ε, r)) (uIcc a b) := fun ε => by
    rw [hu]; exact hDc.comp (by fun_prop) (sl ε)
  have key := (intervalIntegral.hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := volume) (a := a) (b := b)
    (F := fun ε r => L (c (ε, r))) (F' := fun ε r => D (ε, r)) (x₀ := (0 : ℝ)) (s := Metric.ball 0 1)
    (bound := fun _ => C) (Metric.ball_mem_nhds 0 one_pos)
    (Eventually.of_forall fun ε => ((hFc ε).intervalIntegrable (μ := volume)).def'.aestronglyMeasurable)
    ((hFc 0).intervalIntegrable)
    (((hDc' 0).intervalIntegrable (μ := volume)).def'.aestronglyMeasurable)
    (Eventually.of_forall fun r hr ε hε => hC (ε, r) ⟨Metric.ball_subset_closedBall hε, by
      rw [uIoc_of_le hab] at hr; exact ⟨hr.1.le, hr.2⟩⟩)
    intervalIntegrable_const
    (Eventually.of_forall fun r _ ε _ => by
      have h1 : HasDerivAt (fun ε : ℝ => c (ε, r)) ((0 : ℝ), η r, deriv η r) ε := by
        refine (hasDerivAt_const ε r).prodMk (HasDerivAt.prodMk ?_ ?_)
        · simpa using ((hasDerivAt_id ε).smul_const (η r)).const_add (y r)
        · simpa using ((hasDerivAt_id ε).smul_const (deriv η r)).const_add (deriv y r)
      exact (hL.differentiable one_ne_zero _).hasFDerivAt.comp_hasDerivAt ε h1)).2
  refine key.congr_deriv (intervalIntegral.integral_congr fun r _ => ?_)
  simp only [hD, hc, Lpsi, Lpr, zero_smul, add_zero]
  rw [← map_add]; simp

/-- dL/dpsi' along the field as a functional. -/
def PrC (L : ℝ × E × E → ℝ) (y : ℝ → E) (r : ℝ) : E →L[ℝ] ℝ :=
  (fderiv ℝ L (cur y r)).comp ((ContinuousLinearMap.inr ℝ ℝ (E × E)).comp (ContinuousLinearMap.inr ℝ E E))

lemma PrC_apply (v : E) (r : ℝ) : PrC L y r v = Lpr L y v r := by simp [PrC, Lpr, cur]

lemma PrC_cd (hL : ContDiff ℝ 2 L) (hV : IsOpen V) (hy : ContDiffOn ℝ 2 y V) : ContDiffOn ℝ 1 (PrC L y) V := by
  have h1 : ContDiffOn ℝ 1 (cur y) V :=
    contDiffOn_id.prodMk ((hy.of_le (by norm_num)).prodMk (hy.deriv_of_isOpen hV (by norm_num)))
  have h2 : ContDiff ℝ 1 (fderiv ℝ L) := hL.fderiv_right (by norm_num)
  exact (h2.comp_contDiffOn h1).clm_comp contDiffOn_const

lemma PrC_deriv (hL : ContDiff ℝ 2 L) (hV : IsOpen V) (hy : ContDiffOn ℝ 2 y V) {r : ℝ} (hr : r ∈ V) :
    HasDerivAt (PrC L y) (deriv (PrC L y) r) r :=
  (((PrC_cd hL hV hy).differentiableOn one_ne_zero r hr).differentiableAt (hV.mem_nhds hr)).hasDerivAt

lemma Lpr_deriv (hL : ContDiff ℝ 2 L) (hV : IsOpen V) (hy : ContDiffOn ℝ 2 y V) {r : ℝ} (hr : r ∈ V) (v : E) :
    HasDerivAt (Lpr L y v) (deriv (PrC L y) r v) r := by
  have h := (PrC_deriv hL hV hy hr).clm_apply (hasDerivAt_const r v)
  simp only [map_zero, add_zero] at h
  exact h.congr_of_eventuallyEq (Eventually.of_forall fun s => (PrC_apply v s).symm)

lemma EL_contOn (hL : ContDiff ℝ 2 L) (hV : IsOpen V) (hy : ContDiffOn ℝ 2 y V) (v : E) :
    ContinuousOn (fun r => Lpsi L y v r - deriv (Lpr L y v) r) V := by
  have h1 : ContinuousOn (fun r => Lpsi L y v r) V :=
    ((hL.continuous_fderiv two_ne_zero).comp_continuousOn (cur_cont hV (hy.of_le (by norm_num)))).clm_apply
      continuousOn_const
  have h2 : ContinuousOn (fun r => deriv (PrC L y) r v) V :=
    ((PrC_cd hL hV hy).continuousOn_deriv_of_isOpen hV le_rfl).clm_apply continuousOn_const
  exact h1.sub (h2.congr fun r hr => (Lpr_deriv hL hV hy hr v).deriv)

lemma rtest_off (hη : RTest a b η) {r : ℝ} (hr : r ∉ Ioo a b) : η r = 0 :=
  image_eq_zero_of_notMem_tsupport fun h => hr (hη.2.2 h)

/-- integration by parts: the first variation is the integral of the Euler-Lagrange expression. -/
lemma first_variation_EL (hL : ContDiff ℝ 2 L) (hab : a < b) (hV : IsOpen V) (hI : Icc a b ⊆ V)
    (hy : ContDiffOn ℝ 2 y V) (hη : RTest a b η) :
    ∫ r in a..b, (Lpsi L y (η r) r + Lpr L y (deriv η r) r) =
      ∫ r in a..b, (Lpsi L y (η r) r - deriv (PrC L y) r (η r)) := by
  have hu : uIcc a b = Icc a b := uIcc_of_le hab.le
  have hη1 : ContDiff ℝ 1 η := hη.1.of_le (by exact_mod_cast le_top)
  have hdη : ∀ r, HasDerivAt η (deriv η r) r := fun r => (hη1.differentiable one_ne_zero r).hasDerivAt
  have cP : ContinuousOn (PrC L y) (uIcc a b) := by rw [hu]; exact (PrC_cd hL hV hy).continuousOn.mono hI
  have cP' : ContinuousOn (deriv (PrC L y)) (uIcc a b) := by
    rw [hu]; exact ((PrC_cd hL hV hy).continuousOn_deriv_of_isOpen hV le_rfl).mono hI
  have cη := hη1.continuous
  have cη' : Continuous (deriv η) := hη1.continuous_deriv le_rfl
  have c1 : ContinuousOn (fun r => Lpsi L y (η r) r) (uIcc a b) := by
    rw [hu]
    exact ((hL.continuous_fderiv two_ne_zero).comp_continuousOn
      ((cur_cont hV (hy.of_le (by norm_num))).mono hI)).clm_apply (by fun_prop)
  have i1 : IntervalIntegrable (fun r => Lpsi L y (η r) r) volume a b := c1.intervalIntegrable
  have i2 : IntervalIntegrable (fun r => deriv (PrC L y) r (η r)) volume a b :=
    (cP'.clm_apply cη.continuousOn).intervalIntegrable
  have i3 : IntervalIntegrable (fun r => PrC L y r (deriv η r)) volume a b :=
    (cP.clm_apply cη'.continuousOn).intervalIntegrable
  have ftc := intervalIntegral.integral_eq_sub_of_hasDerivAt (a := a) (b := b)
    (f := fun r => PrC L y r (η r)) (f' := fun r => deriv (PrC L y) r (η r) + PrC L y r (deriv η r))
    (fun r hr => (PrC_deriv hL hV hy (hI (by rwa [hu] at hr))).clm_apply (hdη r)) (i2.add i3)
  rw [rtest_off hη (r := a) (fun h => lt_irrefl _ h.1), rtest_off hη (r := b) (fun h => lt_irrefl _ h.2),
    map_zero, map_zero, sub_zero, intervalIntegral.integral_add i2 i3] at ftc
  simp only [← PrC_apply]
  rw [intervalIntegral.integral_add i1 i3, intervalIntegral.integral_sub i1 i2]
  linarith

theorem radial_stationary_iff (hL : ContDiff ℝ 2 L) (hab : a < b) (hV : IsOpen V) (hI : Set.Icc a b ⊆ V)
    (hy : ContDiffOn ℝ 2 y V) :
    RStat L a b y ↔ ∀ r ∈ Set.Ioo a b, ∀ v : E, Lpsi L y v r - deriv (Lpr L y v) r = 0 := by
  have hfv : ∀ η, RTest a b η → HasDerivAt (fun ε : ℝ => actR L a b (fun r => y r + ε • η r))
      (∫ r in a..b, (Lpsi L y (η r) r - deriv (PrC L y) r (η r))) 0 := fun η hη =>
    (radial_first_variation (hL.of_le (by norm_num)) hab.le hV hI (hy.of_le (by norm_num))
      (hη.1.of_le (by exact_mod_cast le_top))).congr_deriv (first_variation_EL hL hab hV hI hy hη)
  constructor
  · intro hst r hr v
    set g : ℝ → ℝ := fun r => Lpsi L y v r - deriv (Lpr L y v) r with hg
    have hgc : ContinuousOn g (Ioo a b) := (EL_contOn hL hV hy v).mono (Ioo_subset_Icc_self.trans hI)
    have hae := isOpen_Ioo.ae_eq_zero_of_integral_contDiff_smul_eq_zero (μ := volume)
      (hgc.locallyIntegrableOn measurableSet_Ioo) (fun φ hφ hcs hsU => by
        have ht : RTest a b (fun r => φ r • v) := ⟨hφ.smul contDiff_const, hcs.smul_right,
          (tsupport_smul_subset_left φ (fun _ => v)).trans hsU⟩
        have h0 := (hfv _ ht).unique (hst _ ht)
        have e1 : ∫ r in a..b, (Lpsi L y (φ r • v) r - deriv (PrC L y) r (φ r • v)) = ∫ r in a..b, φ r • g r := by
          refine intervalIntegral.integral_congr fun r hr => ?_
          rw [uIcc_of_le hab.le] at hr
          have h2 : Lpsi L y (φ r • v) r = φ r • Lpsi L y v r := by
            unfold Lpsi; rw [← map_smul]; simp
          simp only [h2, map_smul, hg, (Lpr_deriv hL hV hy (hI hr) v).deriv]
          simp only [smul_eq_mul]; ring
        rw [e1, intervalIntegral.integral_of_le hab.le, ← integral_Icc_eq_integral_Ioc,
          setIntegral_eq_integral_of_forall_compl_eq_zero (fun r hr => by
            have : φ r = 0 := image_eq_zero_of_notMem_tsupport fun h => hr (Ioo_subset_Icc_self (hsU h))
            rw [this, zero_smul])] at h0
        exact h0)
    have hres : g =ᵐ[volume.restrict (Ioo a b)] 0 := (ae_restrict_iff' measurableSet_Ioo).mpr hae
    exact Measure.eqOn_open_of_ae_eq hres isOpen_Ioo hgc continuousOn_const hr
  · intro h η hη
    refine (hfv η hη).congr_deriv ?_
    rw [intervalIntegral.integral_congr (g := fun _ => (0 : ℝ))]
    · simp
    intro r hr
    rw [uIcc_of_le hab.le] at hr
    by_cases hr' : r ∈ Ioo a b
    · have := h r hr' (η r)
      rwa [(Lpr_deriv hL hV hy (hI hr) (η r)).deriv] at this
    · have h0 : ((0 : ℝ), (0 : E), (0 : E)) = 0 := rfl
      simp only [rtest_off hη hr', Lpsi, map_zero, sub_zero, h0]

end radial

/-! ## KM3's radial action -/

lemma L1pair_cd (alpha : ℝ) : ContDiff ℝ 2 (L1pair alpha) := by
  unfold L1pair DRV1.L1; fun_prop

section km3
variable {alpha a b : ℝ} {V : Set ℝ} {n z : ℝ → ℝ}

lemma L1pair_psi (q : ℝ × (ℝ × ℝ) × (ℝ × ℝ)) (v : ℝ × ℝ) :
    fderiv ℝ (L1pair alpha) q (0, v, 0) = DRV1.L1 alpha q.1 q.2.1.1 q.2.1.2 q.2.2.1 q.2.2.2 * (v.1 + v.2) := by
  have hd : HasFDerivAt (L1pair alpha) (fderiv ℝ (L1pair alpha) q) (q + (0 : ℝ) • ((0 : ℝ), v, (0 : ℝ × ℝ))) := by
    simpa using ((L1pair_cd alpha).differentiable two_ne_zero q).hasFDerivAt
  have hl : HasDerivAt (fun t : ℝ => q + t • ((0 : ℝ), v, (0 : ℝ × ℝ))) ((0 : ℝ), v, (0 : ℝ × ℝ)) 0 := by
    simpa using ((hasDerivAt_id (0 : ℝ)).smul_const ((0 : ℝ), v, (0 : ℝ × ℝ))).const_add q
  have h1 := hd.comp_hasDerivAt (0 : ℝ) hl
  have h2 : HasDerivAt (fun t : ℝ => q.1 ^ 2 * Real.exp ((q.2.1.1 + t * v.1) + (q.2.1.2 + t * v.2)) *
      (4 * q.2.2.1 * q.2.2.2 + 2 * q.2.2.2 ^ 2 + alpha * q.2.2.1 ^ 2))
      (DRV1.L1 alpha q.1 q.2.1.1 q.2.1.2 q.2.2.1 q.2.2.2 * (v.1 + v.2)) 0 := by
    have e1 : HasDerivAt (fun t : ℝ => (q.2.1.1 + t * v.1) + (q.2.1.2 + t * v.2)) (v.1 + v.2) 0 :=
      ((((hasDerivAt_id (0 : ℝ)).mul_const v.1).const_add q.2.1.1).add
        (((hasDerivAt_id (0 : ℝ)).mul_const v.2).const_add q.2.1.2)).congr_deriv (by simp)
    refine ((e1.exp.const_mul (q.1 ^ 2)).mul_const _).congr_deriv ?_
    unfold DRV1.L1; simp; ring
  refine h1.unique (h2.congr_of_eventuallyEq (Eventually.of_forall fun t => ?_))
  simp [L1pair, DRV1.L1]

lemma L1pair_pr (q : ℝ × (ℝ × ℝ) × (ℝ × ℝ)) (v : ℝ × ℝ) :
    fderiv ℝ (L1pair alpha) q (0, 0, v) = q.1 ^ 2 * Real.exp (q.2.1.1 + q.2.1.2) *
      ((4 * q.2.2.2 + 2 * alpha * q.2.2.1) * v.1 + (4 * q.2.2.1 + 4 * q.2.2.2) * v.2) := by
  have hd : HasFDerivAt (L1pair alpha) (fderiv ℝ (L1pair alpha) q) (q + (0 : ℝ) • ((0 : ℝ), (0 : ℝ × ℝ), v)) := by
    simpa using ((L1pair_cd alpha).differentiable two_ne_zero q).hasFDerivAt
  have hl : HasDerivAt (fun t : ℝ => q + t • ((0 : ℝ), (0 : ℝ × ℝ), v)) ((0 : ℝ), (0 : ℝ × ℝ), v) 0 := by
    simpa using ((hasDerivAt_id (0 : ℝ)).smul_const ((0 : ℝ), (0 : ℝ × ℝ), v)).const_add q
  have h1 := hd.comp_hasDerivAt (0 : ℝ) hl
  have n1 : HasDerivAt (fun t : ℝ => q.2.2.1 + t * v.1) v.1 0 := by
    simpa using ((hasDerivAt_id (0 : ℝ)).mul_const v.1).const_add q.2.2.1
  have n2 : HasDerivAt (fun t : ℝ => q.2.2.2 + t * v.2) v.2 0 := by
    simpa using ((hasDerivAt_id (0 : ℝ)).mul_const v.2).const_add q.2.2.2
  have h2 : HasDerivAt (fun t : ℝ => q.1 ^ 2 * Real.exp (q.2.1.1 + q.2.1.2) *
      (4 * ((q.2.2.1 + t * v.1) * (q.2.2.2 + t * v.2)) + 2 * ((q.2.2.2 + t * v.2) * (q.2.2.2 + t * v.2)) +
        alpha * ((q.2.2.1 + t * v.1) * (q.2.2.1 + t * v.1))))
      (q.1 ^ 2 * Real.exp (q.2.1.1 + q.2.1.2) *
      ((4 * q.2.2.2 + 2 * alpha * q.2.2.1) * v.1 + (4 * q.2.2.1 + 4 * q.2.2.2) * v.2)) 0 := by
    refine ((((n1.mul n2).const_mul 4).add ((n2.mul n2).const_mul 2)).add
      ((n1.mul n1).const_mul alpha)).const_mul _ |>.congr_deriv ?_
    simp only [zero_mul, add_zero]; ring
  refine h1.unique (h2.congr_of_eventuallyEq (Eventually.of_forall fun t => ?_))
  simp only [L1pair, DRV1.L1, Function.comp, Prod.fst_add, Prod.snd_add, Prod.smul_fst, Prod.smul_snd, smul_zero,
    add_zero, smul_eq_mul]
  ring

theorem km3_stationary_iff (alpha : ℝ) (hab : a < b) (hV : IsOpen V) (hI : Set.Icc a b ⊆ V)
    (hn : ContDiffOn ℝ 2 n V) (hz : ContDiffOn ℝ 2 z V) :
    RStat (L1pair alpha) a b (fun r => (n r, z r)) ↔
      ∀ r ∈ Set.Ioo a b,
        DRV1.Bn alpha r (deriv n r) (deriv (deriv n) r) (deriv z r) (deriv (deriv z) r) = 0 ∧
        DRV1.Bz alpha r (deriv n r) (deriv (deriv n) r) (deriv z r) (deriv (deriv z) r) = 0 := by
  rw [radial_stationary_iff (L1pair_cd alpha) hab hV hI (hn.prodMk hz)]
  have d1 : ∀ {f : ℝ → ℝ}, ContDiffOn ℝ 2 f V → ∀ r ∈ V, HasDerivAt f (deriv f r) r := fun hf r hr =>
    ((hf.differentiableOn two_ne_zero r hr).differentiableAt (hV.mem_nhds hr)).hasDerivAt
  have d2 : ∀ {f : ℝ → ℝ}, ContDiffOn ℝ 2 f V → ∀ r ∈ V, HasDerivAt (deriv f) (deriv (deriv f) r) r := fun hf r hr =>
    (((hf.deriv_of_isOpen (m := 1) hV (by norm_num)).differentiableOn one_ne_zero r hr).differentiableAt
      (hV.mem_nhds hr)).hasDerivAt
  have dp : ∀ r ∈ V, deriv (fun s => (n s, z s)) r = (deriv n r, deriv z r) := fun r hr =>
    ((d1 hn r hr).prodMk (d1 hz r hr)).deriv
  refine forall₂_congr fun r hr => ?_
  have hrV : r ∈ V := hI (Ioo_subset_Icc_self hr)
  obtain ⟨Pn, hPn, en⟩ := DRV1.EL_n_formula alpha r n z (deriv n) (deriv z) _ _ _ _ (d1 hn r hrV) (d1 hz r hrV)
    (d2 hn r hrV) (d2 hz r hrV) rfl rfl
  obtain ⟨Pz, hPz, ez⟩ := DRV1.EL_z_formula alpha r n z (deriv n) (deriv z) _ _ _ _ (d1 hn r hrV) (d1 hz r hrV)
    (d2 hn r hrV) (d2 hz r hrV) rfl rfl
  have hder : ∀ v : ℝ × ℝ, deriv (Lpr (L1pair alpha) (fun s => (n s, z s)) v) r = Pn * v.1 + Pz * v.2 := by
    intro v
    refine ((((hPn.mul_const v.1).add (hPz.mul_const v.2))).congr_of_eventuallyEq ?_).deriv
    filter_upwards [hV.mem_nhds hrV] with s hs
    simp only [Lpr, L1pair_pr, dp s hs]; simp only [Pi.add_apply]; ring
  have hval : ∀ v : ℝ × ℝ, Lpsi (L1pair alpha) (fun s => (n s, z s)) v r -
      deriv (Lpr (L1pair alpha) (fun s => (n s, z s)) v) r =
      Real.exp (n r + z r) * (DRV1.Bn alpha r (deriv n r) (deriv (deriv n) r) (deriv z r) (deriv (deriv z) r) * v.1 +
        DRV1.Bz alpha r (deriv n r) (deriv (deriv n) r) (deriv z r) (deriv (deriv z) r) * v.2) := by
    intro v
    rw [hder v]
    simp only [Lpsi, L1pair_psi, dp r hrV]
    linear_combination v.1 * en + v.2 * ez
  simp only [hval]
  have he := (Real.exp_pos (n r + z r)).ne'
  constructor
  · intro h
    exact ⟨by simpa [he] using h (1, 0), by simpa [he] using h (0, 1)⟩
  · rintro ⟨h1, h2⟩ v
    rw [h1, h2]; ring

end km3

/-! ## T5 -/

theorem coeff2_zero_iff (C2 C3 C4 : ℝ) (u : ℝ → ℝ) (hu : Continuous u) (hu0 : u 0 = 0) :
    Filter.Tendsto (fun e => Real.exp (u e) * (e ^ 2 * C2 + e ^ 3 * C3 + e ^ 4 * C4) / e ^ 2)
      (nhdsWithin 0 {0}ᶜ) (nhds 0) ↔ C2 = 0 := by
  have h := DRV1.coeff2_limit C2 C3 C4 u hu hu0
  exact ⟨fun h0 => tendsto_nhds_unique h h0, fun h0 => h0 ▸ h⟩

theorem ansatz_order2_iff (alpha b d m r : ℝ) (ha : alpha ≠ 2) (hm : m ≠ 0) (hr : r ≠ 0) (u : ℝ → ℝ)
    (hu : Continuous u) (hu0 : u 0 = 0) :
    (Filter.Tendsto (fun e => Real.exp (u e) * DRV1.Bn alpha r (DRV1.aN1 e m r b) (DRV1.aN2 e m r b)
        (DRV1.aZ1 e m r 1 d) (DRV1.aZ2 e m r 1 d) / e ^ 2) (nhdsWithin 0 {0}ᶜ) (nhds 0) ∧
      Filter.Tendsto (fun e => Real.exp (u e) * DRV1.Bz alpha r (DRV1.aN1 e m r b) (DRV1.aN2 e m r b)
        (DRV1.aZ1 e m r 1 d) (DRV1.aZ2 e m r 1 d) / e ^ 2) (nhdsWithin 0 {0}ᶜ) (nhds 0)) ↔
      b = 0 ∧ d = (alpha - 2) / 8 := by
  simp only [DRV1.series_n _ _ _ _ _ _ _ hr, DRV1.series_z _ _ _ _ _ _ _ hr]
  rw [coeff2_zero_iff _ _ _ u hu hu0, coeff2_zero_iff _ _ _ u hu hu0]
  constructor
  · rintro ⟨h1, h2⟩
    exact DRV1.beta_from_action alpha b d m r ha hm hr h1 h2
  · rintro ⟨rfl, rfl⟩
    constructor <;> · simp only [DRV1.eqN, DRV1.eqZ]; ring

end OPR4
end
