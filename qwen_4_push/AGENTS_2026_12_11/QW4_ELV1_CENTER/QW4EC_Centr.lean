import QW4EC_Form

/-!
# QW4EC_Centr — weak-form energy conservation for the galaxy medium at the centre (C-d, C-e, W1)

Lane QW4_ELV1_CENTER, wave 2026-12-11. Criteria: `FROZEN_CRITERIA.md`. Carl's decision (2026-12-11).
Information only: this adopts nothing and changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

The record's galaxy medium `galG` is only continuous (`continuous_galG`); its flux is O(|x|) at the
centre, so the pointwise energy identity of `local_conservation` fails AT the centre (the flux is not
differentiable there). The integrated identity survives. For A > 0, psi C^2 with compact support on
the window (-1, T+1) and the wave equation asked ONLY off the centre worldline:

  C-d `energy_conserved_galaxy_weak`: energy A (GALift) psi t = energy A (GALift) psi s on the window.

Proof route (the criteria's frozen route): the slice integrand e(t,y) = eDen ... (emb t y) is
differentiated in t with the medium HELD AT THE FIXED SPATIAL POINT y, so no differentiability of
`galG` is used; off the centre the derivative equals the spatial divergence of the energy current
(`local_conservation`), a.e. in y (`ae_ne_zero3`); the divergence integral over R^3 vanishes by an
excision argument: a smooth cutoff chi_eps (zero near the centre, one outside r = eps), Mathlib's
integration-by-parts lemma for (chi_eps, current) (whose hypotheses only ask differentiability on the
other factor's support), the flux bound |current| <= C r, and the sup-norm ball volume. No hypothesis
beyond the criteria's set is used.
-/

open Set Filter Topology MeasureTheory Finset

namespace QW4EC

open ELV1.D3

/-! ## A. a smooth cutoff: zero near the centre, one outside r = eps -/

/-- chi_eps(y) = smoothTransition ((4|y|^2 - eps^2)/(3 eps^2)): 0 for |y|^2 <= eps^2/4, 1 for eps^2 <= |y|^2 -/
noncomputable def cut (ε : ℝ) (y : Fin 3 → ℝ) : ℝ :=
  Real.smoothTransition ((4 * sq3 y - ε ^ 2) / (3 * ε ^ 2))

theorem pdi_comp3 {g : ℝ → ℝ} {g' : ℝ} {f : (Fin 3 → ℝ) → ℝ} {y : Fin 3 → ℝ}
    (hg : HasDerivAt g g' (f y)) (hf : DifferentiableAt ℝ f y) (μ : Fin 3) :
    pdi (fun z : Fin 3 → ℝ => g (f z)) μ y = g' * pdi f μ y := by
  have h := hg.comp_hasFDerivAt y hf.hasFDerivAt
  unfold pdi
  rw [show (fun z : Fin 3 → ℝ => g (f z)) = g ∘ f from rfl, h.fderiv]
  simp

theorem hasDerivAt_phase (ε : ℝ) (s : ℝ) :
    HasDerivAt (fun s : ℝ => (4 * s - ε ^ 2) / (3 * ε ^ 2)) (4 / (3 * ε ^ 2)) s := by
  have h1 : HasDerivAt (fun s : ℝ => 4 * s - ε ^ 2) 4 s := by
    simpa using ((hasDerivAt_id s).const_mul 4).sub_const (ε ^ 2)
  have h2 : HasDerivAt (fun s : ℝ => (4 * s - ε ^ 2) / (3 * ε ^ 2)) (4 / (3 * ε ^ 2)) s := by
    simpa using h1.div_const (3 * ε ^ 2)
  exact h2

theorem pdi_div_const {c : ℝ} {f : (Fin 3 → ℝ) → ℝ} {y : Fin 3 → ℝ}
    (hf : DifferentiableAt ℝ f y) (j : Fin 3) :
    pdi (fun z => f z / c) j y = pdi f j y / c := by
  have e : (fun z : Fin 3 → ℝ => f z / c) = fun z => c⁻¹ * f z := by
    funext z; rw [div_eq_inv_mul]
  rw [e, pdi_const_mul c⁻¹ hf j, div_eq_inv_mul]

theorem cut_zero {ε : ℝ} (hε : 0 < ε) {y : Fin 3 → ℝ} (hy : sq3 y ≤ ε ^ 2 / 4) :
    cut ε y = 0 := by
  unfold cut
  refine Real.smoothTransition.zero_of_nonpos (div_nonpos_of_nonpos_of_nonneg ?_ (by positivity))
  nlinarith

theorem cut_one {ε : ℝ} (hε : 0 < ε) {y : Fin 3 → ℝ} (hy : ε ^ 2 ≤ sq3 y) :
    cut ε y = 1 := by
  unfold cut
  refine Real.smoothTransition.one_of_one_le ?_
  rw [le_div_iff₀ (by positivity)]
  nlinarith

theorem cut_nonneg (ε : ℝ) (y : Fin 3 → ℝ) : 0 ≤ cut ε y := Real.smoothTransition.nonneg _

theorem cut_le_one (ε : ℝ) (y : Fin 3 → ℝ) : cut ε y ≤ 1 := Real.smoothTransition.le_one _

theorem contDiff_cut {ε : ℝ} (hε : ε ≠ 0) : ContDiff ℝ 1 (cut ε) := by
  unfold cut
  have h1 : ContDiff ℝ 1 (fun z : Fin 3 → ℝ => (4 * sq3 z - ε ^ 2) / (3 * ε ^ 2)) := by
    unfold sq3
    fun_prop
  exact Real.smoothTransition.contDiff.comp h1

theorem continuous_cut {ε : ℝ} (hε : ε ≠ 0) : Continuous (cut ε) := (contDiff_cut hε).continuous

theorem pdi_sq3 (j : Fin 3) (y : Fin 3 → ℝ) : pdi (fun z : Fin 3 → ℝ => sq3 z) j y = 2 * y j := by
  unfold sq3
  rw [pdi_sum _ (fun k _ => by fun_prop)]
  simp only [pdi_pow2 (differentiableAt_apply _ _), pdi_coord]
  rw [Finset.sum_eq_single j]
  · simp
  · intro k _ hk
    simp [Pi.single_apply, hk]
  · simp

theorem pdi_cutphase {ε : ℝ} (hε : 0 < ε) (j : Fin 3) (y : Fin 3 → ℝ) :
    pdi (fun z : Fin 3 → ℝ => (4 * sq3 z - ε ^ 2) / (3 * ε ^ 2)) j y = 8 * y j / (3 * ε ^ 2) := by
  have hsq : DifferentiableAt ℝ (fun z : Fin 3 → ℝ => sq3 z) y :=
    contDiff_sq3_fin3.differentiable (by norm_num) y
  have hp := pdi_comp3 (g := fun s : ℝ => (4 * s - ε ^ 2) / (3 * ε ^ 2))
    (g' := 4 / (3 * ε ^ 2)) (hasDerivAt_phase ε (sq3 y)) hsq j
  rw [hp, pdi_sq3]
  ring

theorem pdi_cut {ε : ℝ} (hε : 0 < ε) (j : Fin 3) (y : Fin 3 → ℝ) :
    pdi (cut ε) j y = deriv Real.smoothTransition ((4 * sq3 y - ε ^ 2) / (3 * ε ^ 2)) *
      (8 * y j / (3 * ε ^ 2)) := by
  have hsq : DifferentiableAt ℝ (fun z : Fin 3 → ℝ => sq3 z) y :=
    contDiff_sq3_fin3.differentiable (by norm_num) y
  have hφ : DifferentiableAt ℝ (fun z : Fin 3 → ℝ => (4 * sq3 z - ε ^ 2) / (3 * ε ^ 2)) y :=
    (hasDerivAt_phase ε (sq3 y)).differentiableAt.comp y hsq
  have hst : HasDerivAt Real.smoothTransition
      (deriv Real.smoothTransition ((4 * sq3 y - ε ^ 2) / (3 * ε ^ 2)))
      ((4 * sq3 y - ε ^ 2) / (3 * ε ^ 2)) :=
    ((Real.smoothTransition.contDiff (n := 2)).differentiable (by norm_num) _).hasDerivAt
  rw [show cut ε = fun z => Real.smoothTransition ((4 * sq3 z - ε ^ 2) / (3 * ε ^ 2)) from rfl]
  rw [pdi_comp3 hst hφ j, pdi_cutphase hε j y]

theorem pdi_cut_eq_zero {ε : ℝ} (hε : 0 < ε) {y : Fin 3 → ℝ} (hy : ε ^ 2 < sq3 y) (j : Fin 3) :
    pdi (cut ε) j y = 0 := by
  rw [pdi_cut hε j y]
  have h1 : 1 < (4 * sq3 y - ε ^ 2) / (3 * ε ^ 2) := by
    rw [lt_div_iff₀ (by positivity)]
    nlinarith
  have hev : Real.smoothTransition =ᶠ[𝓝 ((4 * sq3 y - ε ^ 2) / (3 * ε ^ 2))] fun _ => (1 : ℝ) := by
    filter_upwards [Ioi_mem_nhds h1] with u hu
    exact Real.smoothTransition.one_of_one_le hu.le
  have hz : deriv Real.smoothTransition ((4 * sq3 y - ε ^ 2) / (3 * ε ^ 2)) = 0 := by
    rw [hev.deriv_eq]
    simp
  rw [hz, zero_mul]

/-- the transition function's derivative is bounded -/
theorem exists_deriv_smoothTransition_bound :
    ∃ M : ℝ, 0 ≤ M ∧ ∀ s : ℝ, |deriv Real.smoothTransition s| ≤ M := by
  have hst2 : ContDiff ℝ 2 Real.smoothTransition := Real.smoothTransition.contDiff
  have hcont : Continuous (deriv Real.smoothTransition) := hst2.continuous_deriv (by norm_num)
  obtain ⟨M, hM⟩ := (isCompact_Icc (a := (0 : ℝ)) (b := 1)).exists_bound_of_continuousOn
    hcont.continuousOn
  refine ⟨max M 0, le_max_right _ _, fun s => ?_⟩
  rcases le_or_gt s 0 with hs | hs
  · rcases lt_or_eq_of_le hs with hs' | rfl
    · have hzero : Real.smoothTransition =ᶠ[𝓝 s] fun _ => (0 : ℝ) := by
        filter_upwards [Iio_mem_nhds hs'] with u hu
        exact Real.smoothTransition.zero_of_nonpos hu.le
      rw [hzero.deriv_eq]
      simp only [deriv_const', abs_zero]
      exact le_max_right _ _
    · have h2 : ‖deriv Real.smoothTransition 0‖ ≤ M := hM 0 (by constructor <;> norm_num)
      rw [Real.norm_eq_abs] at h2
      exact h2.trans (le_max_left _ _)
  rcases le_or_gt s 1 with hs1 | hs1
  · have h2 : ‖deriv Real.smoothTransition s‖ ≤ M := hM s (by constructor <;> linarith)
    rw [Real.norm_eq_abs] at h2
    exact h2.trans (le_max_left _ _)
  · have hone : Real.smoothTransition =ᶠ[𝓝 s] fun _ => (1 : ℝ) := by
      filter_upwards [Ioi_mem_nhds hs1] with u hu
      exact Real.smoothTransition.one_of_one_le hu.le
    rw [hone.deriv_eq]
    simp only [deriv_const', abs_zero]
    exact le_max_right _ _

/-- |d_j chi_eps| <= M |y_j| / eps^2 with M independent of eps -/
theorem cut_pdi_bound :
    ∃ M : ℝ, 0 ≤ M ∧ ∀ (ε : ℝ), 0 < ε → ∀ (j : Fin 3) (y : Fin 3 → ℝ),
      |pdi (cut ε) j y| ≤ M * |y j| / ε ^ 2 := by
  obtain ⟨M0, hM00, hM0⟩ := exists_deriv_smoothTransition_bound
  refine ⟨M0 * 8 / 3, by nlinarith [hM00], fun ε hε j y => ?_⟩
  rw [pdi_cut hε j y, abs_mul]
  have h1 : |deriv Real.smoothTransition ((4 * sq3 y - ε ^ 2) / (3 * ε ^ 2))| ≤ M0 := hM0 _
  have h2 : |8 * y j / (3 * ε ^ 2)| = 8 * |y j| / (3 * ε ^ 2) := by
    rw [abs_div, abs_mul, abs_of_pos (by norm_num : (0 : ℝ) < 8),
      abs_of_pos (by positivity : (0 : ℝ) < 3 * ε ^ 2)]
    try ring_nf
  rw [h2]
  calc |deriv Real.smoothTransition ((4 * sq3 y - ε ^ 2) / (3 * ε ^ 2))| * (8 * |y j| / (3 * ε ^ 2)) ≤
        M0 * (8 * |y j| / (3 * ε ^ 2)) := by gcongr
    _ = M0 * 8 / 3 * |y j| / ε ^ 2 := by ring

/-! ## B. volume of the small ball, an integral bound, and the excision lemma -/

theorem volume_sq3_le {ε : ℝ} (hε : 0 < ε) :
    volume {y : Fin 3 → ℝ | sq3 y ≤ ε ^ 2} ≤ ENNReal.ofReal ((2 * ε) ^ 3) := by
  have hsub : {y : Fin 3 → ℝ | sq3 y ≤ ε ^ 2} ⊆
      Set.pi univ (fun _ : Fin 3 => Metric.closedBall (0 : ℝ) ε) := by
    intro y hy
    simp only [mem_setOf_eq] at hy
    intro k _
    rw [Metric.mem_closedBall, Real.dist_eq, sub_zero]
    have h1 : y k ^ 2 ≤ sq3 y := by
      rw [sq3]
      exact Finset.single_le_sum (f := fun k => y k ^ 2) (fun i _ => sq_nonneg _) (mem_univ k)
    rw [abs_le]
    constructor
    · nlinarith [sq_nonneg (y k + ε)]
    · nlinarith [sq_nonneg (y k - ε)]
  refine (measure_mono hsub).trans_eq ?_
  rw [MeasureTheory.volume_pi_pi]
  simp only [Real.volume_closedBall]
  rw [Finset.prod_const, Finset.card_univ, Fintype.card_fin]
  rw [← ENNReal.ofReal_pow (by positivity)]

theorem measurableSet_sq3_le (ε : ℝ) : MeasurableSet {y : Fin 3 → ℝ | sq3 y ≤ ε ^ 2} :=
  measurableSet_le continuous_sq3.measurable measurable_const

theorem volume_sq3_le_lt_top (ε : ℝ) : volume {y : Fin 3 → ℝ | sq3 y ≤ ε ^ 2} < ⊤ := by
  have hsub : {y : Fin 3 → ℝ | sq3 y ≤ ε ^ 2} ⊆ {y : Fin 3 → ℝ | sq3 y ≤ (|ε| + 1) ^ 2} := by
    intro y hy
    simp only [mem_setOf_eq] at hy ⊢
    nlinarith [abs_nonneg ε, sq_nonneg (|ε| + 1 - |ε|), sq_abs ε]
  refine lt_of_le_of_lt (measure_mono hsub) ?_
  exact lt_of_le_of_lt (volume_sq3_le (ε := |ε| + 1) (by positivity)) ENNReal.ofReal_lt_top

/-- |int f| <= C * volume s when f is supported in s and |f| <= C -/
theorem integral_abs_le_of_support {s : Set (Fin 3 → ℝ)} (hs : MeasurableSet s)
    {f : (Fin 3 → ℝ) → ℝ} (hfi : Integrable f) {C : ℝ}
    (hfin : volume s < ⊤) (hsupp : ∀ y, y ∉ s → f y = 0) (hbd : ∀ y, ‖f y‖ ≤ C) :
    ‖∫ y, f y‖ ≤ C * (volume s).toReal := by
  refine (norm_integral_le_integral_norm f).trans ?_
  have h1 : ∫ y, ‖f y‖ ≤ ∫ y, C * (s.indicator (fun _ => (1 : ℝ)) y) := by
    refine integral_mono hfi.norm ?_ ?_
    · exact ((integrableOn_const hfin.ne).integrable_indicator hs).const_mul C
    · intro y
      by_cases hy : y ∈ s
      · rw [show (fun y => C * s.indicator (fun _ => (1 : ℝ)) y) y = C * 1 from by
          simp [indicator_of_mem hy]]
        rw [mul_one]; exact hbd y
      · rw [show (fun y => C * s.indicator (fun _ => (1 : ℝ)) y) y = C * 0 from by
          simp [indicator_of_notMem hy]]
        simp [hsupp y hy]
  refine h1.trans ?_
  rw [integral_const_mul]
  have h2 : ∫ y, s.indicator (fun _ => (1 : ℝ)) y = (volume s).toReal := by
    simpa [Pi.one_def, Measure.real] using integral_indicator_one (μ := volume) (s := s) hs
  rw [h2]

/-- EXCISION: a compactly supported continuous current, C^1 off the centre and O(|x|) there, has
    divergence with vanishing integral, when that divergence is continuous and compactly supported. -/
theorem flux_integral_zero {c : Fin 3 → (Fin 3 → ℝ) → ℝ} {Ks : Set (Fin 3 → ℝ)}
    (hKs : IsCompact Ks) (hc : ∀ j, Continuous (c j))
    (hc1 : ∀ j, ∀ y : Fin 3 → ℝ, y ≠ 0 → ContDiffAt ℝ 1 (c j) y)
    (hsupp : ∀ j, ∀ y, y ∉ Ks → c j y = 0)
    {C : ℝ} (hC0 : 0 ≤ C) (hC : ∀ j y, |c j y| ≤ C * Real.sqrt (sq3 y))
    {g : (Fin 3 → ℝ) → ℝ} (hg : Continuous g) (hgsupp : ∀ y, y ∉ Ks → g y = 0)
    {Cg : ℝ} (hCg0 : 0 ≤ Cg) (hCg : ∀ y, |g y| ≤ Cg)
    (hdiv : ∀ y, y ≠ 0 → g y = ∑ j : Fin 3, pdi (c j) j y) :
    ∫ y, g y = 0 := by
  obtain ⟨M, hM0, hMb⟩ := cut_pdi_bound
  have hCsupp : ∀ j, ∀ y, y ∉ Ks → pdi (c j) j y = 0 := fun j =>
    pdi_zero_on hKs.isClosed.isOpen_compl (fun z hz => hsupp j z hz) j
  -- integrability of chi * pdi (c j): continuous everywhere (the junk of pdi at 0 is multiplied by 0)
  have hIntχc : ∀ (ε : ℝ), 0 < ε → ∀ j, Integrable (fun y => cut ε y * pdi (c j) j y) := by
    intro ε hε j
    have hχC : ContDiff ℝ 1 (cut ε) := contDiff_cut hε.ne'
    have hcont : Continuous (fun y => cut ε y * pdi (c j) j y) := by
      rw [continuous_iff_continuousAt]
      intro y
      by_cases hy : sq3 y < ε ^ 2 / 4
      · have hopen : IsOpen {z : Fin 3 → ℝ | sq3 z < ε ^ 2 / 4} :=
          isOpen_lt continuous_sq3 continuous_const
        have hev : (fun z => cut ε z * pdi (c j) j z) =ᶠ[𝓝 y] fun _ => 0 := by
          filter_upwards [hopen.mem_nhds hy] with z hz
          rw [cut_zero hε hz.le, zero_mul]
        exact continuousAt_const.congr hev.symm
      · push_neg at hy
        have hy0 : y ≠ 0 := by
          intro h
          rw [h] at hy
          simp [sq3] at hy
          have hp := pow_pos hε 2
          linarith
        have hc1' : ContDiffAt ℝ 1 (c j) y := hc1 j y hy0
        have hfderiv : ContinuousAt (fun y : Fin 3 → ℝ => fderiv ℝ (c j) y) y :=
          hc1'.continuousAt_fderiv (by norm_num)
        have hpdi : ContinuousAt (fun y : Fin 3 → ℝ => pdi (c j) j y) y := by
          have h := hfderiv.clm_apply
            (continuousAt_const (x := y) (y := (Pi.single j 1 : Fin 3 → ℝ)))
          simpa [pdi] using h
        exact hχC.continuous.continuousAt.mul hpdi
    exact integrable_of_zero_off hKs hcont.continuousOn (fun y hy => by rw [hCsupp j y hy, mul_zero])
  -- integrability of pdi chi * c
  have hIntcχ : ∀ (ε : ℝ), 0 < ε → ∀ j, Integrable (fun y => pdi (cut ε) j y * c j y) := by
    intro ε hε j
    have hχC : ContDiff ℝ 1 (cut ε) := contDiff_cut hε.ne'
    refine integrable_of_zero_off hKs ?_ (fun y hy => by rw [hsupp j y hy, mul_zero])
    exact ((continuous_pdi hχC j).mul (hc j)).continuousOn
  -- integrability of chi * g and (1 - chi) * g
  have hIntχg : ∀ (ε : ℝ), 0 < ε → Integrable (fun y => cut ε y * g y) := by
    intro ε hε
    exact integrable_of_zero_off hKs ((continuous_cut hε.ne').mul hg).continuousOn
      (fun y hy => by rw [hgsupp y hy, mul_zero])
  have hInt1χg : ∀ (ε : ℝ), 0 < ε → Integrable (fun y => (1 - cut ε y) * g y) := by
    intro ε hε
    exact integrable_of_zero_off hKs
      (((continuous_const.sub (continuous_cut hε.ne')).mul hg).continuousOn)
      (fun y hy => by rw [hgsupp y hy, mul_zero])
  -- the key estimate at scale eps
  have key : ∀ ε : ℝ, 0 < ε →
      |∫ y, g y| ≤ (8 * Cg + 3 * (8 * (C * M))) * ε ^ 3 := by
    intro ε hε
    have hχC : ContDiff ℝ 1 (cut ε) := contDiff_cut hε.ne'
    have hχc : Continuous (cut ε) := hχC.continuous
    have hχ1 : ∀ y, ε ^ 2 ≤ sq3 y → cut ε y = 1 := fun y hy => cut_one hε hy
    have htsupp : tsupport (cut ε) ⊆ {y : Fin 3 → ℝ | ε ^ 2 / 4 ≤ sq3 y} := by
      have hopen : IsOpen {y : Fin 3 → ℝ | sq3 y < ε ^ 2 / 4} :=
        isOpen_lt continuous_sq3 continuous_const
      have hsub : Function.support (cut ε) ⊆ {y : Fin 3 → ℝ | sq3 y < ε ^ 2 / 4}ᶜ := by
        intro y hy
        simp only [Function.mem_support, Set.mem_compl_iff, Set.mem_setOf_eq] at hy ⊢
        intro hlt
        exact hy (cut_zero hε hlt.le)
      have hcl := closure_minimal hsub hopen.isClosed_compl
      intro y hy
      exact not_lt.mp (by simpa using hcl hy)
    have hIBP : ∀ j, ∫ y, cut ε y * pdi (c j) j y = -∫ y, pdi (cut ε) j y * c j y := by
      intro j
      exact integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable
        (μ := volume) (f := fun y => cut ε y) (g := c j) (v := Pi.single j 1)
        (hIntcχ ε hε j) (hIntχc ε hε j)
        (integrable_of_zero_off hKs ((hχc.mul (hc j))).continuousOn
          (fun y hy => by rw [hsupp j y hy, mul_zero]))
        (fun y _ => hχC.differentiable one_ne_zero y)
        (fun y hy => (hc1 j y (by
          have hyge : ε ^ 2 / 4 ≤ sq3 y := htsupp hy
          intro h
          rw [h] at hyge
          simp [sq3] at hyge
          have hp := pow_pos hε 2
          linarith)).differentiableAt (by norm_num))
    have hsplit : ∫ y, g y = (∫ y, (1 - cut ε y) * g y) + (∫ y, cut ε y * g y) := by
      have h2 : (∫ y, ((1 - cut ε y) * g y + cut ε y * g y)) =
          (∫ y, (1 - cut ε y) * g y) + (∫ y, cut ε y * g y) :=
        integral_add (hInt1χg ε hε) (hIntχg ε hε)
      have h1 : (fun y => (1 - cut ε y) * g y + cut ε y * g y) = fun y => g y := by
        funext y; ring
      rw [h1] at h2
      exact h2
    have hχg : ∫ y, cut ε y * g y = ∑ j : Fin 3, ∫ y, cut ε y * pdi (c j) j y := by
      have hae : (fun y => cut ε y * g y) =ᵐ[volume]
          fun y => ∑ j : Fin 3, cut ε y * pdi (c j) j y := by
        filter_upwards [ae_ne_zero3] with y hy
        rw [hdiv y hy, Finset.mul_sum]
      rw [integral_congr_ae hae]
      exact integral_finsetSum _ (fun j _ => hIntχc ε hε j)
    have hvol : (volume {y : Fin 3 → ℝ | sq3 y ≤ ε ^ 2}).toReal ≤ (2 * ε) ^ 3 := by
      have hb := volume_sq3_le hε
      have := ENNReal.toReal_mono (ENNReal.ofReal_ne_top) hb
      rwa [ENNReal.toReal_ofReal (by positivity)] at this
    have hb1 : |∫ y, (1 - cut ε y) * g y| ≤ Cg * (8 * ε ^ 3) := by
      have hbd : ∀ y, ‖(1 - cut ε y) * g y‖ ≤ Cg := by
        intro y
        rw [Real.norm_eq_abs, abs_mul]
        have h1 : |1 - cut ε y| ≤ 1 := by
          rw [abs_le]
          constructor
          · linarith [cut_le_one ε y]
          · linarith [cut_nonneg ε y]
        calc |1 - cut ε y| * |g y| ≤ 1 * Cg :=
              mul_le_mul h1 (hCg y) (abs_nonneg _) (by norm_num)
          _ = Cg := one_mul _
      have hs : ∀ y, y ∉ {y : Fin 3 → ℝ | sq3 y ≤ ε ^ 2} → (1 - cut ε y) * g y = 0 := by
        intro y hy
        have hy' : ε ^ 2 ≤ sq3 y := (not_le.mp (by simpa using hy)).le
        rw [hχ1 y hy', sub_self, zero_mul]
      have h := integral_abs_le_of_support (s := {y : Fin 3 → ℝ | sq3 y ≤ ε ^ 2})
        (measurableSet_sq3_le ε) (hInt1χg ε hε) (volume_sq3_le_lt_top ε) hs hbd
      refine h.trans ?_
      calc Cg * (volume {y : Fin 3 → ℝ | sq3 y ≤ ε ^ 2}).toReal ≤ Cg * (2 * ε) ^ 3 := by
            gcongr
        _ = Cg * (8 * ε ^ 3) := by ring
    have hb2 : ∀ j, |∫ y, pdi (cut ε) j y * c j y| ≤ C * M * (8 * ε ^ 3) := by
      intro j
      have hbd : ∀ y, ‖pdi (cut ε) j y * c j y‖ ≤ C * M := by
        intro y
        rw [Real.norm_eq_abs, abs_mul]
        by_cases hy : sq3 y ≤ ε ^ 2
        · have hr : 0 ≤ Real.sqrt (sq3 y) := Real.sqrt_nonneg _
          have h1 : |pdi (cut ε) j y| ≤ M * Real.sqrt (sq3 y) / ε ^ 2 := by
            refine (hMb ε hε j y).trans ?_
            have h2 : |y j| ≤ Real.sqrt (sq3 y) := abs_coord_le_sqrt_sq3 y j
            have h3 : 0 ≤ M / ε ^ 2 := by positivity
            calc M * |y j| / ε ^ 2 = M / ε ^ 2 * |y j| := by ring
              _ ≤ M / ε ^ 2 * Real.sqrt (sq3 y) := by gcongr
              _ = M * Real.sqrt (sq3 y) / ε ^ 2 := by ring
          have h2 : |c j y| ≤ C * Real.sqrt (sq3 y) := hC j y
          have hrsq : Real.sqrt (sq3 y) ^ 2 ≤ ε ^ 2 := by
            rw [Real.sq_sqrt (sq3_nonneg y)]; exact hy
          calc |pdi (cut ε) j y| * |c j y| ≤
                (M * Real.sqrt (sq3 y) / ε ^ 2) * (C * Real.sqrt (sq3 y)) :=
                mul_le_mul h1 h2 (abs_nonneg _) (by positivity)
            _ = C * M * (Real.sqrt (sq3 y) ^ 2) / ε ^ 2 := by ring
            _ ≤ C * M * ε ^ 2 / ε ^ 2 := by gcongr
            _ = C * M := by field_simp
        · push_neg at hy
          rw [pdi_cut_eq_zero hε hy j]
          simp only [abs_zero, zero_mul]
          exact mul_nonneg hC0 hM0
      have hs : ∀ y, y ∉ {y : Fin 3 → ℝ | sq3 y ≤ ε ^ 2} → pdi (cut ε) j y * c j y = 0 := by
        intro y hy
        have hy' : ε ^ 2 < sq3 y := not_le.mp (by simpa using hy)
        rw [pdi_cut_eq_zero hε hy' j, zero_mul]
      have h := integral_abs_le_of_support (s := {y : Fin 3 → ℝ | sq3 y ≤ ε ^ 2})
        (measurableSet_sq3_le ε) (hIntcχ ε hε j) (volume_sq3_le_lt_top ε) hs hbd
      refine h.trans ?_
      calc C * M * (volume {y : Fin 3 → ℝ | sq3 y ≤ ε ^ 2}).toReal ≤ C * M * (2 * ε) ^ 3 := by
            gcongr
        _ = C * M * (8 * ε ^ 3) := by ring
    have hstep1 : |∫ y, g y| ≤
        |∫ y, (1 - cut ε y) * g y| + |∫ y, cut ε y * g y| := by
      rw [hsplit]
      exact abs_add_le _ _
    have hstep2 : |∫ y, cut ε y * g y| =
        |∑ j : Fin 3, ∫ y, cut ε y * pdi (c j) j y| := by rw [hχg]
    have hstep3 : |∑ j : Fin 3, ∫ y, cut ε y * pdi (c j) j y| =
        |∑ j : Fin 3, -(∫ y, pdi (cut ε) j y * c j y)| := by
      rw [Finset.sum_congr rfl (fun j _ => hIBP j)]
    have hstep3b : |∑ j : Fin 3, -(∫ y, pdi (cut ε) j y * c j y)| =
        |∑ j : Fin 3, ∫ y, pdi (cut ε) j y * c j y| := by
      rw [Finset.sum_neg_distrib, abs_neg]
    have hb2sum : |∑ j : Fin 3, ∫ y, pdi (cut ε) j y * c j y| ≤
        ∑ j : Fin 3, C * M * (8 * ε ^ 3) :=
      (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun j _ => hb2 j)
    have hA2 : |∫ y, cut ε y * g y| ≤ ∑ j : Fin 3, C * M * (8 * ε ^ 3) := by
      rw [hstep2, hstep3, hstep3b]
      exact hb2sum
    have hsum3 : ∑ j : Fin 3, C * M * (8 * ε ^ 3) = 3 * (C * M * (8 * ε ^ 3)) := by
      rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
      norm_num
    have hA2' : |∫ y, cut ε y * g y| ≤ 3 * (C * M * (8 * ε ^ 3)) := by
      rw [hsum3] at hA2
      exact hA2
    calc |∫ y, g y| ≤ |∫ y, (1 - cut ε y) * g y| + |∫ y, cut ε y * g y| := hstep1
      _ ≤ Cg * (8 * ε ^ 3) + 3 * (C * M * (8 * ε ^ 3)) := add_le_add hb1 hA2'
      _ = (8 * Cg + 3 * (8 * (C * M))) * ε ^ 3 := by ring_nf
  -- eps -> 0
  have hI0 : |∫ y, g y| ≤ 0 := by
    refine le_of_forall_pos_le_add ?_
    intro δ hδ
    set K : ℝ := 8 * Cg + 3 * (8 * (C * M)) with hKdef
    have hCM : 0 ≤ C * M := mul_nonneg hC0 hM0
    have hK0 : 0 ≤ K := by
      rw [hKdef]
      nlinarith [hCg0, hCM]
    set ε : ℝ := min 1 (δ / (K + 1)) with hεdef
    have hε : 0 < ε := lt_min one_pos (by positivity)
    have hε1 : ε ≤ 1 := min_le_left _ _
    have hε2 : ε ≤ δ / (K + 1) := min_le_right _ _
    have h3 : ε ^ 3 ≤ δ / (K + 1) := by
      calc ε ^ 3 = ε * ε * ε := by ring
        _ ≤ 1 * 1 * (δ / (K + 1)) := by gcongr
        _ = δ / (K + 1) := by ring
    have hkey := key ε hε
    calc |∫ y, g y| ≤ K * ε ^ 3 := hkey
      _ ≤ K * (δ / (K + 1)) := by gcongr
      _ ≤ δ := by
          rw [show K * (δ / (K + 1)) = K * δ / (K + 1) from by ring]
          rw [div_le_iff₀ (by linarith : (0 : ℝ) < K + 1)]
          nlinarith [hK0, hδ.le]
      _ = 0 + δ := by ring
  exact abs_eq_zero.mp (le_antisymm hI0 (abs_nonneg _))

/-! ## C. the slice derivative of the energy density (the medium held at the fixed spatial point) -/

/-- the formal time derivative of eDen, with the medium held constant in t -/
noncomputable def dEdt (A : ℝ) (G : Fin 3 → Fin 3 → (Fin 4 → ℝ) → ℝ)
    (ψ : (Fin 4 → ℝ) → ℝ) (z : Fin 4 → ℝ) : ℝ :=
  (1 / 2) * (A * (2 * pdi ψ 0 z * pdi (pdi ψ 0) 0 z) +
    ∑ i : Fin 3, ∑ j : Fin 3, G i j z * (pdi (pdi ψ i.succ) 0 z * pdi ψ j.succ z +
      pdi ψ i.succ z * pdi (pdi ψ j.succ) 0 z))

theorem continuous_dEdt {A : ℝ} {G : Fin 3 → Fin 3 → (Fin 4 → ℝ) → ℝ} {ψ : (Fin 4 → ℝ) → ℝ}
    (hψ : ContDiff ℝ 2 ψ) (hGc : ∀ i j, Continuous (G i j)) : Continuous (dEdt A G ψ) := by
  have hp1 : ContDiff ℝ 1 ψ := hψ.of_le (by norm_num)
  have hp : ∀ μ : Fin 4, Continuous (pdi ψ μ) := fun μ => continuous_pdi hp1 μ
  have hp2 : ∀ μ : Fin 4, Continuous (fun z => pdi (pdi ψ μ) 0 z) := fun μ =>
    continuous_pdi (contDiff_pdi hψ μ) 0
  unfold dEdt
  refine continuous_const.mul (Continuous.add ?_ ?_)
  · exact continuous_const.mul ((continuous_const.mul (hp 0)).mul (hp2 0))
  · refine continuous_finsetSum _ fun i _ => continuous_finsetSum _ fun j _ => ?_
    exact (hGc i j).mul (((hp2 i.succ).mul (hp j.succ)).add ((hp i.succ).mul (hp2 j.succ)))

/-- the slice-differentiation lemma, with continuity of f and of the derivative instead of C^1 -/
theorem hasDerivAt_sliceIntI_cont {I : Set ℝ} (hI : IsOpen I) {Ks : Set (Fin 3 → ℝ)}
    (hKs : IsCompact Ks) {f f' : (Fin 4 → ℝ) → ℝ} (hfc : Continuous f) (hf'c : Continuous f')
    (hS : SuppKI I Ks f) (hS' : SuppKI I Ks f') {t0 : ℝ} (ht0 : t0 ∈ I)
    (hderiv : ∀ t ∈ I, ∀ y, HasDerivAt (fun s => f (emb s y)) (f' (emb t y)) t) :
    HasDerivAt (fun t => ∫ y, f (emb t y)) (∫ y, f' (emb t0 y)) t0 := by
  obtain ⟨δ, hδ, hδI⟩ := Metric.isOpen_iff.1 hI t0 ht0
  set Q : Set (ℝ × (Fin 3 → ℝ)) := Metric.closedBall t0 δ ×ˢ Ks
  have hQ : IsCompact Q := (isCompact_closedBall _ _).prod hKs
  obtain ⟨C, hC⟩ := hQ.exists_bound_of_continuousOn
    ((hf'c.comp continuous_emb2).continuousOn (s := Q))
  have hbound : Integrable (Ks.indicator fun _ => C) :=
    (integrableOn_const (hKs.measure_lt_top.ne)).integrable_indicator hKs.isClosed.measurableSet
  have key := hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := volume) (x₀ := t0)
    (s := Metric.ball t0 δ) (bound := Ks.indicator fun _ => C)
    (F := fun t y => f (emb t y)) (F' := fun t y => f' (emb t y))
    (Metric.ball_mem_nhds t0 hδ)
    (eventually_of_mem (Metric.ball_mem_nhds t0 hδ) fun t ht =>
      (integrable_sliceI hKs hfc hS (hδI ht)).aestronglyMeasurable)
    (integrable_sliceI hKs hfc hS ht0)
    (continuous_slice hf'c t0).aestronglyMeasurable
    (Eventually.of_forall fun y t ht => by
      by_cases hy : y ∈ Ks
      · rw [indicator_of_mem hy]
        exact hC (t, y) ⟨Metric.ball_subset_closedBall ht, hy⟩
      · rw [indicator_of_notMem hy, hS'.emb (hδI ht) hy, norm_zero])
    hbound
    (Eventually.of_forall fun y t ht => hderiv t (hδI ht) y)
  exact key.2

end QW4EC
