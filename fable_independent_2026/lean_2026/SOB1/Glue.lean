import SOB1.Exhaust

/-!
# SOB1.Glue — A9: gluing between boxes, the step-3 limit, the 3-D bound without spherical harmonics

Criteria FROZEN_CRITERIA_A9.md (committed alone first).

Part B (the uniform bound in flux form, any dimension, no Hardy step):
* `bound3_pointwise` (B1), `bound3` (B2): with w = (kappa/2) min(|a|/(8 a0), 1/2) > 0 a.e. and the renormalised
  energy identity int kappa <gB(a+b) - gB(a), b> = int <R, b>, the energy is at most int |R|^2 / w.
* `local_L2` (B3): |b|^2 <= (4/kappa) (A7 modulus) + 16 a0^2.
* `flux_L2` (B4): |kappa (gB(a+b) - gB(a))|^2 <= kappa (kappa <gB(a+b) - gB(a), b>).
* `hardy_critical` (B5): the profile log(L/r)/sqrt(log L) has weighted energy int_1^L v'^2 r dr = 1 and value
  sqrt(log L) at r = 1 (the weight-1/r energy does not bound the potential: a gauge is needed).
-/

open MeasureTheory Real Set Filter Topology

namespace SOB1.GL

section Bound

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- the weight of A7's modulus at background a -/
noncomputable def wt (κ a0 : ℝ) (a : E) : ℝ := κ / 2 * min (‖a‖ / (8 * a0)) (1 / 2)

/-- B1 -/
theorem bound3_pointwise {κ a0 : ℝ} (hκ : 0 < κ) (ha : 0 < a0) (a b R : E) (hw : 0 < wt κ a0 a) :
    inner ℝ R b ≤ ‖R‖ ^ 2 / (2 * wt κ a0 a) + κ / 2 * inner ℝ (SOB1.gB a0 (a + b) - SOB1.gB a0 a) b := by
  have hl := SOB1.RN.formB_lower ha a b
  set D := inner ℝ (SOB1.gB a0 (a + b) - SOB1.gB a0 a) b
  set m := min (‖a‖ / (8 * a0)) (1 / 2 : ℝ)
  have hm : m ≤ min ((‖a‖ + ‖b‖) / (8 * a0)) (1 / 2) :=
    min_le_min (div_le_div_of_nonneg_right (by linarith [norm_nonneg b]) (by linarith)) le_rfl
  have hD : 1 / 2 * m * ‖b‖ ^ 2 ≤ D :=
    le_trans (mul_le_mul_of_nonneg_right (by linarith) (sq_nonneg _)) hl
  set w := wt κ a0 a
  have hwm : w = κ / 2 * m := rfl
  have h1 : inner ℝ R b ≤ ‖R‖ * ‖b‖ := real_inner_le_norm R b
  have h2 : ‖R‖ * ‖b‖ ≤ ‖R‖ ^ 2 / (2 * w) + w / 2 * ‖b‖ ^ 2 := by
    rw [div_add' _ _ _ (by positivity), le_div_iff₀ (by positivity)]
    nlinarith [sq_nonneg (‖R‖ - w * ‖b‖)]
  have h3 : w / 2 * ‖b‖ ^ 2 ≤ κ / 2 * D := by
    rw [hwm]; nlinarith [mul_le_mul_of_nonneg_left hD hκ.le]
  linarith

/-- B2: the 3-D uniform bound (flux form; no harmonics, no Hardy step, no box size) -/
theorem bound3 {α : Type*} [MeasurableSpace α] {μ : Measure α} {κ a0 : ℝ} (hκ : 0 < κ) (ha : 0 < a0)
    {a b R : α → E}
    (hD : Integrable (fun x => κ * inner ℝ (SOB1.gB a0 (a x + b x) - SOB1.gB a0 (a x)) (b x)) μ)
    (hRb : Integrable (fun x => inner ℝ (R x) (b x)) μ)
    (hRw : Integrable (fun x => ‖R x‖ ^ 2 / wt κ a0 (a x)) μ)
    (hE : ∫ x, κ * inner ℝ (SOB1.gB a0 (a x + b x) - SOB1.gB a0 (a x)) (b x) ∂μ = ∫ x, inner ℝ (R x) (b x) ∂μ)
    (hw : ∀ᵐ x ∂μ, 0 < wt κ a0 (a x)) :
    ∫ x, κ * inner ℝ (SOB1.gB a0 (a x + b x) - SOB1.gB a0 (a x)) (b x) ∂μ ≤ ∫ x, ‖R x‖ ^ 2 / wt κ a0 (a x) ∂μ := by
  have hpt : (fun x => inner ℝ (R x) (b x)) ≤ᵐ[μ]
      fun x => (‖R x‖ ^ 2 / wt κ a0 (a x)) / 2 +
        (κ * inner ℝ (SOB1.gB a0 (a x + b x) - SOB1.gB a0 (a x)) (b x)) / 2 := by
    filter_upwards [hw] with x hx
    have := bound3_pointwise hκ ha (a x) (b x) (R x) hx
    rw [div_div, mul_comm (wt κ a0 (a x)) 2]; linarith
  have hi := integral_mono_ae hRb ((hRw.div_const 2).add (hD.div_const 2)) hpt
  have hsum := integral_add (hRw.div_const 2) (hD.div_const 2)
  simp only [Pi.add_apply] at hi
  rw [hsum, integral_div, integral_div, hE] at hi
  rw [hE]; linarith

omit [InnerProductSpace ℝ E] in
/-- B3: the local L^2 bound from the modulus -/
theorem local_L2 {κ a0 : ℝ} (hκ : 0 < κ) (ha : 0 < a0) (a b : E) :
    ‖b‖ ^ 2 ≤ 4 / κ * (κ / 2 * min ((‖a‖ + ‖b‖) / (8 * a0)) (1 / 2) * ‖b‖ ^ 2) + 16 * a0 ^ 2 := by
  have e : 4 / κ * (κ / 2 * min ((‖a‖ + ‖b‖) / (8 * a0)) (1 / 2) * ‖b‖ ^ 2) =
      2 * min ((‖a‖ + ‖b‖) / (8 * a0)) (1 / 2) * ‖b‖ ^ 2 := by field_simp; ring
  rw [e]
  have hmin0 : 0 ≤ min ((‖a‖ + ‖b‖) / (8 * a0)) (1 / 2 : ℝ) :=
    le_min (by positivity) (by norm_num)
  rcases le_or_gt (4 * a0) ‖b‖ with h | h
  · have hm : 1 / 2 ≤ min ((‖a‖ + ‖b‖) / (8 * a0)) (1 / 2 : ℝ) := by
      refine le_min ?_ le_rfl
      rw [le_div_iff₀ (by positivity)]; linarith [norm_nonneg a]
    nlinarith [sq_nonneg ‖b‖, sq_nonneg a0]
  · have : ‖b‖ ^ 2 ≤ 16 * a0 ^ 2 := by nlinarith [norm_nonneg b]
    nlinarith [mul_nonneg hmin0 (sq_nonneg ‖b‖)]

/-- B4: co-coercive flux bound -/
theorem flux_L2 {κ a0 : ℝ} (hκ : 0 < κ) (ha : 0 < a0) (a b : E) :
    ‖κ • (SOB1.gB a0 (a + b) - SOB1.gB a0 a)‖ ^ 2 ≤
      κ * (κ * inner ℝ (SOB1.gB a0 (a + b) - SOB1.gB a0 a) b) := by
  have h := SOB1.formB_coco (E := E) ha (a + b) a
  rw [add_sub_cancel_left, one_mul] at h
  rw [norm_smul, Real.norm_eq_abs, abs_of_pos hκ, mul_pow]
  nlinarith [sq_nonneg κ]

end Bound

/-- B5: the critical radial profile (weight-1/r energy 1, value sqrt(log L) at r = 1) -/
theorem hardy_critical {L : ℝ} (hL : 1 < L) :
    (∀ r, 0 < r → HasDerivAt (fun s => Real.log (L / s) / Real.sqrt (Real.log L))
        (-1 / (r * Real.sqrt (Real.log L))) r) ∧
      ∫ r in (1 : ℝ)..L, (-1 / (r * Real.sqrt (Real.log L))) ^ 2 * r = 1 ∧
      Real.log (L / 1) / Real.sqrt (Real.log L) = Real.sqrt (Real.log L) := by
  have hl : 0 < Real.log L := Real.log_pos hL
  have hs : 0 < Real.sqrt (Real.log L) := Real.sqrt_pos.2 hl
  have hss : Real.sqrt (Real.log L) ^ 2 = Real.log L := Real.sq_sqrt hl.le
  refine ⟨fun r hr => ?_, ?_, ?_⟩
  · have h1 : HasDerivAt (fun s => L / s) (-L / r ^ 2) r := by
      have := (hasDerivAt_inv hr.ne').const_mul L
      have e1 : (fun y => L * y⁻¹) = fun s => L / s := funext fun s => (div_eq_mul_inv L s).symm
      rw [e1] at this
      exact this.congr_deriv (by field_simp)
    have h2 := (h1.log (by positivity)).div_const (Real.sqrt (Real.log L))
    refine h2.congr_deriv ?_
    have hL0 : (0:ℝ) < L := by linarith
    field_simp
  · have e : ∀ r ∈ uIcc (1 : ℝ) L, (-1 / (r * Real.sqrt (Real.log L))) ^ 2 * r = r⁻¹ / Real.log L := by
      intro r hr
      have hr0 : 0 < r := by
        rcases uIcc_of_le hL.le ▸ hr with ⟨h, _⟩; linarith
      rw [div_pow, mul_pow, hss]; field_simp
    rw [intervalIntegral.integral_congr e, intervalIntegral.integral_div,
      integral_inv_of_pos one_pos (by linarith), div_one, div_self hl.ne']
  · rw [div_one, div_eq_iff hs.ne', ← sq, hss]

section Glue

variable {n : ℕ}

open SOB1 (Pt Vec Box)
open ELV1.D3 (pdi IsTestU)

/-! ## G1: the weak-derivative pair on an open set (no boundary condition) -/

/-- (u, G) in L^2(Omega) x L^2(Omega; R^d) with int u d_i psi = - int G_i psi for every test psi in Omega -/
def IsH1 (Ω : Set (Pt n)) (u : Pt n → ℝ) (G : Pt n → Vec n) : Prop :=
  MemLp u 2 (volume.restrict Ω) ∧ MemLp G 2 (volume.restrict Ω) ∧
    ∀ ψ, IsTestU Ω ψ → ∀ i, ∫ x, u x * pdi ψ i x = -∫ x, G x i * ψ x

theorem pdi_zero_of_notMem {ψ : Pt n → ℝ} {x : Pt n} (hx : x ∉ tsupport ψ) (i : Fin (n + 1)) : pdi ψ i x = 0 := by
  unfold pdi
  have : fderiv ℝ ψ x = 0 := by
    by_contra h; exact hx (support_fderiv_subset (𝕜 := ℝ) h)
  rw [this]; rfl

theorem pdi_continuous' {ψ : Pt n → ℝ} (hψ : ContDiff ℝ 1 ψ) (i : Fin (n + 1)) : Continuous (pdi ψ i) :=
  ((hψ.continuous_fderiv (by norm_num)).clm_apply continuous_const)

theorem pdi_hasCompactSupport {ψ : Pt n → ℝ} (hψ : HasCompactSupport ψ) (i : Fin (n + 1)) :
    HasCompactSupport (pdi ψ i) :=
  HasCompactSupport.intro' hψ (isClosed_tsupport ψ) fun _ hx => pdi_zero_of_notMem hx i

theorem tsupport_pdi {ψ : Pt n → ℝ} (i : Fin (n + 1)) : tsupport (pdi ψ i) ⊆ tsupport ψ :=
  closure_minimal (fun x hx => by
    by_contra h; exact hx (pdi_zero_of_notMem h i)) (isClosed_tsupport ψ)

/-- the L^2(Omega) class of a continuous compactly supported function -/
theorem memLp_test {Ω : Set (Pt n)} {h : Pt n → ℝ} (hh : Continuous h) (hc : HasCompactSupport h) :
    MemLp h 2 (volume.restrict Ω) := hh.memLp_of_hasCompactSupport hc

/-- the closed-subspace functional: p |-> <d_i psi, p.1> + <psi e_i, p.2> -/
noncomputable def ell (Ω : Set (Pt n)) (ψ : Pt n → ℝ) (hψ : IsTestU Ω ψ) (i : Fin (n + 1)) :
    (Lp ℝ 2 (volume.restrict Ω) × Lp (Vec n) 2 (volume.restrict Ω)) →L[ℝ] ℝ :=
  (innerSL ℝ ((memLp_test (Ω := Ω) (pdi_continuous' hψ.1 i) (pdi_hasCompactSupport hψ.2.1 i)).toLp _)).comp
      (ContinuousLinearMap.fst ℝ _ _) +
    (innerSL ℝ (((SOB1.Box.ev_continuous i hψ.1.continuous).memLp_of_hasCompactSupport
      (p := 2) (μ := volume.restrict Ω) (by
        refine HasCompactSupport.intro' hψ.2.1 (isClosed_tsupport ψ) fun _ hx => ?_
        simp [SOB1.Box.ev, image_eq_zero_of_notMem_tsupport hx])).toLp _)).comp
      (ContinuousLinearMap.snd ℝ _ _)

/-- G1: the closed subspace of L^2(Omega) x L^2(Omega; R^d) -/
noncomputable def H1sub (Ω : Set (Pt n)) :
    Submodule ℝ (Lp ℝ 2 (volume.restrict Ω) × Lp (Vec n) 2 (volume.restrict Ω)) :=
  ⨅ (ψ : Pt n → ℝ) (hψ : IsTestU Ω ψ) (i : Fin (n + 1)), LinearMap.ker (ell Ω ψ hψ i : _ →ₗ[ℝ] ℝ)

theorem H1sub_closed (Ω : Set (Pt n)) :
    IsClosed ((H1sub Ω : Set (Lp ℝ 2 (volume.restrict Ω) × Lp (Vec n) 2 (volume.restrict Ω)))) := by
  unfold H1sub
  simp only [Submodule.coe_iInf]
  exact isClosed_iInter fun ψ => isClosed_iInter fun hψ => isClosed_iInter fun i =>
    (ell Ω ψ hψ i).isClosed_ker

theorem mem_H1sub {Ω : Set (Pt n)} (p : Lp ℝ 2 (volume.restrict Ω) × Lp (Vec n) 2 (volume.restrict Ω)) :
    p ∈ H1sub Ω ↔ ∀ ψ (hψ : IsTestU Ω ψ) i, ell Ω ψ hψ i p = 0 := by
  unfold H1sub
  simp only [Submodule.mem_iInf, LinearMap.mem_ker, ContinuousLinearMap.coe_coe]

theorem ell_apply {Ω : Set (Pt n)} (ψ : Pt n → ℝ) (hψ : IsTestU Ω ψ) (i : Fin (n + 1))
    (p : Lp ℝ 2 (volume.restrict Ω) × Lp (Vec n) 2 (volume.restrict Ω)) :
    ell Ω ψ hψ i p = (∫ x in Ω, (p.1 : Pt n → ℝ) x * pdi ψ i x) + ∫ x in Ω, (p.2 : Pt n → Vec n) x i * ψ x := by
  simp only [ell, ContinuousLinearMap.add_apply, ContinuousLinearMap.comp_apply, innerSL_apply_apply,
    ContinuousLinearMap.coe_fst', ContinuousLinearMap.coe_snd']
  congr 1
  · rw [L2.inner_def]; refine integral_congr_ae ?_
    filter_upwards [MemLp.coeFn_toLp (memLp_test (Ω := Ω) (pdi_continuous' hψ.1 i)
      (pdi_hasCompactSupport hψ.2.1 i))] with x hx
    rw [hx, SOB1.Box.inner_real, mul_comm]
  · rw [L2.inner_def]; refine integral_congr_ae ?_
    filter_upwards [MemLp.coeFn_toLp ((SOB1.Box.ev_continuous i hψ.1.continuous).memLp_of_hasCompactSupport
      (p := 2) (μ := volume.restrict Ω) (by
        refine HasCompactSupport.intro' hψ.2.1 (isClosed_tsupport ψ) fun x hx => ?_
        simp [SOB1.Box.ev, image_eq_zero_of_notMem_tsupport hx]))] with x hx
    rw [hx, real_inner_comm, SOB1.Box.inner_ev]

/-! ## G2: restriction -/

theorem IsH1.mono {Ω Ω' : Set (Pt n)} {u : Pt n → ℝ} {G : Pt n → Vec n} (h : IsH1 Ω u G) (hs : Ω' ⊆ Ω) :
    IsH1 Ω' u G :=
  ⟨h.1.mono_measure (Measure.restrict_mono hs le_rfl), h.2.1.mono_measure (Measure.restrict_mono hs le_rfl),
    fun ψ hψ i => h.2.2 ψ ⟨hψ.1, hψ.2.1, hψ.2.2.trans hs⟩ i⟩

/-! ## G3: the shifted box embedding (restriction from H^1_0(Q_n) with G2) -/

theorem pdi_shift (ψ : Pt n → ℝ) (a : Pt n) (i : Fin (n + 1)) (x : Pt n) :
    pdi (fun y => ψ (y + a)) i x = pdi ψ i (x + a) := by
  unfold pdi; rw [fderiv_comp_add_right]

theorem tsupport_shift (ψ : Pt n → ℝ) (a : Pt n) :
    tsupport (fun y => ψ (y + a)) ⊆ (· + a) ⁻¹' tsupport ψ :=
  closure_minimal (fun y hy => subset_tsupport ψ hy)
    ((isClosed_tsupport ψ).preimage (continuous_id.add continuous_const))

theorem shift_test {Ω : Set (Pt n)} {ψ : Pt n → ℝ} (hψ : IsTestU Ω ψ) (c : Pt n) {S : Set (Pt n)}
    (hsub : ∀ x ∈ Ω, x + c ∈ S) : IsTestU S (fun y => ψ (y + -c)) := by
  refine ⟨hψ.1.comp (contDiff_id.add contDiff_const), ?_, ?_⟩
  · exact hψ.2.1.comp_homeomorph (Homeomorph.addRight (-c))
  · intro y hy
    have h1 := hsub _ (hψ.2.2 (tsupport_shift ψ (-c) hy))
    simpa using h1

theorem vanish_off {ψ : Pt n → ℝ} {S : Set (Pt n)} (hS : tsupport ψ ⊆ S) {y : Pt n} (hy : y ∉ S) :
    ψ y = 0 ∧ ∀ i, pdi ψ i y = 0 :=
  ⟨image_eq_zero_of_notMem_tsupport fun h => hy (hS h), fun i => pdi_zero_of_notMem (fun h => hy (hS h)) i⟩

/-- G3 -/
theorem box_isH1 (B : Box n) (a : Box.V n) (c : Pt n) :
    IsH1 ((· + c) ⁻¹' B.Q) (fun x => (B.U a : Pt n → ℝ) (x + c)) (fun x => (B.Grad a : Pt n → Vec n) (x + c)) := by
  have hmp : MeasurePreserving (· + c) (volume.restrict ((· + c) ⁻¹' B.Q)) B.μ :=
    (measurePreserving_add_right volume c).restrict_preimage B.Q_meas
  refine ⟨(Lp.memLp (B.U a)).comp_measurePreserving hmp, (Lp.memLp (B.Grad a)).comp_measurePreserving hmp, ?_⟩
  intro ψ hψ i
  have hψ' : IsTestU B.Q (fun y => ψ (y + -c)) := shift_test hψ c (fun x hx => hx)
  have hw := B.U_weak a hψ' i
  have e1 : ∫ x, (B.U a : Pt n → ℝ) (x + c) * pdi ψ i x =
      ∫ y, (B.U a : Pt n → ℝ) y * pdi (fun y => ψ (y + -c)) i y ∂B.μ := by
    rw [B.integral_mu_eq (fun _ hy => by simp [(vanish_off hψ'.2.2 hy).2 i])]
    rw [← integral_add_right_eq_self (μ := volume) (fun y => (B.U a : Pt n → ℝ) y *
      pdi (fun y => ψ (y + -c)) i y) c]
    simp only [pdi_shift, add_neg_cancel_right]
  have e2 : ∫ x, (B.Grad a : Pt n → Vec n) (x + c) i * ψ x =
      ∫ y, (B.Grad a : Pt n → Vec n) y i * ψ (y + -c) ∂B.μ := by
    rw [B.integral_mu_eq (fun _ hy => by simp [(vanish_off hψ'.2.2 hy).1])]
    rw [← integral_add_right_eq_self (μ := volume) (fun y => (B.Grad a : Pt n → Vec n) y i * ψ (y + -c)) c]
    simp only [add_neg_cancel_right]
  rw [e1, e2, hw]

/-! ## G4: the cutoff lands in H^1_0 of any box containing Omega -/

theorem bound_of_test {ψ : Pt n → ℝ} {Ω : Set (Pt n)} (hψ : IsTestU Ω ψ) :
    ∃ C, 0 ≤ C ∧ ∀ x, ‖ψ x‖ ≤ C ∧ ‖Box.gradVec ψ x‖ ≤ C := by
  obtain ⟨C1, hC1⟩ := hψ.1.continuous.bounded_above_of_compact_support hψ.2.1
  have hg : HasCompactSupport (Box.gradVec ψ) :=
    HasCompactSupport.intro' hψ.2.1 (isClosed_tsupport ψ) fun x hx => by
      ext j; simp [Box.gradVec, pdi_zero_of_notMem hx j]
  obtain ⟨C2, hC2⟩ := (Box.gradVec_continuous hψ.1).bounded_above_of_compact_support hg
  exact ⟨max (max C1 C2) 0, le_max_right _ _, fun x =>
    ⟨(hC1 x).trans ((le_max_left _ _).trans (le_max_left _ _)),
      (hC2 x).trans ((le_max_right _ _).trans (le_max_left _ _))⟩⟩

/-- u * h is integrable over R^d when u is L^2 on Omega and h is continuous with compact support in Omega -/
theorem integrable_mul_test {Ω : Set (Pt n)} (hΩ : MeasurableSet Ω) {u h : Pt n → ℝ}
    (hu : MemLp u 2 (volume.restrict Ω)) (hh : Continuous h) (hc : HasCompactSupport h) (hs : tsupport h ⊆ Ω) :
    Integrable (fun x => u x * h x) := by
  have e : (fun x => u x * h x) = Ω.indicator (fun x => u x * h x) := by
    funext x; by_cases hx : x ∈ Ω
    · simp [hx]
    · simp [hx, image_eq_zero_of_notMem_tsupport fun h' => hx (hs h')]
  rw [e, integrable_indicator_iff hΩ]
  exact hu.integrable_mul (memLp_test hh hc)

theorem memLp_comp {Ω : Set (Pt n)} {G : Pt n → Vec n} (hG : MemLp G 2 (volume.restrict Ω)) (i : Fin (n + 1)) :
    MemLp (fun x => G x i) 2 (volume.restrict Ω) :=
  (EuclideanSpace.proj i : Vec n →L[ℝ] ℝ).comp_memLp' hG

/-- a compactly supported weak pair on R^d, vanishing outside S -/
def IsH1c (S : Set (Pt n)) (w : Pt n → ℝ) (H : Pt n → Vec n) : Prop :=
  MemLp w 2 volume ∧ MemLp H 2 volume ∧ (∀ x ∉ S, w x = 0 ∧ H x = 0) ∧
    ∀ φ : Pt n → ℝ, ContDiff ℝ 1 φ → ∀ i, ∫ x, w x * pdi φ i x = -∫ x, H x i * φ x

theorem IsH1c.mono {S S' : Set (Pt n)} {w : Pt n → ℝ} {H : Pt n → Vec n} (h : IsH1c S w H) (hs : S ⊆ S') :
    IsH1c S' w H := ⟨h.1, h.2.1, fun x hx => h.2.2.1 x (fun h' => hx (hs h')), h.2.2.2⟩

/-- G4a: the cutoff of a weak pair on Omega is a compactly supported weak pair on R^d -/
theorem cutoff_isH1c {Ω : Set (Pt n)} (hΩ : MeasurableSet Ω) {u : Pt n → ℝ}
    {G : Pt n → Vec n} (h : IsH1 Ω u G) {ψ : Pt n → ℝ} (hψ : IsTestU Ω ψ) :
    IsH1c Ω (fun x => ψ x * u x) (fun x => ψ x • G x + u x • Box.gradVec ψ x) := by
  obtain ⟨C, _, hC⟩ := bound_of_test hψ
  have hoff : ∀ x ∉ Ω, ψ x = 0 ∧ ∀ i, pdi ψ i x = 0 := fun x hx => vanish_off hψ.2.2 hx
  have hgoff : ∀ x ∉ Ω, Box.gradVec ψ x = 0 := fun x hx => by
    ext j; simp [Box.gradVec, (hoff x hx).2 j]
  refine ⟨?_, ?_, fun x hx => ⟨by simp [(hoff x hx).1], by simp [(hoff x hx).1, hgoff x hx]⟩, ?_⟩
  · have e : (fun x => ψ x * u x) = Ω.indicator (fun x => ψ x * u x) := by
      funext x; by_cases hx : x ∈ Ω
      · simp [hx]
      · simp [hx, (hoff x hx).1]
    rw [e, memLp_indicator_iff_restrict hΩ]
    refine h.1.of_le_mul (c := C) (hψ.1.continuous.aestronglyMeasurable.mul h.1.1)
      (Eventually.of_forall fun x => ?_)
    rw [norm_mul]; exact mul_le_mul_of_nonneg_right (hC x).1 (norm_nonneg _)
  · have e : (fun x => ψ x • G x + u x • Box.gradVec ψ x) =
        Ω.indicator (fun x => ψ x • G x + u x • Box.gradVec ψ x) := by
      funext x; by_cases hx : x ∈ Ω
      · simp [hx]
      · simp [hx, (hoff x hx).1, hgoff x hx]
    rw [e, memLp_indicator_iff_restrict hΩ]
    refine MemLp.add ?_ ?_
    · refine h.2.1.of_le_mul (c := C) (hψ.1.continuous.aestronglyMeasurable.smul h.2.1.1)
        (Eventually.of_forall fun x => ?_)
      rw [norm_smul]; exact mul_le_mul_of_nonneg_right (hC x).1 (norm_nonneg _)
    · refine h.1.of_le_mul (c := C) (h.1.1.smul (Box.gradVec_continuous hψ.1).aestronglyMeasurable)
        (Eventually.of_forall fun x => ?_)
      rw [norm_smul, mul_comm]; exact mul_le_mul_of_nonneg_right (hC x).2 (norm_nonneg _)
  intro φ hφ i
  have hη : IsTestU Ω (fun x => ψ x * φ x) :=
    ⟨hψ.1.mul hφ, hψ.2.1.mul_right, (tsupport_mul_subset_left).trans hψ.2.2⟩
  have hrel := h.2.2 _ hη i
  have hd : ∀ x, pdi (fun x => ψ x * φ x) i x = pdi ψ i x * φ x + ψ x * pdi φ i x := by
    intro x
    have h1 := ((hψ.1.differentiable (by norm_num)) x)
    have h2 := ((hφ.differentiable (by norm_num)) x)
    unfold pdi; rw [fderiv_fun_mul h1 h2]
    simp only [ContinuousLinearMap.add_apply, ContinuousLinearMap.smul_apply, smul_eq_mul]; ring
  simp only [hd] at hrel
  have hpψ := pdi_continuous' hψ.1 i
  have i1 : Integrable (fun x => u x * (pdi ψ i x * φ x)) :=
    integrable_mul_test hΩ h.1 (hpψ.mul hφ.continuous) (pdi_hasCompactSupport hψ.2.1 i).mul_right
      ((tsupport_mul_subset_left).trans ((tsupport_pdi i).trans hψ.2.2))
  have i2 : Integrable (fun x => u x * (ψ x * pdi φ i x)) :=
    integrable_mul_test hΩ h.1 (hψ.1.continuous.mul (pdi_continuous' hφ i)) hψ.2.1.mul_right
      ((tsupport_mul_subset_left).trans hψ.2.2)
  have i3 : Integrable (fun x => G x i * (ψ x * φ x)) :=
    integrable_mul_test hΩ (memLp_comp h.2.1 i) (hψ.1.continuous.mul hφ.continuous) hψ.2.1.mul_right
      ((tsupport_mul_subset_left).trans hψ.2.2)
  have e1 : ∫ x, u x * (pdi ψ i x * φ x + ψ x * pdi φ i x) =
      (∫ x, u x * (pdi ψ i x * φ x)) + ∫ x, u x * (ψ x * pdi φ i x) := by
    rw [← integral_add i1 i2]; congr 1; funext x; ring
  have e2 : ∫ x, (ψ x • G x + u x • Box.gradVec ψ x) i * φ x =
      (∫ x, G x i * (ψ x * φ x)) + ∫ x, u x * (pdi ψ i x * φ x) := by
    rw [← integral_add i3 i1]; congr 1; funext x; simp [Box.gradVec]; ring
  have e3 : ∫ x, ψ x * u x * pdi φ i x = ∫ x, u x * (ψ x * pdi φ i x) := by
    congr 1; funext x; ring
  rw [e1] at hrel
  rw [e2, e3]
  linarith

/-- G4b: a compactly supported weak pair inside a shifted box is (U z, Grad z) for one z in H^1_0 -/
theorem isH1c_mem (B : Box n) (c : Pt n) {S : Set (Pt n)} {w : Pt n → ℝ} {H : Pt n → Vec n}
    (h : IsH1c S w H) (hsub : ∀ x ∈ S, x + c ∈ B.Q) :
    ∃ z : Box.V n, (B.U z : Pt n → ℝ) =ᵐ[B.μ] (fun y => w (y + -c)) ∧
      (B.Grad z : Pt n → Vec n) =ᵐ[B.μ] fun y => H (y + -c) := by
  have hmp := measurePreserving_add_right (volume : Measure (Pt n)) (-c)
  have hnot : ∀ y ∉ B.Q, y + -c ∉ S := fun y hy h' => hy (by simpa using hsub _ h')
  refine B.H1c_mem ((h.1.comp_measurePreserving hmp).restrict B.Q) ((h.2.1.comp_measurePreserving hmp).restrict B.Q)
    (fun y hy => (h.2.2.1 _ (hnot y hy)).1) (fun y hy => (h.2.2.1 _ (hnot y hy)).2) ?_
  intro φ hφ i
  have hφt : ContDiff ℝ 1 (fun x => φ (x + c)) := hφ.comp (contDiff_id.add contDiff_const)
  have hr := h.2.2.2 _ hφt i
  have s1 : ∫ y, w (y + -c) * pdi φ i y = ∫ x, w x * pdi (fun x => φ (x + c)) i x := by
    rw [← integral_add_right_eq_self (μ := volume) (fun y => w (y + -c) * pdi φ i y) c]
    simp only [add_neg_cancel_right, pdi_shift]
  have s2 : ∫ y, H (y + -c) i * φ y = ∫ x, H x i * φ (x + c) := by
    rw [← integral_add_right_eq_self (μ := volume) (fun y => H (y + -c) i * φ y) c]
    simp only [add_neg_cancel_right]
  rw [s1, s2, hr]

/-- G4: the cutoff map into H^1_0(B) -/
theorem cutoff_mem (B : Box n) (c : Pt n) {Ω : Set (Pt n)} (hΩ : MeasurableSet Ω) {u : Pt n → ℝ}
    {G : Pt n → Vec n} (h : IsH1 Ω u G) {ψ : Pt n → ℝ} (hψ : IsTestU Ω ψ) (hsub : ∀ x ∈ Ω, x + c ∈ B.Q) :
    ∃ z : Box.V n, (B.U z : Pt n → ℝ) =ᵐ[B.μ] (fun y => ψ (y + -c) * u (y + -c)) ∧
      (B.Grad z : Pt n → Vec n) =ᵐ[B.μ] fun y => ψ (y + -c) • G (y + -c) + u (y + -c) • Box.gradVec ψ (y + -c) :=
  isH1c_mem B c (cutoff_isH1c hΩ h hψ) hsub

end Glue

/-! ## L1: localised Minty for a pointwise-monotone Nemytskii field -/

section Minty

variable {α : Type*} [MeasurableSpace α] {ν : Measure α} {E : Type*} [NormedAddCommGroup E]
  [InnerProductSpace ℝ E]

/-- a Caratheodory field x, p |-> T x p: Lipschitz in p, zero at 0, measurable along measurable fields -/
structure Nem (ν : Measure α) (T : α → E → E) (Λ : ℝ) : Prop where
  nonneg : 0 ≤ Λ
  lip : ∀ x p q, ‖T x p - T x q‖ ≤ Λ * ‖p - q‖
  zero : ∀ x, T x 0 = 0
  meas : ∀ f : α → E, AEStronglyMeasurable f ν → AEStronglyMeasurable (fun x => T x (f x)) ν

theorem Nem.memLp {T : α → E → E} {Λ : ℝ} (hT : Nem ν T Λ) {f : α → E} (hf : MemLp f 2 ν) :
    MemLp (fun x => T x (f x)) 2 ν :=
  hf.of_le_mul (c := Λ) (hT.meas f hf.1) (Eventually.of_forall fun x => by
    simpa [hT.zero x] using hT.lip x (f x) 0)

/-- the Nemytskii map on L^2(nu) -/
noncomputable def Nem.op {T : α → E → E} {Λ : ℝ} (hT : Nem ν T Λ) (f : Lp E 2 ν) : Lp E 2 ν :=
  (hT.memLp (Lp.memLp f)).toLp _

theorem Nem.op_ae {T : α → E → E} {Λ : ℝ} (hT : Nem ν T Λ) (f : Lp E 2 ν) :
    (hT.op f : α → E) =ᵐ[ν] fun x => T x (f x) := MemLp.coeFn_toLp _

theorem Nem.op_lip {T : α → E → E} {Λ : ℝ} (hT : Nem ν T Λ) (f g : Lp E 2 ν) :
    ‖hT.op f - hT.op g‖ ≤ Λ * ‖f - g‖ := by
  refine Lp.norm_le_mul_norm_of_ae_le_mul ?_
  filter_upwards [Lp.coeFn_sub (hT.op f) (hT.op g), Lp.coeFn_sub f g, hT.op_ae f, hT.op_ae g]
    with x h1 h2 h3 h4
  rw [h1, h2, Pi.sub_apply, Pi.sub_apply, h3, h4]
  exact hT.lip x _ _

theorem Nem.op_mono {T : α → E → E} {Λ : ℝ} (hT : Nem ν T Λ) (hmono : ∀ x p q, 0 ≤ inner ℝ (T x p - T x q) (p - q))
    (f g : Lp E 2 ν) : 0 ≤ inner ℝ (hT.op f - hT.op g) (f - g) := by
  rw [L2.inner_def]
  refine integral_nonneg_of_ae ?_
  filter_upwards [Lp.coeFn_sub (hT.op f) (hT.op g), Lp.coeFn_sub f g, hT.op_ae f, hT.op_ae g]
    with x h1 h2 h3 h4
  rw [h1, h2, Pi.sub_apply, Pi.sub_apply, h3, h4]
  exact hmono x _ _

/-- L1 `minty_local` -/
theorem minty_local {T : α → E → E} {Λ : ℝ} (hT : Nem ν T Λ)
    (hmono : ∀ x p q, 0 ≤ inner ℝ (T x p - T x q) (p - q)) {a χ : Lp E 2 ν} {an : ℕ → Lp E 2 ν}
    (hw : ∀ z, Tendsto (fun n => inner ℝ (an n) z) atTop (𝓝 (inner ℝ a z)))
    (hTw : ∀ z, Tendsto (fun n => inner ℝ (hT.op (an n)) z) atTop (𝓝 (inner ℝ χ z)))
    (hlim : Tendsto (fun n => inner ℝ (hT.op (an n)) (an n)) atTop (𝓝 (inner ℝ χ a))) :
    (fun x => T x (a x)) =ᵐ[ν] χ := by
  have hline : ∀ w : Lp E 2 ν, ContinuousAt (fun t : ℝ => hT.op (a - t • w)) 0 := by
    intro w
    have hc : Continuous fun t : ℝ => a - t • w := continuous_const.sub (continuous_id.smul continuous_const)
    have hL : LipschitzWith (Real.toNNReal Λ) hT.op := LipschitzWith.of_dist_le_mul fun f g => by
      rw [dist_eq_norm, dist_eq_norm, Real.coe_toNNReal _ hT.nonneg]; exact hT.op_lip f g
    exact (hL.continuous.comp hc).continuousAt
  have h := SOB1.EX.minty_trick (T := hT.op) (fun u v => hT.op_mono hmono u v) hline hw hTw
    (fun ε hε => (hlim.eventually (Iic_mem_nhds (by linarith : inner ℝ χ a < inner ℝ χ a + ε))))
  have h2 := hT.op_ae a
  rw [h] at h2
  exact h2.symm

end Minty

/-- weak sequential compactness of bounded sets in a Hilbert space (sequential Banach-Alaoglu on the separable
    closed span of the sequence, through the Riesz map) -/
theorem weak_extract_H {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H] [CompleteSpace H]
    (f : ℕ → H) {C : ℝ} (hC : ∀ n, ‖f n‖ ≤ C) :
    ∃ a : H, ∃ φ : ℕ → ℕ, StrictMono φ ∧ ∀ z, Tendsto (fun j => inner ℝ (f (φ j)) z) atTop (𝓝 (inner ℝ a z)) := by
  set K : Submodule ℝ H := (Submodule.span ℝ (Set.range f)).topologicalClosure
  have hsep : TopologicalSpace.IsSeparable (K : Set H) := by
    rw [Submodule.topologicalClosure_coe]
    exact (Set.countable_range f).isSeparable.span.closure
  have : TopologicalSpace.SeparableSpace K := hsep.separableSpace
  have : CompleteSpace K := (Submodule.isClosed_topologicalClosure _).completeSpace_coe
  have hmem : ∀ n, f n ∈ K := fun n =>
    Submodule.le_topologicalClosure _ (Submodule.subset_span ⟨n, rfl⟩)
  let fK : ℕ → K := fun n => ⟨f n, hmem n⟩
  let y : ℕ → WeakDual ℝ K := fun n => WeakDual.toStrongDual.symm (InnerProductSpace.toDual ℝ K (fK n))
  have hy : ∀ n, y n ∈ WeakDual.toStrongDual ⁻¹' Metric.closedBall (0 : StrongDual ℝ K) C := by
    intro n
    simp only [Set.mem_preimage, y, LinearEquiv.apply_symm_apply]
    have h1 : ‖InnerProductSpace.toDual ℝ K (fK n)‖ ≤ C := by
      rw [LinearIsometryEquiv.norm_map]; exact hC n
    exact Metric.mem_closedBall.2 ((dist_zero_right _).trans_le h1)
  obtain ⟨a', _, φ, hφ, ht⟩ := WeakDual.isSeqCompact_closedBall ℝ K 0 C hy
  refine ⟨((InnerProductSpace.toDual ℝ K).symm (WeakDual.toStrongDual a') : K), φ, hφ, fun z => ?_⟩
  have hz := ((WeakDual.eval_continuous (K.orthogonalProjectionOnto z)).tendsto a').comp ht
  have e1 : ∀ j, inner ℝ (f (φ j)) z = ((y ∘ φ) j) (K.orthogonalProjectionOnto z) := by
    intro j
    simp only [Function.comp_apply, y]
    rw [show (WeakDual.toStrongDual.symm (InnerProductSpace.toDual ℝ K (fK (φ j))) :
        WeakDual ℝ K) (K.orthogonalProjectionOnto z) = InnerProductSpace.toDual ℝ K (fK (φ j))
          (K.orthogonalProjectionOnto z) from rfl, InnerProductSpace.toDual_apply_apply,
      Submodule.inner_orthogonalProjectionOnto_eq_of_mem_left]
  have e2 : inner ℝ (((InnerProductSpace.toDual ℝ K).symm (WeakDual.toStrongDual a') : K) : H) z =
      a' (K.orthogonalProjectionOnto z) := by
    rw [← Submodule.inner_orthogonalProjectionOnto_eq_of_mem_left, ← InnerProductSpace.toDual_apply_apply,
      LinearIsometryEquiv.apply_symm_apply]
    rfl
  simp only [e1, e2]
  exact hz

end SOB1.GL
