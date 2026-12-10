import SOB1.NirBase

/-!
# SOB1.Nirenberg — A2 stage R2: interior H^2 by Nirenberg's difference quotients

The cut-off data (`Cut`): eta in C^1 with 0 <= eta <= 1 and compact support, N >= |grad eta|, an open-set stand-in W in
Q, a direction l and a step h != 0 with every point within 2|h| of supp eta (along e_l) in W.

* `v_rel`: v = eta^2 D_h u has weak gradient Vv = eta^2 D_h G + 2 eta D_h u grad eta against every C^1 function on R^d.
* `w_rel`: w = D_{-h} v has weak gradient D_{-h} Vv against every C^1 function on R^d.
* hence (R2-T0) v = U b1 and w = U b2 for b1, b2 in V: the test functions of Nirenberg's argument lie in H^1_0(Q).
-/

open MeasureTheory Real Set Filter Topology

namespace SOB1

namespace Box

variable {n : ℕ} (B : Box n)

theorem pdi_mul {f g : Pt n → ℝ} (hf : Differentiable ℝ f) (hg : Differentiable ℝ g) (i : Fin (n + 1)) (x : Pt n) :
    ELV1.D3.pdi (fun y => f y * g y) i x = ELV1.D3.pdi f i x * g x + f x * ELV1.D3.pdi g i x := by
  unfold ELV1.D3.pdi
  have h : HasFDerivAt (fun y => f y * g y) (f x • fderiv ℝ g x + g x • fderiv ℝ f x) x :=
    (hf x).hasFDerivAt.mul (hg x).hasFDerivAt
  rw [h.fderiv]
  simp only [ContinuousLinearMap.add_apply, ContinuousLinearMap.smul_apply, smul_eq_mul]
  ring

theorem tsupport_pdi_subset (φ : Pt n → ℝ) (i : Fin (n + 1)) : tsupport (ELV1.D3.pdi φ i) ⊆ tsupport φ := by
  have e : ELV1.D3.pdi φ i = (fun L : Pt n →L[ℝ] ℝ => L (Pi.single i 1)) ∘ fderiv ℝ φ := rfl
  rw [e]
  exact (tsupport_comp_subset (by simp) _).trans (tsupport_fderiv_subset ℝ)

theorem cpt_of_support {f g : Pt n → ℝ} (hg : HasCompactSupport g) (h : ∀ x, g x = 0 → f x = 0) :
    HasCompactSupport f :=
  hg.mono' fun x hx => subset_tsupport _ (fun h0 => hx (h x h0))

theorem memLp_cpt {c : Pt n → ℝ} (hc : Continuous c) (hs : HasCompactSupport c) : MemLp c 2 volume :=
  hc.memLp_of_hasCompactSupport hs

theorem int_mul {f g : Pt n → ℝ} (hf : MemLp f 2 volume) (hg : MemLp g 2 volume) :
    Integrable (fun x => f x * g x) :=
  hf.integrable_mul hg

theorem memLp_shift {E : Type*} [NormedAddCommGroup E] {f : Pt n → E} (hf : MemLp f 2 volume) (c : Pt n) :
    MemLp (fun x => f (x + c)) 2 volume :=
  hf.comp_measurePreserving (measurePreserving_add_right volume c)

theorem tsupport_shift (φ : Pt n → ℝ) (c : Pt n) :
    tsupport (fun x => φ (x + c)) = (fun x => x + c) ⁻¹' tsupport φ :=
  tsupport_comp_eq_preimage φ (Homeomorph.addRight c)

theorem hasCompactSupport_shift {φ : Pt n → ℝ} (hφ : HasCompactSupport φ) (c : Pt n) :
    HasCompactSupport (fun x => φ (x + c)) :=
  hφ.comp_homeomorph (Homeomorph.addRight c)

theorem zeVi_memLp (y : B.Y) (i : Fin (n + 1)) : MemLp (fun x => B.zeV y x i) 2 volume :=
  (EuclideanSpace.proj i : Vec n →L[ℝ] ℝ).comp_memLp' (B.zeV_memLp _)

/-- the cut-off data of R2-T1 -/
structure Cut (B : Box n) where
  η : Pt n → ℝ
  smooth : ContDiff ℝ 1 η
  nonneg : ∀ x, 0 ≤ η x
  le_one : ∀ x, η x ≤ 1
  cpt : HasCompactSupport η
  N : ℝ
  grad_le : ∀ x, ‖gradVec η x‖ ≤ N
  W : Set (Pt n)
  W_sub : W ⊆ B.Q
  l : Fin (n + 1)
  h : ℝ
  h_ne : h ≠ 0
  margin : ∀ y ∈ tsupport η, ∀ s : ℝ, |s| ≤ 2 * |h| → y + s • eu l ∈ W

namespace Cut

variable {B} (C : Cut B)

/-- e = h e_l -/
noncomputable def e : Pt n := C.h • eu C.l

noncomputable def Du (a : V n) (x : Pt n) : ℝ := (B.ze (B.U a) (x + C.e) - B.ze (B.U a) x) / C.h
noncomputable def DGi (a : V n) (i : Fin (n + 1)) (x : Pt n) : ℝ := (B.zeV (B.Grad a) (x + C.e) i - B.zeV (B.Grad a) x i) / C.h
noncomputable def v (a : V n) (x : Pt n) : ℝ := C.η x ^ 2 * C.Du a x
noncomputable def Vv (a : V n) (x : Pt n) : Vec n :=
  WithLp.toLp 2 fun i => C.η x ^ 2 * C.DGi a i x + 2 * C.η x * C.Du a x * ELV1.D3.pdi C.η i x

theorem η_diff : Differentiable ℝ C.η := C.smooth.differentiable (by norm_num)

theorem pdi_η_cont (i : Fin (n + 1)) : Continuous (ELV1.D3.pdi C.η i) := pdi_continuous C.smooth i

theorem pdi_η_cpt (i : Fin (n + 1)) : HasCompactSupport (ELV1.D3.pdi C.η i) :=
  C.cpt.mono' ((subset_tsupport _).trans (tsupport_pdi_subset _ i))

theorem pdi_η_le (i : Fin (n + 1)) (x : Pt n) : |ELV1.D3.pdi C.η i x| ≤ C.N := by
  refine le_trans ?_ (C.grad_le x)
  have := PiLp.norm_apply_le (gradVec C.η x) i
  simpa [gradVec, Real.norm_eq_abs] using this

theorem T_sub_W {y : Pt n} (hy : y ∈ tsupport C.η) : y ∈ C.W := by
  simpa using C.margin y hy 0 (by simp)

theorem T_sub_Q {y : Pt n} (hy : y ∈ tsupport C.η) : y ∈ B.Q := C.W_sub (C.T_sub_W hy)

theorem η_eq_zero {x : Pt n} (hx : x ∉ tsupport C.η) : C.η x = 0 := image_eq_zero_of_notMem_tsupport hx


theorem Du_memLp (a : V n) : MemLp (C.Du a) 2 volume :=
  (((memLp_shift (B.ze_memLp (B.U a)) C.e).sub (B.ze_memLp (B.U a))).const_mul C.h⁻¹).ae_eq
    (Eventually.of_forall fun x => by simp [Du, div_eq_inv_mul])

theorem DGi_memLp (a : V n) (i : Fin (n + 1)) : MemLp (C.DGi a i) 2 volume :=
  (((memLp_shift (B.zeVi_memLp (B.Grad a) i) C.e).sub (B.zeVi_memLp (B.Grad a) i)).const_mul C.h⁻¹).ae_eq
    (Eventually.of_forall fun x => by simp [DGi, div_eq_inv_mul])

/-- a test function supported in supp eta, and its shifts, are tests on Q -/
theorem test_of_sub {φ : Pt n → ℝ} (hφ : ContDiff ℝ 1 φ) (hs : HasCompactSupport φ)
    (hsub : tsupport φ ⊆ tsupport C.η) (s : ℝ) (hsl : |s| ≤ 2 * |C.h|) :
    ELV1.D3.IsTestU B.Q (fun x => φ (x + (-s) • eu C.l)) := by
  refine ⟨hφ.comp (contDiff_id.add contDiff_const), hasCompactSupport_shift hs _, ?_⟩
  rw [tsupport_shift]
  intro x hx
  have hy := hsub hx
  have := C.margin _ hy s hsl
  simp only [neg_smul, ← sub_eq_add_neg, sub_add_cancel] at this
  exact C.W_sub this

/-- v_rel: the weak gradient of v = eta^2 D_h u -/
theorem v_rel (a : V n) {ψ : Pt n → ℝ} (hψ : ContDiff ℝ 1 ψ) (i : Fin (n + 1)) :
    ∫ x, C.v a x * ELV1.D3.pdi ψ i x = -∫ x, C.Vv a x i * ψ x := by
  have hψd : Differentiable ℝ ψ := hψ.differentiable (by norm_num)
  set φ : Pt n → ℝ := fun x => C.η x ^ 2 * ψ x
  have hη2 : ContDiff ℝ 1 fun x => C.η x ^ 2 := C.smooth.pow 2
  have hφ : ContDiff ℝ 1 φ := hη2.mul hψ
  have hφs : HasCompactSupport φ := cpt_of_support C.cpt fun x h0 => by simp [φ, h0]
  have hφsub : tsupport φ ⊆ tsupport C.η := by
    refine closure_mono fun x hx => ?_
    simp only [Function.mem_support, φ] at hx ⊢
    intro h0; apply hx; simp [h0]
  -- the product rule for phi
  have hpφ : ∀ x, ELV1.D3.pdi φ i x
      = C.η x ^ 2 * ELV1.D3.pdi ψ i x + 2 * C.η x * ELV1.D3.pdi C.η i x * ψ x := by
    intro x
    rw [pdi_mul (hη2.differentiable (by norm_num)) hψd]
    have : ELV1.D3.pdi (fun y => C.η y ^ 2) i x = 2 * C.η x * ELV1.D3.pdi C.η i x := by
      have h2 : (fun y => C.η y ^ 2) = fun y => C.η y * C.η y := by funext y; ring
      rw [h2, pdi_mul C.η_diff C.η_diff]; ring
    rw [this]; ring
  -- the tests phi and phi(. - h e_l)
  have ht0 : ELV1.D3.IsTestU B.Q φ := by
    have := C.test_of_sub hφ hφs hφsub 0 (by simp)
    simpa using this
  have ht1 := C.test_of_sub hφ hφs hφsub C.h (by have := abs_nonneg C.h; linarith)
  -- weak relations for u
  have hw0 := B.ze_weak a ht0 i
  have hw1 := B.ze_weak a ht1 i
  simp_rw [pdi_shift] at hw1
  -- integrability
  have hpc : Continuous (ELV1.D3.pdi φ i) := pdi_continuous hφ i
  have hpcs : HasCompactSupport (ELV1.D3.pdi φ i) :=
    hφs.mono' ((subset_tsupport _).trans (tsupport_pdi_subset _ i))
  have hpL : MemLp (ELV1.D3.pdi φ i) 2 volume := memLp_cpt hpc hpcs
  have hφL : MemLp φ 2 volume := memLp_cpt hφ.continuous hφs
  set c2 : Pt n → ℝ := fun x => 2 * C.η x * ELV1.D3.pdi C.η i x * ψ x
  have hc2c : Continuous c2 := ((continuous_const.mul C.smooth.continuous).mul (C.pdi_η_cont i)).mul
    hψ.continuous
  have hc2s : HasCompactSupport c2 := cpt_of_support C.cpt fun x h0 => by simp [c2, h0]
  have hc2L : MemLp c2 2 volume := memLp_cpt hc2c hc2s
  have hu := B.ze_memLp (B.U a)
  have huS := memLp_shift hu C.e
  have hGi := B.zeVi_memLp (B.Grad a) i
  have hGiS := memLp_shift hGi C.e
  -- step 1: eta^2 d psi = d phi - c2
  have s1 : ∫ x, C.v a x * ELV1.D3.pdi ψ i x
      = (∫ x, C.Du a x * ELV1.D3.pdi φ i x) - ∫ x, C.Du a x * c2 x := by
    rw [← integral_sub (int_mul (C.Du_memLp a) hpL) (int_mul (C.Du_memLp a) hc2L)]
    refine integral_congr_ae (Eventually.of_forall fun x => ?_)
    simp only [v, hpφ, c2]; ring
  -- step 2: int D_h u d phi = - int D_h G_i phi
  have s2 : ∫ x, C.Du a x * ELV1.D3.pdi φ i x = -∫ x, C.DGi a i x * φ x := by
    have e1 : ∫ x, C.Du a x * ELV1.D3.pdi φ i x
        = ((∫ x, B.ze (B.U a) (x + C.e) * ELV1.D3.pdi φ i x) - ∫ x, B.ze (B.U a) x * ELV1.D3.pdi φ i x) / C.h := by
      rw [← integral_sub (int_mul huS hpL) (int_mul hu hpL), ← integral_div]
      refine integral_congr_ae (Eventually.of_forall fun x => ?_)
      simp only [Du]; ring
    have e2 : ∫ x, C.DGi a i x * φ x
        = ((∫ x, B.zeV (B.Grad a) (x + C.e) i * φ x) - ∫ x, B.zeV (B.Grad a) x i * φ x) / C.h := by
      rw [← integral_sub (int_mul hGiS hφL) (int_mul hGi hφL), ← integral_div]
      refine integral_congr_ae (Eventually.of_forall fun x => ?_)
      simp only [DGi]; ring
    have e3 : ∫ x, B.ze (B.U a) (x + C.e) * ELV1.D3.pdi φ i x
        = ∫ x, B.ze (B.U a) x * ELV1.D3.pdi φ i (x + (-C.h) • eu C.l) := by
      rw [integral_shift_mul]
      simp only [e, sub_eq_add_neg, neg_smul]
    have e4 : ∫ x, B.zeV (B.Grad a) (x + C.e) i * φ x = ∫ x, B.zeV (B.Grad a) x i * φ (x + (-C.h) • eu C.l) := by
      rw [integral_shift_mul (fun x => B.zeV (B.Grad a) x i)]
      simp only [e, sub_eq_add_neg, neg_smul]
    rw [e1, e2, e3, e4, hw1, hw0]
    ring
  -- step 3: assemble
  rw [s1, s2]
  have s3 : ∫ x, C.Vv a x i * ψ x = (∫ x, C.DGi a i x * φ x) + ∫ x, C.Du a x * c2 x := by
    rw [← integral_add (int_mul (C.DGi_memLp a i) hφL) (int_mul (C.Du_memLp a) hc2L)]
    refine integral_congr_ae (Eventually.of_forall fun x => ?_)
    simp only [Vv, φ, c2]; ring
  rw [s3]; ring

/-! ## D_{-h} v, its weak gradient, and membership in V -/

noncomputable def DG (a : V n) (x : Pt n) : Vec n := C.h⁻¹ • (B.zeV (B.Grad a) (x + C.e) - B.zeV (B.Grad a) x)

noncomputable def w (a : V n) (x : Pt n) : ℝ := (C.v a (x - C.e) - C.v a x) / (-C.h)

noncomputable def Ww (a : V n) (x : Pt n) : Vec n := (-C.h)⁻¹ • (C.Vv a (x - C.e) - C.Vv a x)

theorem DG_apply (a : V n) (x : Pt n) (i : Fin (n + 1)) : C.DG a x i = C.DGi a i x := by
  simp [DG, DGi, div_eq_inv_mul]

theorem Vv_eq (a : V n) (x : Pt n) :
    C.Vv a x = (C.η x ^ 2) • C.DG a x + (2 * C.η x * C.Du a x) • gradVec C.η x := by
  ext i
  simp [Vv, DG_apply, gradVec]

theorem DG_memLp (a : V n) : MemLp (C.DG a) 2 volume :=
  ((memLp_shift (B.zeV_memLp (B.Grad a)) C.e).sub (B.zeV_memLp (B.Grad a))).const_smul C.h⁻¹

theorem memLp_mul_bdd {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {f : Pt n → E} {c : Pt n → ℝ}
    (hf : MemLp f 2 volume) (hc : Continuous c) (M : ℝ) (hM : ∀ x, |c x| ≤ M) :
    MemLp (fun x => c x • f x) 2 volume :=
  hf.of_le_mul (hc.aestronglyMeasurable.smul hf.1) (Eventually.of_forall fun x => by
    rw [norm_smul, Real.norm_eq_abs]; exact mul_le_mul_of_nonneg_right (hM x) (norm_nonneg _))

theorem η_abs_le (x : Pt n) : |C.η x| ≤ 1 := by
  rw [abs_of_nonneg (C.nonneg x)]; exact C.le_one x

theorem v_memLp (a : V n) : MemLp (C.v a) 2 volume := by
  have h := memLp_mul_bdd (c := fun x => C.η x ^ 2) (C.Du_memLp a) (C.smooth.continuous.pow 2) 1 fun x => by
    rw [abs_pow]; exact pow_le_one₀ (abs_nonneg _) (C.η_abs_le x)
  simp only [smul_eq_mul] at h
  exact h

theorem Vv_memLp (a : V n) : MemLp (C.Vv a) 2 volume := by
  have h1 := memLp_mul_bdd (c := fun x => C.η x ^ 2) (C.DG_memLp a) (C.smooth.continuous.pow 2) 1 fun x => by
    rw [abs_pow]; exact pow_le_one₀ (abs_nonneg _) (C.η_abs_le x)
  have h2 : MemLp (fun x => (2 * C.η x * C.Du a x) • gradVec C.η x) 2 volume := by
    have hg : Continuous (gradVec C.η) := gradVec_continuous C.smooth
    obtain ⟨M, hM⟩ : ∃ M, ∀ x, ‖gradVec C.η x‖ ≤ M := ⟨C.N, C.grad_le⟩
    have := memLp_mul_bdd (f := fun x => C.Du a x) (c := fun x => 2 * C.η x) (C.Du_memLp a)
      (continuous_const.mul C.smooth.continuous) 2 fun x => by
        rw [abs_mul, abs_two]; nlinarith [C.η_abs_le x]
    refine this.of_le_mul (c := M) ?_ (Eventually.of_forall fun x => ?_)
    · exact ((continuous_const.mul C.smooth.continuous).aestronglyMeasurable.mul (C.Du_memLp a).1).smul
        hg.aestronglyMeasurable
    · rw [norm_smul, smul_eq_mul, mul_comm M]
      have : ‖2 * C.η x * C.Du a x‖ = ‖2 * C.η x * C.Du a x‖ := rfl
      rw [show 2 * C.η x * C.Du a x = 2 * C.η x * C.Du a x from rfl]
      exact mul_le_mul_of_nonneg_left (hM x) (norm_nonneg _)
  have := h1.add h2
  refine this.ae_eq (Eventually.of_forall fun x => ?_)
  simp [Vv_eq]

theorem v_zero {a : V n} {x : Pt n} (hx : x ∉ tsupport C.η) : C.v a x = 0 := by
  simp [v, C.η_eq_zero hx]

theorem Vv_zero {a : V n} {x : Pt n} (hx : x ∉ tsupport C.η) : C.Vv a x = 0 := by
  rw [Vv_eq]
  have hg : gradVec C.η x = 0 := by
    have hz : fderiv ℝ C.η x = 0 := by
      have := (notMem_tsupport_iff_eventuallyEq.1 hx).fderiv_eq (𝕜 := ℝ)
      rw [this]; simp
    unfold gradVec ELV1.D3.pdi; rw [hz]; ext i; simp
  simp [C.η_eq_zero hx, hg]

/-- the compact set carrying w -/
noncomputable def Kw : Set (Pt n) := tsupport C.η ∪ (fun x => x + C.e) '' tsupport C.η

theorem Kw_compact : IsCompact C.Kw :=
  C.cpt.isCompact.union (C.cpt.isCompact.image (continuous_id.add continuous_const))

theorem shift_mem_Kw {x : Pt n} (hx : x - C.e ∈ tsupport C.η) : x ∈ C.Kw :=
  Or.inr ⟨x - C.e, hx, by simp⟩

theorem w_zero {a : V n} {x : Pt n} (hx : x ∉ C.Kw) : C.w a x = 0 := by
  have h1 : x ∉ tsupport C.η := fun h => hx (Or.inl h)
  have h2 : x - C.e ∉ tsupport C.η := fun h => hx (C.shift_mem_Kw h)
  simp [w, C.v_zero h1, C.v_zero h2]

theorem Ww_zero {a : V n} {x : Pt n} (hx : x ∉ C.Kw) : C.Ww a x = 0 := by
  have h1 : x ∉ tsupport C.η := fun h => hx (Or.inl h)
  have h2 : x - C.e ∉ tsupport C.η := fun h => hx (C.shift_mem_Kw h)
  simp [Ww, C.Vv_zero h1, C.Vv_zero h2]

theorem Kw_sub_Q {x : Pt n} (hx : x ∈ C.Kw) : x ∈ B.Q := by
  rcases hx with h | ⟨y, hy, rfl⟩
  · exact C.T_sub_Q h
  · exact C.W_sub (C.margin y hy C.h (by have := abs_nonneg C.h; linarith))

/-- integrability of a compactly carried L^2 function against a continuous function -/
theorem int_cpt {f g : Pt n → ℝ} {K : Set (Pt n)} (hK : IsCompact K) (hf : MemLp f 2 volume)
    (hf0 : ∀ x ∉ K, f x = 0) (hg : Continuous g) : Integrable (fun x => f x * g x) := by
  haveI : IsFiniteMeasure (volume.restrict K) := isFiniteMeasure_restrict.2 hK.measure_lt_top.ne
  have h1 : IntegrableOn f K := (hf.restrict K).integrable (by norm_num)
  exact (h1.mul_continuousOn hg.continuousOn hK).integrable_of_forall_notMem_eq_zero
    fun x hx => by simp [hf0 x hx]

theorem Vvi_memLp (a : V n) (i : Fin (n + 1)) : MemLp (fun x => C.Vv a x i) 2 volume :=
  (EuclideanSpace.proj i : Vec n →L[ℝ] ℝ).comp_memLp' (C.Vv_memLp a)

/-- w_rel: the weak gradient of w = D_{-h} v -/
theorem w_rel (a : V n) {ψ : Pt n → ℝ} (hψ : ContDiff ℝ 1 ψ) (i : Fin (n + 1)) :
    ∫ x, C.w a x * ELV1.D3.pdi ψ i x = -∫ x, C.Ww a x i * ψ x := by
  have hψd : Differentiable ℝ ψ := hψ.differentiable (by norm_num)
  set ψ' : Pt n → ℝ := fun x => ψ (x + C.e) - ψ x
  have hψ' : ContDiff ℝ 1 ψ' := (hψ.comp (contDiff_id.add contDiff_const)).sub hψ
  have hr := C.v_rel a hψ' i
  have hp' : ∀ x, ELV1.D3.pdi ψ' i x = ELV1.D3.pdi ψ i (x + C.e) - ELV1.D3.pdi ψ i x := by
    intro x
    have h1 : Differentiable ℝ fun y => ψ (y + C.e) := hψd.comp (differentiable_id.add_const _)
    unfold ELV1.D3.pdi
    have h : HasFDerivAt ψ' (fderiv ℝ (fun y => ψ (y + C.e)) x - fderiv ℝ ψ x) x :=
      (h1 x).hasFDerivAt.sub (hψd x).hasFDerivAt
    rw [h.fderiv, ContinuousLinearMap.sub_apply, fderiv_comp_add_right]
  have hvT : ∀ x ∉ tsupport C.η, C.v a x = 0 := fun x hx => C.v_zero hx
  have hVT : ∀ x ∉ tsupport C.η, C.Vv a x i = 0 := fun x hx => by simp [C.Vv_zero hx]
  have hT := C.cpt.isCompact
  have hpc : Continuous (ELV1.D3.pdi ψ i) := pdi_continuous hψ i
  have hpcS : Continuous fun x => ELV1.D3.pdi ψ i (x + C.e) := hpc.comp (continuous_id.add continuous_const)
  have hψS : Continuous fun x => ψ (x + C.e) := hψ.continuous.comp (continuous_id.add continuous_const)
  -- left side
  have eL : ∫ x, C.w a x * ELV1.D3.pdi ψ i x
      = ((∫ x, C.v a x * ELV1.D3.pdi ψ i (x + C.e)) - ∫ x, C.v a x * ELV1.D3.pdi ψ i x) / (-C.h) := by
    have hs : ∫ x, C.v a (x - C.e) * ELV1.D3.pdi ψ i x = ∫ x, C.v a x * ELV1.D3.pdi ψ i (x + C.e) := by
      rw [← integral_add_right_eq_self (fun x => C.v a (x - C.e) * ELV1.D3.pdi ψ i x) C.e]
      simp
    have hiS : Integrable fun x => C.v a (x - C.e) * ELV1.D3.pdi ψ i x := by
      have := (int_cpt hT (C.v_memLp a) hvT hpcS).comp_sub_right C.e
      simpa using this
    rw [← hs, ← integral_sub hiS (int_cpt hT (C.v_memLp a) hvT hpc), ← integral_div]
    refine integral_congr_ae (Eventually.of_forall fun x => ?_)
    simp only [w]; ring
  have eR : ∫ x, C.Ww a x i * ψ x
      = ((∫ x, C.Vv a x i * ψ (x + C.e)) - ∫ x, C.Vv a x i * ψ x) / (-C.h) := by
    have hs : ∫ x, C.Vv a (x - C.e) i * ψ x = ∫ x, C.Vv a x i * ψ (x + C.e) := by
      rw [← integral_add_right_eq_self (fun x => C.Vv a (x - C.e) i * ψ x) C.e]
      simp
    have hiS : Integrable fun x => C.Vv a (x - C.e) i * ψ x := by
      have := (int_cpt hT (C.Vvi_memLp a i) hVT hψS).comp_sub_right C.e
      simpa using this
    rw [← hs, ← integral_sub hiS (int_cpt hT (C.Vvi_memLp a i) hVT hψ.continuous), ← integral_div]
    refine integral_congr_ae (Eventually.of_forall fun x => ?_)
    simp [Ww, div_eq_inv_mul]; ring
  have eV : ∫ x, C.v a x * ELV1.D3.pdi ψ' i x
      = (∫ x, C.v a x * ELV1.D3.pdi ψ i (x + C.e)) - ∫ x, C.v a x * ELV1.D3.pdi ψ i x := by
    rw [← integral_sub (int_cpt hT (C.v_memLp a) hvT hpcS) (int_cpt hT (C.v_memLp a) hvT hpc)]
    refine integral_congr_ae (Eventually.of_forall fun x => ?_)
    simp only [hp']; ring
  have eW : ∫ x, C.Vv a x i * ψ' x = (∫ x, C.Vv a x i * ψ (x + C.e)) - ∫ x, C.Vv a x i * ψ x := by
    rw [← integral_sub (int_cpt hT (C.Vvi_memLp a i) hVT hψS) (int_cpt hT (C.Vvi_memLp a i) hVT hψ.continuous)]
    refine integral_congr_ae (Eventually.of_forall fun x => ?_)
    simp only [ψ']; ring
  rw [eL, eR, ← eV, ← eW, hr]
  have hh := C.h_ne
  field_simp

/-- R2-T0 applied: v and w are in V -/
theorem v_mem (a : V n) : ∃ b : V n, (B.U b : Pt n → ℝ) =ᵐ[B.μ] C.v a ∧
    (B.Grad b : Pt n → Vec n) =ᵐ[B.μ] C.Vv a :=
  B.H1c_mem ((C.v_memLp a).restrict B.Q) ((C.Vv_memLp a).restrict B.Q)
    (fun x hx => C.v_zero fun h => hx (C.T_sub_Q h)) (fun x hx => C.Vv_zero fun h => hx (C.T_sub_Q h))
    (fun ψ hψ i => C.v_rel a hψ i)

theorem w_memLp (a : V n) : MemLp (C.w a) 2 volume :=
  (((C.v_memLp a).comp_measurePreserving (measurePreserving_sub_right volume C.e)).sub
    (C.v_memLp a)).const_mul (-C.h)⁻¹ |>.ae_eq (Eventually.of_forall fun x => by
      simp [w, div_eq_inv_mul])

theorem Ww_memLp (a : V n) : MemLp (C.Ww a) 2 volume :=
  ((C.Vv_memLp a).comp_measurePreserving (measurePreserving_sub_right volume C.e)).sub
    (C.Vv_memLp a) |>.const_smul (-C.h)⁻¹

theorem w_mem (a : V n) : ∃ b : V n, (B.U b : Pt n → ℝ) =ᵐ[B.μ] C.w a ∧
    (B.Grad b : Pt n → Vec n) =ᵐ[B.μ] C.Ww a :=
  B.H1c_mem ((C.w_memLp a).restrict B.Q) ((C.Ww_memLp a).restrict B.Q)
    (fun x hx => C.w_zero fun h => hx (C.Kw_sub_Q h)) (fun x hx => C.Ww_zero fun h => hx (C.Kw_sub_Q h))
    (fun ψ hψ i => C.w_rel a hψ i)

end Cut

end Box

end SOB1
