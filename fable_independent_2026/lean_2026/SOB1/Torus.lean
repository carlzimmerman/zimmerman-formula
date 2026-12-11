import SOB1.Diag
import DRV1.G8bChain
import Mathlib.Analysis.Fourier.AddCircleMulti
import Mathlib.Topology.Semicontinuity.Basic

/-!
# SOB1.Torus — A4: DRV1 row S14b on the periodic 3-torus

Criteria FROZEN_CRITERIA_A4.md (committed alone first). Complex scalars throughout.

* Generic (any index set with weights lam >= lam_min > 0): the complex diagonal operator `cdiag`, its symmetry, order,
  units; J = cdiag(lam^-1/2) (H-W), J J* = cdiag(1/lam) and weak uniqueness (H-R), diagonal media (H-T), and G8b's
  `Cont_chain` on l^2.
* T^3: modes m in Z^3 \ {0}, lam_m = (2 pi / l)^2 |m|^2 >= (2 pi / l)^2 (`k_gap`); Mathlib's `mFourierBasis`
  identifies L^2(T^3) with l^2(Z^3; C) (`torus_parseval`).
* N1: KM1's Minkowski scalar sector and HLT1's uniform host, mode by mode, uniformly in the wavevector.
* N3: `chain_of_isometry` (generic), the Prop `FormDomain` (NOT an axiom) and `chain_modulo_formDomain`.
-/

open Real Filter Topology ContinuousLinearMap

namespace SOB1.Torus

/-! ## Complex diagonal operators on l^2 -/

variable {ι : Type*}

/-- complex l^2 -/
noncomputable abbrev C2 (ι : Type*) := lp (fun _ : ι => ℂ) 2

theorem cdiag_memℓp (m : ι → ℝ) {M : ℝ} (hm : ∀ k, |m k| ≤ M) (a : C2 ι) :
    Memℓp (fun k => (m k : ℂ) * a k) 2 := by
  refine memℓp_gen ?_
  have hs := (lp.memℓp a).summable (by norm_num : 0 < (2 : ENNReal).toReal)
  simp only [sq_toReal] at hs ⊢
  refine Summable.of_nonneg_of_le (fun k => by positivity) (fun k => ?_) (hs.mul_left (M ^ 2))
  rw [norm_mul, mul_pow, Complex.norm_real, Real.norm_eq_abs]
  have : |m k| ^ 2 ≤ M ^ 2 := pow_le_pow_left₀ (abs_nonneg _) (hm k) 2
  exact mul_le_mul_of_nonneg_right this (by positivity)

/-- the diagonal map a |-> (m_k a_k) -/
noncomputable def cdiagFun (m : ι → ℝ) {M : ℝ} (hm : ∀ k, |m k| ≤ M) (a : C2 ι) : C2 ι :=
  ⟨fun k => (m k : ℂ) * a k, cdiag_memℓp m hm a⟩

theorem cdiag_norm_le (m : ι → ℝ) {M : ℝ} (hM : 0 ≤ M) (hm : ∀ k, |m k| ≤ M) (a : C2 ι) :
    ‖cdiagFun m hm a‖ ≤ M * ‖a‖ := by
  refine lp.norm_le_of_forall_sum_le (by norm_num) (by positivity) fun s => ?_
  have h := lp.sum_rpow_le_norm_rpow (by norm_num : 0 < (2 : ENNReal).toReal) a s
  simp only [sq_toReal] at h ⊢
  calc ∑ k ∈ s, ‖cdiagFun m hm a k‖ ^ 2 ≤ ∑ k ∈ s, M ^ 2 * ‖a k‖ ^ 2 := by
        refine Finset.sum_le_sum fun k _ => ?_
        change ‖(m k : ℂ) * a k‖ ^ 2 ≤ _
        rw [norm_mul, mul_pow, Complex.norm_real, Real.norm_eq_abs]
        have : |m k| ^ 2 ≤ M ^ 2 := pow_le_pow_left₀ (abs_nonneg _) (hm k) 2
        exact mul_le_mul_of_nonneg_right this (by positivity)
    _ = M ^ 2 * ∑ k ∈ s, ‖a k‖ ^ 2 := by rw [Finset.mul_sum]
    _ ≤ M ^ 2 * ‖a‖ ^ 2 := mul_le_mul_of_nonneg_left h (sq_nonneg _)
    _ = (M * ‖a‖) ^ 2 := by ring

/-- the complex diagonal operator with a bounded real multiplier -/
noncomputable def cdiag (m : ι → ℝ) {M : ℝ} (hM : 0 ≤ M) (hm : ∀ k, |m k| ≤ M) : C2 ι →L[ℂ] C2 ι :=
  LinearMap.mkContinuous
    { toFun := cdiagFun m hm
      map_add' := fun a b => by
        ext k; simp only [cdiagFun, lp.coeFn_add, Pi.add_apply]; ring
      map_smul' := fun c a => by
        ext k; simp only [cdiagFun, lp.coeFn_smul, Pi.smul_apply, smul_eq_mul, RingHom.id_apply]; ring }
    M (cdiag_norm_le m hM hm)

theorem cdiag_apply (m : ι → ℝ) {M : ℝ} (hM : 0 ≤ M) (hm : ∀ k, |m k| ≤ M) (a : C2 ι) (k : ι) :
    cdiag m hM hm a k = (m k : ℂ) * a k := rfl

theorem cdiag_symm (m : ι → ℝ) {M : ℝ} (hM : 0 ≤ M) (hm : ∀ k, |m k| ≤ M) (x y : C2 ι) :
    inner ℂ (cdiag m hM hm x) y = inner ℂ x (cdiag m hM hm y) := by
  rw [lp.inner_eq_tsum, lp.inner_eq_tsum]
  refine tsum_congr fun k => ?_
  rw [cdiag_apply, cdiag_apply, ← smul_eq_mul, ← smul_eq_mul, inner_smul_left, inner_smul_right, Complex.conj_ofReal]

theorem cdiag_adjoint (m : ι → ℝ) {M : ℝ} (hM : 0 ≤ M) (hm : ∀ k, |m k| ≤ M) :
    adjoint (cdiag m hM hm) = cdiag m hM hm :=
  ((eq_adjoint_iff (cdiag m hM hm) (cdiag m hM hm)).2 (cdiag_symm m hM hm)).symm

theorem cdiag_inner_self (m : ι → ℝ) {M : ℝ} (hM : 0 ≤ M) (hm : ∀ k, |m k| ≤ M) (x : C2 ι) :
    inner ℂ (cdiag m hM hm x) x = ((∑' k, m k * ‖x k‖ ^ 2 : ℝ) : ℂ) := by
  rw [lp.inner_eq_tsum, Complex.ofReal_tsum]
  refine tsum_congr fun k => ?_
  rw [cdiag_apply, ← smul_eq_mul, inner_smul_left, Complex.conj_ofReal, inner_self_eq_norm_sq_to_K]
  push_cast; rfl

theorem cdiag_nonneg (m : ι → ℝ) {M : ℝ} (hM : 0 ≤ M) (hm : ∀ k, |m k| ≤ M) (h0 : ∀ k, 0 ≤ m k) :
    0 ≤ cdiag m hM hm := by
  rw [ContinuousLinearMap.le_def, sub_zero, isPositive_iff]
  refine ⟨fun x y => cdiag_symm m hM hm x y, fun x => ?_⟩
  rw [cdiag_inner_self]
  exact Complex.zero_le_real.2 (tsum_nonneg fun k => mul_nonneg (h0 k) (sq_nonneg _))

theorem cdiag_sub (m m' : ι → ℝ) {M M' D : ℝ} (hM : 0 ≤ M) (hm : ∀ k, |m k| ≤ M) (hM' : 0 ≤ M')
    (hm' : ∀ k, |m' k| ≤ M') (hD : 0 ≤ D) (hd : ∀ k, |m' k - m k| ≤ D) :
    cdiag m' hM' hm' - cdiag m hM hm = cdiag (fun k => m' k - m k) hD hd := by
  ext a k; simp only [sub_apply, lp.coeFn_sub, Pi.sub_apply, cdiag_apply]; push_cast; ring

theorem cdiag_const (c : ℝ) {M : ℝ} (hM : 0 ≤ M) (hm : ∀ _ : ι, |c| ≤ M) :
    cdiag (fun _ : ι => c) hM hm = (c : ℂ) • (1 : C2 ι →L[ℂ] C2 ι) := by
  ext a k
  simp only [cdiag_apply, smul_apply, lp.coeFn_smul, Pi.smul_apply, smul_eq_mul]; rfl

theorem cdiag_comp (m m' : ι → ℝ) {M M' : ℝ} (hM : 0 ≤ M) (hm : ∀ k, |m k| ≤ M) (hM' : 0 ≤ M')
    (hm' : ∀ k, |m' k| ≤ M') (hMM : 0 ≤ M * M') (hmm : ∀ k, |m k * m' k| ≤ M * M') :
    cdiag m hM hm ∘L cdiag m' hM' hm' = cdiag (fun k => m k * m' k) hMM hmm := by
  ext a k; simp only [comp_apply, cdiag_apply]; push_cast; ring

/-- pointwise bounds lo <= m <= hi give Loewner bounds -/
theorem cdiag_le_bounds (m : ι → ℝ) {M : ℝ} (hM : 0 ≤ M) (hm : ∀ k, |m k| ≤ M) {lo hi : ℝ}
    (hlo : ∀ k, lo ≤ m k) (hhi : ∀ k, m k ≤ hi) :
    (lo : ℂ) • (1 : C2 ι →L[ℂ] C2 ι) ≤ cdiag m hM hm ∧ cdiag m hM hm ≤ (hi : ℂ) • (1 : C2 ι →L[ℂ] C2 ι) := by
  have hlo' : ∀ _ : ι, |lo| ≤ |lo| := fun _ => le_rfl
  have hhi' : ∀ _ : ι, |hi| ≤ |hi| := fun _ => le_rfl
  constructor
  · rw [← cdiag_const lo (abs_nonneg lo) hlo', ContinuousLinearMap.le_def,
      cdiag_sub _ _ _ _ _ _ (by positivity : 0 ≤ M + |lo|) (fun k => (abs_sub _ _).trans (by gcongr; exact hm k))]
    have := cdiag_nonneg (fun k => m k - lo) (by positivity : 0 ≤ M + |lo|)
      (fun k => (abs_sub _ _).trans (by gcongr; exact hm k)) (fun k => by linarith [hlo k])
    rwa [ContinuousLinearMap.le_def, sub_zero] at this
  · rw [← cdiag_const hi (abs_nonneg hi) hhi', ContinuousLinearMap.le_def,
      cdiag_sub _ _ _ _ _ _ (by positivity : 0 ≤ |hi| + M) (fun k => (abs_sub _ _).trans (by gcongr; exact hm k))]
    have := cdiag_nonneg (fun k => hi - m k) (by positivity : 0 ≤ |hi| + M)
      (fun k => (abs_sub _ _).trans (by gcongr; exact hm k)) (fun k => by linarith [hhi k])
    rwa [ContinuousLinearMap.le_def, sub_zero] at this

/-- a multiplier with delta <= m <= M, delta > 0, gives a unit -/
noncomputable def cdiagUnit (m : ι → ℝ) {δ M : ℝ} (hδ : 0 < δ) (hδM : δ ≤ M) (hlo : ∀ k, δ ≤ m k)
    (hhi : ∀ k, m k ≤ M) : (C2 ι →L[ℂ] C2 ι)ˣ where
  val := cdiag m (hδ.le.trans hδM)
    (fun k => by rw [abs_of_pos (hδ.trans_le (hlo k))]; exact hhi k)
  inv := cdiag (fun k => 1 / m k) (by positivity : 0 ≤ 1 / δ)
    (fun k => by
      have hk := hδ.trans_le (hlo k)
      rw [abs_of_pos (by positivity)]; exact one_div_le_one_div_of_le hδ (hlo k))
  val_inv := by
    ext a k; change (m k : ℂ) * (((1 / m k : ℝ) : ℂ) * a k) = a k
    have : (m k : ℂ) ≠ 0 := by exact_mod_cast (hδ.trans_le (hlo k)).ne'
    push_cast; field_simp
  inv_val := by
    ext a k; change ((1 / m k : ℝ) : ℂ) * ((m k : ℂ) * a k) = a k
    have : (m k : ℂ) ≠ 0 := by exact_mod_cast (hδ.trans_le (hlo k)).ne'
    push_cast; field_simp

/-! ## H-W, H-R, H-T on l^2 with weights lam >= lam_min > 0 -/

section Weighted

variable (W : Weights ι)

theorem JC_bound : 0 ≤ 1 / sqrt W.lmin := by have := W.lmin_pos; positivity

/-- J b = (lam_k^-1/2 b_k): the embedding of the form domain (gradient coordinates) into L^2 -/
noncomputable def JC : C2 ι →L[ℂ] C2 ι := cdiag W.m (JC_bound W) W.m_bound

theorem JC_apply (b : C2 ι) (k : ι) : JC W b k = (W.m k : ℂ) * b k := rfl

theorem m_pos (k : ι) : 0 < W.m k := by unfold Weights.m; have := W.lam_pos k; positivity

theorem lam_m_sq (k : ι) : W.lam k * W.m k ^ 2 = 1 := by
  unfold Weights.m; rw [div_pow, sq_sqrt (W.lam_pos k).le]; have := W.lam_pos k; field_simp

/-- H-W: Poincare, ||J b|| <= lam_min^-1/2 ||b|| -/
theorem JC_norm (b : C2 ι) : ‖JC W b‖ ≤ 1 / sqrt W.lmin * ‖b‖ := cdiag_norm_le _ (JC_bound W) W.m_bound b

theorem JC_poincare_sq (b : C2 ι) : W.lmin * ‖JC W b‖ ^ 2 ≤ ‖b‖ ^ 2 := by
  have h := JC_norm W b
  have hs := sqrt_pos.2 W.lmin_pos
  rw [one_div_mul_eq_div, le_div_iff₀ hs] at h
  have h2 := pow_le_pow_left₀ (by positivity) h 2
  rw [mul_pow, sq_sqrt W.lmin_pos.le] at h2
  linarith

theorem JC_injective : Function.Injective (JC W) := by
  intro a b h
  ext k
  have h1 := congrArg (fun x : C2 ι => x k) h
  simp only [JC_apply] at h1
  have hm : (W.m k : ℂ) ≠ 0 := by exact_mod_cast (m_pos W k).ne'
  exact mul_left_cancel₀ hm h1

/-- H-W: the form identity sum lam_k |(J b)_k|^2 = ||b||^2 -/
theorem form_identity (b : C2 ι) : HasSum (fun k => W.lam k * ‖JC W b k‖ ^ 2) (‖b‖ ^ 2) := by
  have h := lp.hasSum_norm (by norm_num : 0 < (2 : ENNReal).toReal) b
  simp only [sq_toReal] at h
  convert h using 1
  funext k
  rw [JC_apply, norm_mul, Complex.norm_real, Real.norm_eq_abs, mul_pow, sq_abs, ← mul_assoc, lam_m_sq, one_mul]

/-- H-W: the form domain is {c : sum lam_k |c_k|^2 < inf} -/
theorem range_JC (c : C2 ι) : c ∈ Set.range (JC W) ↔ Summable (fun k => W.lam k * ‖c k‖ ^ 2) := by
  constructor
  · rintro ⟨b, rfl⟩; exact (form_identity W b).summable
  · intro hs
    have hb : Memℓp (fun k => (sqrt (W.lam k) : ℂ) * c k) 2 := by
      refine memℓp_gen ?_
      simp only [sq_toReal]
      refine hs.congr fun k => ?_
      rw [norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (sqrt_nonneg _), mul_pow,
        sq_sqrt (W.lam_pos k).le]
    refine ⟨⟨_, hb⟩, ?_⟩
    ext k
    change (W.m k : ℂ) * ((sqrt (W.lam k) : ℂ) * c k) = c k
    have : W.m k * sqrt (W.lam k) = 1 := by
      unfold Weights.m; have := sqrt_pos.2 (W.lam_pos k); field_simp
    rw [← mul_assoc, ← Complex.ofReal_mul, this, Complex.ofReal_one, one_mul]

/-- the gradient form, valued in [0, inf] -/
noncomputable def qform (c : C2 ι) : ENNReal := ∑' k, ENNReal.ofReal (W.lam k * ‖c k‖ ^ 2)

/-- closed form: q is lower semicontinuous on l^2 (Kato's criterion for a nonnegative form) -/
theorem form_closed : LowerSemicontinuous (qform W) := by
  refine lowerSemicontinuous_tsum fun k => (ENNReal.continuous_ofReal.comp ?_).lowerSemicontinuous
  have hc : Continuous fun c : C2 ι => c k := by
    refine LipschitzWith.continuous (K := 1) (LipschitzWith.of_dist_le_mul fun a b => ?_)
    rw [dist_eq_norm, dist_eq_norm, NNReal.coe_one, one_mul]
    have := lp.norm_apply_le_norm (by norm_num : (2 : ENNReal) ≠ 0) (a - b) k
    simpa using this
  exact continuous_const.mul (hc.norm.pow 2)

theorem qform_JC (b : C2 ι) : qform W (JC W b) = ENNReal.ofReal (‖b‖ ^ 2) := by
  have h := form_identity W b
  unfold qform
  rw [← ENNReal.ofReal_tsum_of_nonneg (fun k => mul_nonneg (W.lam_pos k).le (sq_nonneg _)) h.summable, h.tsum_eq]

/-- H-R: J J* is the multiplier 1/lam (the inverse of -Laplacian) -/
theorem JJadj_apply (f : C2 ι) (k : ι) : (JC W ∘L adjoint (JC W)) f k = ((1 / W.lam k : ℝ) : ℂ) * f k := by
  rw [comp_apply]; unfold JC; rw [cdiag_adjoint, cdiag_apply, cdiag_apply, ← mul_assoc, ← Complex.ofReal_mul]
  congr 2
  have := lam_m_sq W k
  have h := W.lam_pos k
  field_simp; nlinarith

/-- H-R for a diagonal medium tau: J T^-1 J* is the multiplier 1/(lam tau) (A_H^-1) -/
theorem AHinv_apply (τ : ι → ℝ) {δ M : ℝ} (hδ : 0 < δ) (hδM : δ ≤ M) (hlo : ∀ k, δ ≤ τ k) (hhi : ∀ k, τ k ≤ M)
    (f : C2 ι) (k : ι) :
    (JC W ∘L (↑(cdiagUnit τ hδ hδM hlo hhi)⁻¹ : C2 ι →L[ℂ] C2 ι) ∘L adjoint (JC W)) f k
      = ((1 / (W.lam k * τ k) : ℝ) : ℂ) * f k := by
  rw [comp_apply, comp_apply]; unfold JC; rw [cdiag_adjoint]
  change (W.m k : ℂ) * (((1 / τ k : ℝ) : ℂ) * ((W.m k : ℂ) * f k)) = _
  have hτ := hδ.trans_le (hlo k)
  have key : W.m k * (1 / τ k * W.m k) = 1 / (W.lam k * τ k) := by
    have := lam_m_sq W k; have h := W.lam_pos k; field_simp; nlinarith
  calc (W.m k : ℂ) * (((1 / τ k : ℝ) : ℂ) * ((W.m k : ℂ) * f k))
      = ((W.m k * (1 / τ k * W.m k) : ℝ) : ℂ) * f k := by push_cast; ring
    _ = _ := by rw [key]

/-- H-T for a diagonal medium: delta <= tau <= K^-1 gives 0 <= T, delta <= T <= K^-1 (Loewner) -/
theorem diag_HT (τ : ι → ℝ) {δ K : ℝ} (hδ : 0 < δ) (hδK : δ ≤ K⁻¹) (hlo : ∀ k, δ ≤ τ k) (hhi : ∀ k, τ k ≤ K⁻¹) :
    0 ≤ (cdiagUnit τ hδ hδK hlo hhi : C2 ι →L[ℂ] C2 ι) ∧
    (δ : ℂ) • (1 : C2 ι →L[ℂ] C2 ι) ≤ (cdiagUnit τ hδ hδK hlo hhi : C2 ι →L[ℂ] C2 ι) ∧
    (cdiagUnit τ hδ hδK hlo hhi : C2 ι →L[ℂ] C2 ι) ≤ (K⁻¹ : ℂ) • (1 : C2 ι →L[ℂ] C2 ι) := by
  have habs : ∀ k, |τ k| ≤ K⁻¹ := fun k => by rw [abs_of_pos (hδ.trans_le (hlo k))]; exact hhi k
  have hb := cdiag_le_bounds τ (hδ.le.trans hδK) habs hlo hhi
  refine ⟨cdiag_nonneg τ (hδ.le.trans hδK) habs fun k => (hδ.trans_le (hlo k)).le, hb.1, ?_⟩
  have := hb.2
  rwa [Complex.ofReal_inv] at this

/-- G8b's continuum chain on l^2 with a diagonal medium -/
theorem g8b_chain_diag (τ : ι → ℝ) {δ K c0 : ℝ} (hδ : 0 < δ) (hK : 0 < K) (hδK : δ ≤ K⁻¹)
    (hlo : ∀ k, δ ≤ τ k) (hhi : ∀ k, τ k ≤ K⁻¹) (G : C2 ι →L[ℂ] C2 ι) (hG : (c0 : ℂ) • (1 : C2 ι →L[ℂ] C2 ι) ≤ G) :
    G ≤ JC W ∘L (↑(cdiagUnit τ hδ hδK hlo hhi)⁻¹ : C2 ι →L[ℂ] C2 ι) ∘L adjoint (JC W)
        - (K : ℂ) • (JC W ∘L adjoint (JC W)) + G ∧
    (c0 : ℂ) • (1 : C2 ι →L[ℂ] C2 ι) ≤ JC W ∘L (↑(cdiagUnit τ hδ hδK hlo hhi)⁻¹ : C2 ι →L[ℂ] C2 ι)
        ∘L adjoint (JC W) - (K : ℂ) • (JC W ∘L adjoint (JC W)) + G := by
  obtain ⟨h0, -, h2⟩ := diag_HT τ hδ hδK hlo hhi
  exact DRV1.G8b.H2N5.Cont_chain K c0 hK (JC W) (cdiagUnit τ hδ hδK hlo hhi) h0 h2 G hG

end Weighted

/-- H-R (generic): weak solutions are unique; the solution of <w, b> = <f, J b> is J* f -/
theorem weak_unique {E W' : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
    [NormedAddCommGroup W'] [InnerProductSpace ℂ W'] [CompleteSpace W'] (J : W' →L[ℂ] E) (f : E) :
    ∃! w : W', ∀ b, inner ℂ w b = inner ℂ f (J b) := by
  refine ⟨adjoint J f, fun b => adjoint_inner_left J b f, fun w hw => ?_⟩
  have h : ∀ b, inner ℂ (w - adjoint J f) b = 0 := fun b => by
    rw [inner_sub_left, hw b, adjoint_inner_left, sub_self]
  exact sub_eq_zero.1 (inner_self_eq_zero.1 (h _))

/-! ## The 3-torus -/

/-- non-zero modes (mean-zero fields) -/
abbrev Lam := {m : Fin 3 → ℤ // m ≠ 0}

/-- |m|^2 -/
noncomputable def msq (m : Fin 3 → ℤ) : ℝ := ∑ i, ((m i : ℤ) : ℝ) ^ 2

theorem msq_ge_one (m : Lam) : 1 ≤ msq m.1 := by
  obtain ⟨i, hi⟩ : ∃ i, m.1 i ≠ 0 := by
    by_contra h; push_neg at h; exact m.2 (funext h)
  have h0 : (1 : ℤ) ≤ |m.1 i| := Int.one_le_abs hi
  have h1 : (1 : ℝ) ≤ |((m.1 i : ℤ) : ℝ)| := by exact_mod_cast h0
  have h2 : (1 : ℝ) ≤ ((m.1 i : ℤ) : ℝ) ^ 2 := by
    rw [← sq_abs]; nlinarith
  calc (1 : ℝ) ≤ ((m.1 i : ℤ) : ℝ) ^ 2 := h2
    _ ≤ msq m.1 := Finset.single_le_sum (f := fun j => ((m.1 j : ℤ) : ℝ) ^ 2) (fun j _ => sq_nonneg _)
        (Finset.mem_univ i)

/-- |k_m|^2 on a torus of side l -/
noncomputable def lamT (l : ℝ) (m : Fin 3 → ℤ) : ℝ := (2 * π / l) ^ 2 * msq m

/-- the spectral gap on T^3 -/
theorem k_gap {l : ℝ} (hl : 0 < l) (m : Lam) : (2 * π / l) ^ 2 ≤ lamT l m.1 := by
  unfold lamT
  have := msq_ge_one m
  have h : 0 < (2 * π / l) ^ 2 := by positivity
  nlinarith

/-- the torus weights -/
noncomputable def torusW (l : ℝ) (hl : 0 < l) : Weights Lam where
  lam m := lamT l m.1
  lmin := (2 * π / l) ^ 2
  lmin_pos := by positivity
  lam_ge := k_gap hl

/-- Mathlib's Fourier Hilbert basis identifies L^2(T^3) with l^2(Z^3; C) -/
noncomputable def torusIso := (UnitAddTorus.mFourierBasis (d := Fin 3)).repr

theorem torus_parseval :
    ∀ f, ‖torusIso f‖ = ‖f‖ ∧ ∀ m, torusIso f m = UnitAddTorus.mFourierCoeff f m :=
  fun f => ⟨LinearIsometryEquiv.norm_map _ f, fun m => UnitAddTorus.mFourierBasis_repr f m⟩

/-- N2-T1 H-W on T^3 -/
theorem torus_HW {l : ℝ} (hl : 0 < l) (b : C2 Lam) :
    ‖JC (torusW l hl) b‖ ≤ l / (2 * π) * ‖b‖ ∧ Function.Injective (JC (torusW l hl)) ∧
    HasSum (fun m : Lam => lamT l m.1 * ‖JC (torusW l hl) b m‖ ^ 2) (‖b‖ ^ 2) ∧
    ∀ c : C2 Lam, c ∈ Set.range (JC (torusW l hl)) ↔ Summable (fun m : Lam => lamT l m.1 * ‖c m‖ ^ 2) := by
  refine ⟨?_, JC_injective (torusW l hl), form_identity (torusW l hl) b, range_JC (torusW l hl)⟩
  have h := JC_norm (torusW l hl) b
  have e : 1 / sqrt (torusW l hl).lmin = l / (2 * π) := by
    show 1 / sqrt ((2 * π / l) ^ 2) = _
    rw [sqrt_sq (by positivity), one_div_div]
  rwa [e] at h

/-- N2-T2 closed form on T^3 -/
theorem torus_form_closed {l : ℝ} (hl : 0 < l) :
    LowerSemicontinuous (qform (torusW l hl)) ∧ ∀ b, qform (torusW l hl) (JC (torusW l hl) b) = ENNReal.ofReal (‖b‖ ^ 2) :=
  ⟨form_closed _, qform_JC _⟩

/-- N2-T3 H-R on T^3 -/
theorem torus_HR {l : ℝ} (hl : 0 < l) (f : C2 Lam) :
    (∀ m : Lam, (JC (torusW l hl) ∘L adjoint (JC (torusW l hl))) f m = ((1 / lamT l m.1 : ℝ) : ℂ) * f m) ∧
    ∃! w : C2 Lam, ∀ b, inner ℂ w b = inner ℂ f (JC (torusW l hl) b) :=
  ⟨JJadj_apply _ f, weak_unique _ f⟩

/-- the quadratic form v^T H v -/
noncomputable def quadF (H : Fin 3 → Fin 3 → ℝ) (v : Fin 3 → ℝ) : ℝ := ∑ i, ∑ j, v i * H i j * v j

/-- tau_m = m^T H^-1 m / |m|^2 for a constant inverse medium -/
noncomputable def tauT (H : Fin 3 → Fin 3 → ℝ) (m : Lam) : ℝ := quadF H (fun i => ((m.1 i : ℤ) : ℝ)) / msq m.1

theorem tau_bounds (H : Fin 3 → Fin 3 → ℝ) {δ K : ℝ}
    (hH : ∀ v, δ * ∑ i, v i ^ 2 ≤ quadF H v ∧ quadF H v ≤ K⁻¹ * ∑ i, v i ^ 2) (m : Lam) :
    δ ≤ tauT H m ∧ tauT H m ≤ K⁻¹ := by
  have hp : 0 < msq m.1 := lt_of_lt_of_le one_pos (msq_ge_one m)
  obtain ⟨h1, h2⟩ := hH (fun i => ((m.1 i : ℤ) : ℝ))
  unfold tauT
  exact ⟨(le_div_iff₀ hp).2 h1, (div_le_iff₀ hp).2 h2⟩

/-- N2-T4 H-T on T^3 (constant medium) -/
theorem torus_HT (H : Fin 3 → Fin 3 → ℝ) {δ K : ℝ} (hδ : 0 < δ) (hδK : δ ≤ K⁻¹)
    (hH : ∀ v, δ * ∑ i, v i ^ 2 ≤ quadF H v ∧ quadF H v ≤ K⁻¹ * ∑ i, v i ^ 2) :
    0 ≤ (cdiagUnit (tauT H) hδ hδK (fun m => (tau_bounds H hH m).1) (fun m => (tau_bounds H hH m).2)
      : C2 Lam →L[ℂ] C2 Lam) ∧
    (δ : ℂ) • (1 : C2 Lam →L[ℂ] C2 Lam) ≤ (cdiagUnit (tauT H) hδ hδK (fun m => (tau_bounds H hH m).1)
      (fun m => (tau_bounds H hH m).2) : C2 Lam →L[ℂ] C2 Lam) ∧
    (cdiagUnit (tauT H) hδ hδK (fun m => (tau_bounds H hH m).1) (fun m => (tau_bounds H hH m).2)
      : C2 Lam →L[ℂ] C2 Lam) ≤ (K⁻¹ : ℂ) • (1 : C2 Lam →L[ℂ] C2 Lam) := by
  exact diag_HT (tauT H) hδ hδK _ _

/-- N2-T5 G8b's chain on T^3 -/
theorem g8b_chain_T3 {l : ℝ} (hl : 0 < l) (H : Fin 3 → Fin 3 → ℝ) {δ K c0 : ℝ} (hδ : 0 < δ) (hK : 0 < K)
    (hδK : δ ≤ K⁻¹) (hH : ∀ v, δ * ∑ i, v i ^ 2 ≤ quadF H v ∧ quadF H v ≤ K⁻¹ * ∑ i, v i ^ 2)
    (G : C2 Lam →L[ℂ] C2 Lam) (hG : (c0 : ℂ) • (1 : C2 Lam →L[ℂ] C2 Lam) ≤ G) :
    G ≤ JC (torusW l hl) ∘L (↑(cdiagUnit (tauT H) hδ hδK (fun m => (tau_bounds H hH m).1)
        (fun m => (tau_bounds H hH m).2))⁻¹ : C2 Lam →L[ℂ] C2 Lam) ∘L adjoint (JC (torusW l hl))
        - (K : ℂ) • (JC (torusW l hl) ∘L adjoint (JC (torusW l hl))) + G ∧
    (c0 : ℂ) • (1 : C2 Lam →L[ℂ] C2 Lam) ≤ JC (torusW l hl) ∘L (↑(cdiagUnit (tauT H) hδ hδK
        (fun m => (tau_bounds H hH m).1) (fun m => (tau_bounds H hH m).2))⁻¹ : C2 Lam →L[ℂ] C2 Lam)
        ∘L adjoint (JC (torusW l hl)) - (K : ℂ) • (JC (torusW l hl) ∘L adjoint (JC (torusW l hl))) + G :=
  g8b_chain_diag (torusW l hl) (tauT H) hδ hK hδK _ _ G hG

/-! ## N1: mode-by-mode health, uniform in the wavevector -/

/-- N1-T1 KM1's Minkowski scalar sector on T^3 -/
theorem km1_mode_T3 {l eps r : ℝ} (hl : 0 < l) (he : 0 < eps) (ha : 0 < r * eps) (ha2 : r * eps < 2) (m : Lam)
    (om : ℝ) :
    DRV1.km1M eps (sqrt (lamT l m.1)) om r 2 2
        - DRV1.km1M eps (sqrt (lamT l m.1)) om r 0 2 ^ 2 / DRV1.km1M eps (sqrt (lamT l m.1)) om r 0 0
        - DRV1.km1M eps (sqrt (lamT l m.1)) om r 1 2 ^ 2 / DRV1.km1M eps (sqrt (lamT l m.1)) om r 1 1
      = (8 + 12 * eps) / eps * om ^ 2 - 4 * (2 - r * eps) / (r * eps) * lamT l m.1 ∧
    0 < (8 + 12 * eps) / eps ∧ 0 < 4 * (2 - r * eps) / (r * eps) := by
  have hlam : 0 < lamT l m.1 := lt_of_lt_of_le (by positivity) (k_gap hl m)
  have hk : sqrt (lamT l m.1) ≠ 0 := (sqrt_pos.2 hlam).ne'
  have hr : r ≠ 0 := by rintro rfl; simp at ha
  obtain ⟨hA, hB, -, -⟩ := DRV1.scalar_healthy eps (r * eps) he ha ha2
  refine ⟨?_, hA, hB⟩
  rw [DRV1.reduced_scalar eps _ om r hk he.ne' hr, sq_sqrt hlam.le]

/-- N1-T2 the reduced forms on T^3: kinetic positive definite, gradient coercive with the gap -/
theorem km1_forms_T3 {l eps r : ℝ} (hl : 0 < l) (he : 0 < eps) (ha : 0 < r * eps) (ha2 : r * eps < 2)
    (b c : C2 Lam) (hc : c ≠ 0) :
    0 < (8 + 12 * eps) / eps * ‖c‖ ^ 2 ∧
    HasSum (fun m : Lam => 4 * (2 - r * eps) / (r * eps) * (lamT l m.1 * ‖JC (torusW l hl) b m‖ ^ 2))
      (4 * (2 - r * eps) / (r * eps) * ‖b‖ ^ 2) ∧
    4 * (2 - r * eps) / (r * eps) * ((2 * π / l) ^ 2 * ‖JC (torusW l hl) b‖ ^ 2)
      ≤ 4 * (2 - r * eps) / (r * eps) * ‖b‖ ^ 2 := by
  obtain ⟨hA, hB, -, -⟩ := DRV1.scalar_healthy eps (r * eps) he ha ha2
  have hc' : 0 < ‖c‖ := norm_pos_iff.2 hc
  refine ⟨by positivity, (form_identity (torusW l hl) b).mul_left _, ?_⟩
  exact mul_le_mul_of_nonneg_left (JC_poincare_sq (torusW l hl) b) hB.le

/-- N1-T3 HLT1's uniform host, mode by mode: chi bounded below uniformly, c^2 >= 0 -/
theorem host_mode_T3 {q qmin G K mu2 rho : ℝ} (hq : qmin ≤ q) (hqm : 0 < qmin) (hG : 0 ≤ G) (hK : 0 < K)
    (hm : 0 ≤ mu2) (hr : 0 ≤ rho) :
    0 < qmin / (1 + G * qmin) ∧ qmin / (1 + G * qmin) ≤ q / (1 + G * q) + mu2 / K ∧
    0 ≤ rho * G * K / (K + G * mu2) := by
  have h1 : 0 < 1 + G * qmin := by nlinarith [mul_nonneg hG hqm.le]
  have h2 : 0 < 1 + G * q := by nlinarith [mul_nonneg hG (hqm.le.trans hq)]
  refine ⟨div_pos hqm h1, ?_, ?_⟩
  · have : qmin / (1 + G * qmin) ≤ q / (1 + G * q) := by
      rw [div_le_div_iff₀ h1 h2]; nlinarith
    have : 0 ≤ mu2 / K := div_nonneg hm hK.le
    linarith
  · apply div_nonneg (mul_nonneg (mul_nonneg hr hG) hK.le)
    nlinarith [mul_nonneg hG hm]

/-! ## N3: beyond T^3 -/

section Abstract

variable {E W Y : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
  [NormedAddCommGroup W] [InnerProductSpace ℂ W] [CompleteSpace W]
  [NormedAddCommGroup Y] [InnerProductSpace ℂ Y] [CompleteSpace Y]

theorem adj_isometry (Gr : W →ₗᵢ[ℂ] Y) :
    adjoint Gr.toContinuousLinearMap ∘L Gr.toContinuousLinearMap = 1 := by
  ext1 w
  refine ext_inner_right ℂ fun v => ?_
  rw [comp_apply, adjoint_inner_left, LinearIsometry.coe_toContinuousLinearMap, LinearIsometry.inner_map_map]
  rfl

theorem conj_lower (Gr : W →ₗᵢ[ℂ] Y) (M : Y →L[ℂ] Y) (c : ℂ) (h : c • (1 : Y →L[ℂ] Y) ≤ M) :
    c • (1 : W →L[ℂ] W) ≤ adjoint Gr.toContinuousLinearMap ∘L M ∘L Gr.toContinuousLinearMap := by
  rw [ContinuousLinearMap.le_def] at h ⊢
  have hc := h.adjoint_conj Gr.toContinuousLinearMap
  have h1 := adj_isometry Gr
  have e : adjoint Gr.toContinuousLinearMap ∘L (M - c • 1) ∘L Gr.toContinuousLinearMap
      = adjoint Gr.toContinuousLinearMap ∘L M ∘L Gr.toContinuousLinearMap - c • 1 := by
    ext1 x
    have hx := congrArg (fun T => T x) h1
    simp only [comp_apply, ContinuousLinearMap.one_apply] at hx
    simp only [comp_apply, sub_apply, smul_apply, ContinuousLinearMap.one_apply, map_sub, map_smul, hx]
  rwa [e] at hc

theorem conj_upper (Gr : W →ₗᵢ[ℂ] Y) (M : Y →L[ℂ] Y) (c : ℂ) (h : M ≤ c • (1 : Y →L[ℂ] Y)) :
    adjoint Gr.toContinuousLinearMap ∘L M ∘L Gr.toContinuousLinearMap ≤ c • (1 : W →L[ℂ] W) := by
  rw [ContinuousLinearMap.le_def] at h ⊢
  have hc := h.adjoint_conj Gr.toContinuousLinearMap
  have h1 := adj_isometry Gr
  have e : adjoint Gr.toContinuousLinearMap ∘L (c • 1 - M) ∘L Gr.toContinuousLinearMap
      = c • 1 - adjoint Gr.toContinuousLinearMap ∘L M ∘L Gr.toContinuousLinearMap := by
    ext1 x
    have hx := congrArg (fun T => T x) h1
    simp only [comp_apply, ContinuousLinearMap.one_apply] at hx
    simp only [comp_apply, sub_apply, smul_apply, ContinuousLinearMap.one_apply, map_sub, map_smul, hx]
  rwa [e] at hc

/-- delta 1 <= T with delta > 0 makes T a unit (C*-algebra of operators) -/
theorem isUnit_of_lower {T : W →L[ℂ] W} {δ : ℝ} (hδ : 0 < δ) (h : (δ : ℂ) • (1 : W →L[ℂ] W) ≤ T) : IsUnit T := by
  have hδ' : (δ : ℂ) ≠ 0 := by exact_mod_cast hδ.ne'
  let U : (W →L[ℂ] W)ˣ :=
    ⟨(δ : ℂ) • (1 : W →L[ℂ] W), (δ : ℂ)⁻¹ • (1 : W →L[ℂ] W),
      by rw [smul_mul_smul_comm, mul_inv_cancel₀ hδ', one_mul, one_smul],
      by rw [smul_mul_smul_comm, inv_mul_cancel₀ hδ', one_mul, one_smul]⟩
  have h0 : (0 : W →L[ℂ] W) ≤ (U : W →L[ℂ] W) := by
    show 0 ≤ (δ : ℂ) • (1 : W →L[ℂ] W)
    rw [ContinuousLinearMap.le_def, sub_zero]
    exact isPositive_one.smul_of_nonneg (Complex.zero_le_real.2 hδ.le)
  exact (IsStrictlyPositive.of_le (Units.isStrictlyPositive_of_le h0) h).isUnit

/-- N3-T1: H-T reduced to an operator bound on the medium; G8b's chain follows -/
theorem chain_of_isometry (Gr : W →ₗᵢ[ℂ] Y) (J : W →L[ℂ] E) (M : Y →L[ℂ] Y) {δ K c0 : ℝ} (hδ : 0 < δ)
    (hK : 0 < K) (hlo : (δ : ℂ) • (1 : Y →L[ℂ] Y) ≤ M) (hhi : M ≤ (K⁻¹ : ℂ) • (1 : Y →L[ℂ] Y))
    (G : E →L[ℂ] E) (hG : (c0 : ℂ) • (1 : E →L[ℂ] E) ≤ G) :
    ∃ T : (W →L[ℂ] W)ˣ, (T : W →L[ℂ] W) = adjoint Gr.toContinuousLinearMap ∘L M ∘L Gr.toContinuousLinearMap ∧
      (δ : ℂ) • (1 : W →L[ℂ] W) ≤ (T : W →L[ℂ] W) ∧ (T : W →L[ℂ] W) ≤ (K⁻¹ : ℂ) • (1 : W →L[ℂ] W) ∧
      G ≤ J ∘L (↑T⁻¹ : W →L[ℂ] W) ∘L adjoint J - (K : ℂ) • (J ∘L adjoint J) + G ∧
      (c0 : ℂ) • (1 : E →L[ℂ] E) ≤ J ∘L (↑T⁻¹ : W →L[ℂ] W) ∘L adjoint J - (K : ℂ) • (J ∘L adjoint J) + G := by
  have hl := conj_lower Gr M _ hlo
  have hu := conj_upper Gr M _ hhi
  obtain ⟨T, hT⟩ := isUnit_of_lower hδ hl
  have h0 : 0 ≤ (T : W →L[ℂ] W) := by
    rw [hT]; refine le_trans ?_ hl
    rw [ContinuousLinearMap.le_def, sub_zero]
    exact isPositive_one.smul_of_nonneg (Complex.zero_le_real.2 hδ.le)
  rw [← hT] at hl hu
  exact ⟨T, hT, hl, hu, DRV1.G8b.H2N5.Cont_chain K c0 hK J T h0 hu G hG⟩

end Abstract

open MeasureTheory in
/-- N3-T2 (a `Prop`, NOT an axiom): the H^1_D form domain of Omega with the Poincare-Friedrichs inequality (Necas
1967, ch. 1): a Hilbert space W, an isometric gradient into L^2(Omega; C^3), and a bounded injective J into
L^2(Omega; C) with ||J w|| <= C_P ||Grad w||, Grad being the weak gradient of J w against interior test functions. -/
def FormDomain (Ω : Set (Fin 3 → ℝ)) (CP : ℝ) : Prop :=
  ∃ (W : Type) (_ : NormedAddCommGroup W) (_ : InnerProductSpace ℂ W) (_ : CompleteSpace W)
    (Gr : W →ₗᵢ[ℂ] Lp (EuclideanSpace ℂ (Fin 3)) 2 (volume.restrict Ω))
    (J : W →L[ℂ] Lp ℂ 2 (volume.restrict Ω)),
    Function.Injective J ∧ (∀ w, ‖J w‖ ≤ CP * ‖Gr w‖) ∧
    ∀ w (φ : (Fin 3 → ℝ) → ℂ), ContDiff ℝ 1 φ → HasCompactSupport φ → tsupport φ ⊆ Ω → ∀ j : Fin 3,
      ∫ x in Ω, (J w : (Fin 3 → ℝ) → ℂ) x * fderiv ℝ φ x (Pi.single j 1)
        = -∫ x in Ω, (Gr w : (Fin 3 → ℝ) → EuclideanSpace ℂ (Fin 3)) x j * φ x

open MeasureTheory in
/-- N3-T3: G8b's chain on Omega, modulo `FormDomain` and the operator bound on the medium -/
theorem chain_modulo_formDomain {Ω : Set (Fin 3 → ℝ)} {CP : ℝ} (hFD : FormDomain Ω CP)
    (M : Lp (EuclideanSpace ℂ (Fin 3)) 2 (volume.restrict Ω) →L[ℂ] Lp (EuclideanSpace ℂ (Fin 3)) 2 (volume.restrict Ω))
    {δ K c0 : ℝ} (hδ : 0 < δ) (hK : 0 < K) (hlo : (δ : ℂ) • 1 ≤ M) (hhi : M ≤ (K⁻¹ : ℂ) • 1)
    (G : Lp ℂ 2 (volume.restrict Ω) →L[ℂ] Lp ℂ 2 (volume.restrict Ω)) (hG : (c0 : ℂ) • 1 ≤ G) :
    ∃ (W : Type) (_ : NormedAddCommGroup W) (_ : InnerProductSpace ℂ W) (_ : CompleteSpace W)
      (J : W →L[ℂ] Lp ℂ 2 (volume.restrict Ω)) (T : (W →L[ℂ] W)ˣ),
      Function.Injective J ∧ (δ : ℂ) • (1 : W →L[ℂ] W) ≤ (T : W →L[ℂ] W) ∧
      (T : W →L[ℂ] W) ≤ (K⁻¹ : ℂ) • (1 : W →L[ℂ] W) ∧
      G ≤ J ∘L (↑T⁻¹ : W →L[ℂ] W) ∘L adjoint J - (K : ℂ) • (J ∘L adjoint J) + G ∧
      (c0 : ℂ) • 1 ≤ J ∘L (↑T⁻¹ : W →L[ℂ] W) ∘L adjoint J - (K : ℂ) • (J ∘L adjoint J) + G := by
  obtain ⟨W, i1, i2, i3, Gr, J, hJ, -, -⟩ := hFD
  obtain ⟨T, -, h1, h2, h3, h4⟩ := chain_of_isometry Gr J M hδ hK hlo hhi G hG
  exact ⟨W, i1, i2, i3, J, T, hJ, h1, h2, h3, h4⟩

end SOB1.Torus
