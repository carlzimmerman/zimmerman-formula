import SOB1.Flux

/-!
# SOB1.DQ — A2 stage R2: difference quotients of H^1_0(Q) functions

* `dq_smooth`: for S in C^1 and K with every segment x + [0,1] h e_l (x in K) inside Q,
  int_K (S(x + h e_l) - S(x))^2 <= h^2 int_Q (d_l S)^2 (FTC + Cauchy-Schwarz on [0,1] + Fubini).
* `dq_bound` (DQ_C1): the same for every b in V, int_K (u(x + h e_l) - u(x))^2 <= h^2 ||Grad b||^2, with
  u the zero extension of U b (sine truncations + a limit).
-/

open MeasureTheory Real Set Filter Topology

namespace SOB1

namespace Box

variable {n : ℕ} (B : Box n)

/-- the unit vector e_l -/
noncomputable def eu (l : Fin (n + 1)) : Pt n := Pi.single l 1

theorem line_hasDeriv {S : Pt n → ℝ} (hS : ContDiff ℝ 1 S) (x : Pt n) (h : ℝ) (l : Fin (n + 1)) (t : ℝ) :
    HasDerivAt (fun t => S (x + (t * h) • eu l)) (h * ELV1.D3.pdi S l (x + (t * h) • eu l)) t := by
  have hl : HasDerivAt (fun t : ℝ => x + (t * h) • eu l) ((1 * h) • eu l) t :=
    (((hasDerivAt_id t).mul_const h).smul_const (eu l)).const_add x
  have hd := ((hS.differentiable (by norm_num)) (x + (t * h) • eu l)).hasFDerivAt
  refine (hd.comp_hasDerivAt t hl).congr_deriv ?_
  rw [one_mul, map_smul, smul_eq_mul]; rfl

theorem sq_integral_le {f : ℝ → ℝ} (hf : Continuous f) : (∫ t in (0:ℝ)..1, f t) ^ 2 ≤ ∫ t in (0:ℝ)..1, f t ^ 2 := by
  set m := ∫ t in (0:ℝ)..1, f t
  have h0 : 0 ≤ ∫ t in (0:ℝ)..1, (f t - m) ^ 2 :=
    intervalIntegral.integral_nonneg (by norm_num) fun t _ => sq_nonneg _
  have e : ∫ t in (0:ℝ)..1, (f t - m) ^ 2 = (∫ t in (0:ℝ)..1, f t ^ 2) - m ^ 2 := by
    have h1 : ∀ t, (f t - m) ^ 2 = f t ^ 2 - 2 * m * f t + m ^ 2 := fun t => by ring
    simp_rw [h1]
    rw [intervalIntegral.integral_add, intervalIntegral.integral_sub, intervalIntegral.integral_const_mul]
    · simp [m]; ring
    · exact (hf.pow 2).intervalIntegrable _ _
    · exact (continuous_const.mul hf).intervalIntegrable _ _
    · exact ((hf.pow 2).sub (continuous_const.mul hf)).intervalIntegrable _ _
    · exact continuous_const.intervalIntegrable _ _
  linarith

theorem Q_volume_lt_top : volume B.Q < ⊤ :=
  lt_of_le_of_lt (measure_mono B.Q_sub) B.Qc_compact.measure_lt_top

theorem integrableOn_Q {g : Pt n → ℝ} (hg : Continuous g) : IntegrableOn g B.Q :=
  (hg.continuousOn.integrableOn_compact B.Qc_compact).mono_set B.Q_sub

/-- int_K G(x + c) <= int_Q G for G >= 0 continuous when K + c lies in Q -/
theorem setIntegral_shift_le {G : Pt n → ℝ} (hG : Continuous G) (hG0 : ∀ x, 0 ≤ G x) {K : Set (Pt n)}
    (hK : MeasurableSet K) (c : Pt n) (hKc : ∀ x ∈ K, x + c ∈ B.Q) :
    ∫ x in K, G (x + c) ≤ ∫ x in B.Q, G x := by
  have hint : Integrable (B.Q.indicator G) := (B.integrableOn_Q hG).integrable_indicator B.Q_meas
  rw [← integral_indicator B.Q_meas, ← integral_add_right_eq_self (B.Q.indicator G) c]
  calc ∫ x in K, G (x + c) = ∫ x in K, B.Q.indicator G (x + c) := by
        refine setIntegral_congr_fun hK fun x hx => ?_
        simp [indicator_of_mem (hKc x hx)]
    _ ≤ ∫ x, B.Q.indicator G (x + c) :=
        setIntegral_le_integral (hint.comp_add_right c)
          (Eventually.of_forall fun x => indicator_nonneg (fun y _ => hG0 y) _)

theorem bounded_on_Qc {g : Pt n → ℝ} (hg : Continuous g) : ∃ M, ∀ x ∈ B.Qc, |g x| ≤ M := by
  obtain ⟨M, hM⟩ := B.Qc_compact.exists_bound_of_continuousOn hg.continuousOn
  exact ⟨M, fun x hx => by simpa [Real.norm_eq_abs] using hM x hx⟩

/-- the smooth difference-quotient bound -/
theorem dq_smooth {S : Pt n → ℝ} (hS : ContDiff ℝ 1 S) (l : Fin (n + 1)) (h : ℝ) {K : Set (Pt n)}
    (hK : MeasurableSet K) (hseg : ∀ x ∈ K, ∀ t ∈ Icc (0:ℝ) 1, x + (t * h) • eu l ∈ B.Q) :
    ∫ x in K, (S (x + h • eu l) - S x) ^ 2 ≤ h ^ 2 * ∫ x in B.Q, ELV1.D3.pdi S l x ^ 2 := by
  have hd : Continuous (ELV1.D3.pdi S l) := pdi_continuous hS l
  set G : Pt n → ℝ := fun y => ELV1.D3.pdi S l y ^ 2
  have hGc : Continuous G := hd.pow 2
  set F : Pt n → ℝ → ℝ := fun x t => G (x + (t * h) • eu l)
  have hFc : Continuous (Function.uncurry F) :=
    hGc.comp (continuous_fst.add ((continuous_snd.mul continuous_const).smul continuous_const))
  have hKQ : K ⊆ B.Q := fun x hx => by simpa using hseg x hx 0 (by simp)
  have hKfin : volume K < ⊤ := lt_of_le_of_lt (measure_mono hKQ) B.Q_volume_lt_top
  obtain ⟨M, hM⟩ := B.bounded_on_Qc hGc
  -- integrability on K x Ioc 0 1
  have hFint : Integrable (Function.uncurry F) ((volume.restrict K).prod (volume.restrict (Ioc (0:ℝ) 1))) := by
    rw [Measure.prod_restrict, ← Measure.volume_eq_prod]
    refine Measure.integrableOn_of_bounded ?_ hFc.aestronglyMeasurable (M := M) ?_
    · rw [Measure.volume_eq_prod, Measure.prod_prod]
      exact ENNReal.mul_ne_top hKfin.ne (by simp)
    · rw [Measure.volume_eq_prod]
      refine (ae_restrict_iff' (hK.prod measurableSet_Ioc)).2 (Eventually.of_forall fun p hp => ?_)
      rw [Real.norm_eq_abs]
      exact hM _ (B.Q_sub (hseg p.1 hp.1 p.2 (Ioc_subset_Icc_self hp.2)))
  -- pointwise bound
  have hpt : ∀ x ∈ K, (S (x + h • eu l) - S x) ^ 2 ≤ h ^ 2 * ∫ t in Ioc (0:ℝ) 1, F x t := by
    intro x _
    have hftc : ∫ t in (0:ℝ)..1, h * ELV1.D3.pdi S l (x + (t * h) • eu l) = S (x + h • eu l) - S x := by
      rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun t _ => line_hasDeriv hS x h l t)]
      · simp
      · exact (continuous_const.mul (hd.comp (continuous_const.add
          ((continuous_id.mul continuous_const).smul continuous_const)))).intervalIntegrable _ _
    rw [← hftc]
    have hcs := sq_integral_le (f := fun t => h * ELV1.D3.pdi S l (x + (t * h) • eu l))
      (continuous_const.mul (hd.comp (continuous_const.add
          ((continuous_id.mul continuous_const).smul continuous_const))))
    refine hcs.trans (le_of_eq ?_)
    rw [intervalIntegral.integral_of_le (by norm_num), ← integral_const_mul]
    refine setIntegral_congr_fun measurableSet_Ioc fun t _ => ?_
    simp only [F, G]; ring
  have hL : IntegrableOn (fun x => (S (x + h • eu l) - S x) ^ 2) K := by
    obtain ⟨M2, hM2⟩ := B.bounded_on_Qc
      (((hS.continuous.comp (continuous_id.add continuous_const)).sub hS.continuous).pow 2)
    refine Measure.integrableOn_of_bounded hKfin.ne
      ((((hS.continuous.comp (continuous_id.add continuous_const)).sub hS.continuous).pow 2).aestronglyMeasurable)
      (M := M2) ((ae_restrict_iff' hK).2 (Eventually.of_forall fun x hx => ?_))
    rw [Real.norm_eq_abs]; exact hM2 x (B.Q_sub (hKQ hx))
  have hR : IntegrableOn (fun x => ∫ t in Ioc (0:ℝ) 1, F x t) K := hFint.integral_prod_left
  calc ∫ x in K, (S (x + h • eu l) - S x) ^ 2 ≤ ∫ x in K, h ^ 2 * ∫ t in Ioc (0:ℝ) 1, F x t :=
        setIntegral_mono_on hL (hR.const_mul _) hK hpt
    _ = h ^ 2 * ∫ t in Ioc (0:ℝ) 1, ∫ x in K, F x t := by
        rw [integral_const_mul, integral_integral_swap hFint]
    _ ≤ h ^ 2 * ∫ t in Ioc (0:ℝ) 1, ∫ x in B.Q, G x := by
        refine mul_le_mul_of_nonneg_left ?_ (sq_nonneg h)
        refine setIntegral_mono_on hFint.integral_prod_right (integrableOn_const (by simp) (by simp))
          measurableSet_Ioc fun t ht => ?_
        exact B.setIntegral_shift_le hGc (fun y => sq_nonneg _) hK _
          fun x hx => hseg x hx t (Ioc_subset_Icc_self ht)
    _ = h ^ 2 * ∫ x in B.Q, ELV1.D3.pdi S l x ^ 2 := by
        simp [G]

/-! ## Smooth representatives of finite sine sums -/

/-- U b and Grad b have a C^1 representative S and its gradient -/
def SmoothRep (b : V n) : Prop :=
  ∃ S : Pt n → ℝ, ContDiff ℝ 1 S ∧ (B.U b : Pt n → ℝ) =ᵐ[B.μ] S ∧
    (B.Grad b : Pt n → Vec n) =ᵐ[B.μ] gradVec S

theorem pdi_add {S T : Pt n → ℝ} (hS : Differentiable ℝ S) (hT : Differentiable ℝ T) (i : Fin (n + 1)) (x : Pt n) :
    ELV1.D3.pdi (fun y => S y + T y) i x = ELV1.D3.pdi S i x + ELV1.D3.pdi T i x := by
  unfold ELV1.D3.pdi
  have h : HasFDerivAt (fun y => S y + T y) (fderiv ℝ S x + fderiv ℝ T x) x :=
    (hS x).hasFDerivAt.add (hT x).hasFDerivAt
  rw [h.fderiv]; rfl

theorem gradVec_add {S T : Pt n → ℝ} (hS : Differentiable ℝ S) (hT : Differentiable ℝ T) (x : Pt n) :
    gradVec (fun y => S y + T y) x = gradVec S x + gradVec T x := by
  unfold gradVec
  ext i
  simp [pdi_add hS hT]

theorem gradVec_const_mul {S : Pt n → ℝ} (hS : Differentiable ℝ S) (c : ℝ) (x : Pt n) :
    gradVec (fun y => c * S y) x = c • gradVec S x := by
  unfold gradVec
  ext i
  simp [pdi_const_mul (hS x)]

theorem U_single (k : Mode n) (c : ℝ) : B.U (lp.single 2 k c) = (c / sqrt (B.lam k)) • B.phiL k := by
  have h := B.U_hasSum (lp.single 2 k c : V n)
  have h2 : HasSum (fun j => ((lp.single 2 k c : V n) j / sqrt (B.lam j)) • B.phiL j) ((c / sqrt (B.lam k)) • B.phiL k) := by
    convert hasSum_single (f := fun j => ((lp.single 2 k c : V n) j / sqrt (B.lam j)) • B.phiL j) k (fun j hj => by simp [lp.single_apply, Pi.single_apply, hj]) using 1
    simp [lp.single_apply]
  exact h.unique h2

theorem Grad_single (k : Mode n) (c : ℝ) : B.Grad (lp.single 2 k c) = c • B.gradL k := by
  have h := B.Grad_hasSum (lp.single 2 k c : V n)
  have h2 : HasSum (fun j => (lp.single 2 k c : V n) j • B.gradL j) (c • B.gradL k) := by
    convert hasSum_single (f := fun j => (lp.single 2 k c : V n) j • B.gradL j) k (fun j hj => by simp [lp.single_apply, Pi.single_apply, hj]) using 1
    simp [lp.single_apply]
  exact h.unique h2

theorem smoothRep_single (k : Mode n) (c : ℝ) : B.SmoothRep (lp.single 2 k c) := by
  refine ⟨fun x => c / sqrt (B.lam k) * B.phi k x,
    contDiff_const.mul ((B.phi_contDiff k).of_le (by norm_num)), ?_, ?_⟩
  · rw [B.U_single]
    filter_upwards [Lp.coeFn_smul (c / sqrt (B.lam k)) (B.phiL k),
      MemLp.coeFn_toLp (B.memLp_of_continuous (B.phi_continuous k) 2)] with x h1 h2
    rw [h1, Pi.smul_apply, smul_eq_mul]
    unfold phiL at *
    rw [h2]
  · rw [B.Grad_single]
    filter_upwards [Lp.coeFn_smul c (B.gradL k),
      MemLp.coeFn_toLp (B.memLp_of_continuous (B.evec_continuous k) 2)] with x h1 h2
    rw [h1, Pi.smul_apply]
    unfold gradL at *
    rw [h2, gradVec_const_mul (((B.phi_contDiff k).differentiable (by norm_num))) _ x]
    unfold gradVec evec
    ext i
    simp [B.pdi_phi]
    ring

theorem smoothRep_zero : B.SmoothRep 0 :=
  ⟨fun _ => 0, contDiff_const, by rw [map_zero]; exact Lp.coeFn_zero _ _ _, by
    rw [map_zero]
    filter_upwards [Lp.coeFn_zero (Vec n) 2 B.μ] with x hx
    rw [hx]
    unfold gradVec ELV1.D3.pdi
    ext i; simp⟩

theorem smoothRep_add {b c : V n} (hb : B.SmoothRep b) (hc : B.SmoothRep c) : B.SmoothRep (b + c) := by
  obtain ⟨S, hS, hU, hG⟩ := hb
  obtain ⟨T, hT, hU', hG'⟩ := hc
  refine ⟨fun x => S x + T x, hS.add hT, ?_, ?_⟩
  · rw [map_add]
    filter_upwards [Lp.coeFn_add (B.U b) (B.U c), hU, hU'] with x h1 h2 h3
    rw [h1, Pi.add_apply, h2, h3]
  · rw [map_add]
    filter_upwards [Lp.coeFn_add (B.Grad b) (B.Grad c), hG, hG'] with x h1 h2 h3
    rw [h1, Pi.add_apply, h2, h3, gradVec_add (hS.differentiable (by norm_num)) (hT.differentiable (by norm_num))]

theorem smoothRep_sum (b : V n) (F : Finset (Mode n)) :
    B.SmoothRep (∑ k ∈ F, lp.single 2 k (b k)) := by
  classical
  induction F using Finset.induction_on with
  | empty => simpa using B.smoothRep_zero
  | insert k F hk ih =>
    rw [Finset.sum_insert hk]
    exact B.smoothRep_add (B.smoothRep_single k _) ih

theorem trunc_norm_le (b : V n) (F : Finset (Mode n)) : ‖∑ k ∈ F, lp.single 2 k (b k)‖ ≤ ‖b‖ := by
  have hp : (0:ℝ) < (2 : ENNReal).toReal := by norm_num
  have h1 := lp.norm_sum_single hp (fun k => b k) F
  have h2 := lp.hasSum_norm hp b
  have h3 : ∑ k ∈ F, ‖b k‖ ^ (2 : ENNReal).toReal ≤ ‖b‖ ^ (2 : ENNReal).toReal := by
    rw [← h2.tsum_eq]
    exact h2.summable.sum_le_tsum F fun k _ => by positivity
  rw [← h1] at h3
  exact (Real.rpow_le_rpow_iff (norm_nonneg _) (norm_nonneg _) hp).1 h3

/-! ## Zero extension and the difference-quotient bound on V -/

/-- the zero extension of an element of L^2(Q) -/
noncomputable def ze (f : B.L2Q) : Pt n → ℝ := B.Q.indicator (f : Pt n → ℝ)

theorem ze_memLp (f : B.L2Q) : MemLp (B.ze f) 2 volume :=
  (memLp_indicator_iff_restrict B.Q_meas).2 (Lp.memLp f)

theorem indicator_ae {f g : Pt n → ℝ} (h : f =ᵐ[B.μ] g) : B.Q.indicator f =ᵐ[volume] B.Q.indicator g := by
  have h' := (ae_restrict_iff' B.Q_meas).1 h
  filter_upwards [h'] with x hx
  by_cases hq : x ∈ B.Q
  · simp [indicator_of_mem hq, hx hq]
  · simp [indicator_of_notMem hq]

theorem integral_ze_sq (f : B.L2Q) : ∫ x, B.ze f x ^ 2 = ‖f‖ ^ 2 := by
  rw [← real_inner_self_eq_norm_sq, L2.inner_def]
  unfold ze
  have e : (fun x => B.Q.indicator (f : Pt n → ℝ) x ^ 2) = B.Q.indicator (fun x => (f : Pt n → ℝ) x ^ 2) := by
    funext x; by_cases hq : x ∈ B.Q <;> simp [hq]
  rw [e, integral_indicator B.Q_meas]
  unfold μ
  refine integral_congr_ae (Eventually.of_forall fun x => ?_)
  simp [inner_real, sq]

theorem integrable_sq_shift {f : Pt n → ℝ} (hf : MemLp f 2 volume) (c : Pt n) :
    Integrable (fun x => (f (x + c) - f x) ^ 2) :=
  ((hf.comp_measurePreserving (measurePreserving_add_right volume c)).sub hf).integrable_sq

theorem memLp_ind_cont {S : Pt n → ℝ} (hS : Continuous S) : MemLp (B.Q.indicator S) 2 volume := by
  refine (memLp_indicator_iff_restrict B.Q_meas).2 (show MemLp S 2 B.μ from ?_)
  obtain ⟨M, hM⟩ := B.bounded_on_Qc hS
  refine MemLp.of_bound hS.aestronglyMeasurable M ((ae_restrict_iff' B.Q_meas).2 (Eventually.of_forall
    fun x hx => ?_))
  rw [Real.norm_eq_abs]; exact hM x (B.Q_sub hx)

theorem add_sq_le (a b δ : ℝ) (hδ : 0 < δ) : (a + b) ^ 2 ≤ (1 + δ) * a ^ 2 + (1 + 1 / δ) * b ^ 2 := by
  have h : 2 * a * b ≤ δ * a ^ 2 + b ^ 2 / δ := by
    rw [← sub_nonneg]
    have : δ * a ^ 2 + b ^ 2 / δ - 2 * a * b = (δ * a - b) ^ 2 / δ := by field_simp; ring
    rw [this]; positivity
  have e : (1 + 1 / δ) * b ^ 2 = b ^ 2 + b ^ 2 / δ := by field_simp
  rw [e]; nlinarith [h]

/-- DQ_C1: the difference-quotient bound for every element of V -/
theorem dq_bound (b : V n) (l : Fin (n + 1)) (h : ℝ) {K : Set (Pt n)} (hK : MeasurableSet K)
    (hseg : ∀ x ∈ K, ∀ t ∈ Icc (0:ℝ) 1, x + (t * h) • eu l ∈ B.Q) :
    ∫ x in K, (B.ze (B.U b) (x + h • eu l) - B.ze (B.U b) x) ^ 2 ≤ h ^ 2 * ‖B.Grad b‖ ^ 2 := by
  set u := B.ze (B.U b)
  have hu : MemLp u 2 volume := B.ze_memLp _
  have hKQ : ∀ x ∈ K, x ∈ B.Q := fun x hx => by simpa using hseg x hx 0 (by simp)
  have hKh : ∀ x ∈ K, x + h • eu l ∈ B.Q := fun x hx => by simpa using hseg x hx 1 (by simp)
  refine le_of_forall_pos_lt_add fun ε hε => ?_
  set A := h ^ 2 * ‖B.Grad b‖ ^ 2
  have hA : 0 ≤ A := by positivity
  set δ := ε / (2 * (A + 1))
  have hδ : 0 < δ := by positivity
  set C := (1 + 1 / δ) * (4 * B.lmin⁻¹)
  have hC : 0 ≤ C := by have := B.lmin_pos; positivity
  obtain ⟨F, hF⟩ : ∃ F : Finset (Mode n), C * ‖b - ∑ k ∈ F, (lp.single 2 k (b k) : V n)‖ ^ 2 < ε / 2 := by
    have hconv : Tendsto (fun F : Finset (Mode n) => ∑ k ∈ F, (lp.single 2 k (b k) : V n)) atTop (𝓝 b) :=
      lp.hasSum_single (p := 2) (E := fun _ : Mode n => ℝ) (by norm_num) b
    have h1 : Tendsto (fun F : Finset (Mode n) => ‖b - ∑ k ∈ F, (lp.single 2 k (b k) : V n)‖) atTop (𝓝 0) := by
      have := (tendsto_iff_norm_sub_tendsto_zero.1 hconv)
      simpa [norm_sub_rev] using this
    have h2 := (h1.pow 2).const_mul C
    simp only [ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, mul_zero] at h2
    exact (h2.eventually (gt_mem_nhds (by positivity))).exists
  obtain ⟨S, hS, hUS, hGS⟩ := B.smoothRep_sum b F
  set bF : V n := ∑ k ∈ F, (lp.single 2 k (b k) : V n)
  -- the smooth part
  have hsm : ∫ x in K, (S (x + h • eu l) - S x) ^ 2 ≤ A := by
    refine (B.dq_smooth hS l h hK hseg).trans (mul_le_mul_of_nonneg_left ?_ (sq_nonneg h))
    have hgc : Continuous fun x => ‖gradVec S x‖ ^ 2 := (gradVec_continuous hS).norm.pow 2
    calc ∫ x in B.Q, ELV1.D3.pdi S l x ^ 2 ≤ ∫ x in B.Q, ‖gradVec S x‖ ^ 2 := by
          refine setIntegral_mono_on (B.integrableOn_Q ((pdi_continuous hS l).pow 2))
            (B.integrableOn_Q hgc) B.Q_meas fun x _ => ?_
          rw [EuclideanSpace.norm_sq_eq]
          have : ELV1.D3.pdi S l x ^ 2 = ‖(gradVec S x) l‖ ^ 2 := by simp [gradVec]
          rw [this]
          exact Finset.single_le_sum (f := fun i => ‖(gradVec S x) i‖ ^ 2) (fun _ _ => by positivity)
            (Finset.mem_univ l)
      _ = ‖B.Grad bF‖ ^ 2 := by
          rw [B.norm_sq_eq_integral]
          show ∫ x, ‖gradVec S x‖ ^ 2 ∂B.μ = _
          refine integral_congr_ae ?_
          filter_upwards [hGS] with x hx
          rw [hx]
      _ ≤ ‖B.Grad b‖ ^ 2 := by
          rw [B.Grad_norm, B.Grad_norm]
          exact pow_le_pow_left₀ (norm_nonneg _) (trunc_norm_le b F) 2
  -- the error part
  set g : Pt n → ℝ := fun x => u x - B.Q.indicator S x
  have hg : MemLp g 2 volume := hu.sub (B.memLp_ind_cont hS.continuous)
  have hgsq : ∫ x, g x ^ 2 ≤ B.lmin⁻¹ * ‖b - bF‖ ^ 2 := by
    have hge : g =ᵐ[volume] B.ze (B.U (b - bF)) := by
      have h1 : (B.U (b - bF) : Pt n → ℝ) =ᵐ[B.μ] fun x => (B.U b : Pt n → ℝ) x - S x := by
        rw [map_sub]
        filter_upwards [Lp.coeFn_sub (B.U b) (B.U bF), hUS] with x h1 h2
        rw [h1, Pi.sub_apply, h2]
      have h2 := B.indicator_ae h1
      filter_upwards [h2] with x hx
      simp only [g, u, ze, hx]
      by_cases hq : x ∈ B.Q <;> simp [hq]
    have e2 : ∫ x, g x ^ 2 = ∫ x, B.ze (B.U (b - bF)) x ^ 2 :=
      integral_congr_ae (hge.mono fun x hx => by simp only [hx])
    rw [e2, B.integral_ze_sq]
    have := B.poincare (b - bF)
    rwa [B.Grad_norm] at this
  have herr : ∫ x in K, (g (x + h • eu l) - g x) ^ 2 ≤ 4 * (B.lmin⁻¹ * ‖b - bF‖ ^ 2) := by
    have hsh : Integrable fun x => g (x + h • eu l) ^ 2 :=
      (hg.comp_measurePreserving (measurePreserving_add_right volume (h • eu l))).integrable_sq
    calc ∫ x in K, (g (x + h • eu l) - g x) ^ 2
        ≤ ∫ x in K, (2 * g (x + h • eu l) ^ 2 + 2 * g x ^ 2) := by
          refine setIntegral_mono_on (integrable_sq_shift hg _).integrableOn
            ((hsh.const_mul 2).add (hg.integrable_sq.const_mul 2)).integrableOn hK fun x _ => ?_
          nlinarith [sq_nonneg (g (x + h • eu l) + g x)]
      _ ≤ ∫ x, (2 * g (x + h • eu l) ^ 2 + 2 * g x ^ 2) :=
          setIntegral_le_integral ((hsh.const_mul 2).add (hg.integrable_sq.const_mul 2))
            (Eventually.of_forall fun x => by positivity)
      _ = 4 * ∫ x, g x ^ 2 := by
          rw [integral_add (hsh.const_mul 2) (hg.integrable_sq.const_mul 2), integral_const_mul,
            integral_const_mul, integral_add_right_eq_self (fun x => g x ^ 2) (h • eu l)]
          ring
      _ ≤ 4 * (B.lmin⁻¹ * ‖b - bF‖ ^ 2) := by linarith
  -- combine
  have hsplit : ∀ x ∈ K, (u (x + h • eu l) - u x) ^ 2
      ≤ (1 + δ) * (S (x + h • eu l) - S x) ^ 2 + (1 + 1 / δ) * (g (x + h • eu l) - g x) ^ 2 := by
    intro x hx
    have e : u (x + h • eu l) - u x = (S (x + h • eu l) - S x) + (g (x + h • eu l) - g x) := by
      simp only [g, indicator_of_mem (hKh x hx), indicator_of_mem (hKQ x hx)]; ring
    rw [e]; exact add_sq_le _ _ δ hδ
  have hint1 : IntegrableOn (fun x => (S (x + h • eu l) - S x) ^ 2) K := by
    have hS2 : MemLp (B.Q.indicator S) 2 volume := B.memLp_ind_cont hS.continuous
    refine (integrable_sq_shift hS2 (h • eu l)).integrableOn.congr_fun (fun x hx => ?_) hK
    simp [indicator_of_mem (hKh x hx), indicator_of_mem (hKQ x hx)]
  have hR : IntegrableOn (fun x => (1 + δ) * (S (x + h • eu l) - S x) ^ 2
      + (1 + 1 / δ) * (g (x + h • eu l) - g x) ^ 2) K := by
    have h1 := hint1.const_mul (1 + δ)
    have h2 := ((integrable_sq_shift hg (h • eu l)).integrableOn (s := K)).const_mul (1 + 1 / δ)
    exact h1.add h2
  calc ∫ x in K, (u (x + h • eu l) - u x) ^ 2
      ≤ ∫ x in K, ((1 + δ) * (S (x + h • eu l) - S x) ^ 2 + (1 + 1 / δ) * (g (x + h • eu l) - g x) ^ 2) :=
        setIntegral_mono_on (integrable_sq_shift hu _).integrableOn hR hK hsplit
    _ = (1 + δ) * (∫ x in K, (S (x + h • eu l) - S x) ^ 2)
          + (1 + 1 / δ) * (∫ x in K, (g (x + h • eu l) - g x) ^ 2) := by
        rw [integral_add (hint1.const_mul (1 + δ))
          ((integrable_sq_shift hg (h • eu l)).integrableOn.const_mul (1 + 1 / δ)),
          integral_const_mul, integral_const_mul]
    _ ≤ (1 + δ) * A + (1 + 1 / δ) * (4 * (B.lmin⁻¹ * ‖b - bF‖ ^ 2)) :=
        add_le_add (mul_le_mul_of_nonneg_left hsm (by positivity : (0:ℝ) ≤ 1 + δ))
          (mul_le_mul_of_nonneg_left herr (by positivity : (0:ℝ) ≤ 1 + 1 / δ))
    _ = A + δ * A + C * ‖b - bF‖ ^ 2 := by simp only [C]; ring
    _ < A + ε := by
        have hδA : δ * A ≤ ε / 2 := by
          simp only [δ]
          rw [div_mul_eq_mul_div, div_le_div_iff₀ (by positivity) (by norm_num)]
          nlinarith
        linarith

end Box

end SOB1
