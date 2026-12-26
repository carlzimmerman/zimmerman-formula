import LCC14_Law
/-! On one slice: the weight rule for functions that fade, and slopes that sum to nothing. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal ENNReal
namespace LCC14
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near emb)
open LCC10 (Shape)
set_option linter.unusedSectionVars false
variable {Z : Set Space} {J : Set ℝ} {t : ℝ} {m : ℕ} {F : Event → ℝ}

/-- the weight rule holds for a function that fades as 1/r and its slopes as 1/r^2 -/
theorem Holds.far {h : Space → ℝ} (H : Holds h) {u : Space → ℝ} (lu : LocallyLipschitz u) {B : ℝ} (b : ∀ x, |u x| ≤ B / (1 + ‖x‖)) (b' : ∀ᵐ x : Space, ‖fderiv ℝ u x‖ ≤ B / (1 + ‖x‖) ^ 2) :
    Integrable (fun x => h x ^ 2 * (u x * u x)) ∧ ∫ x, h x ^ 2 * (u x * u x) ≤ 4 * ∫ x, ‖fderiv ℝ u x‖ ^ 2 := by
  obtain ⟨ch, hp, hh⟩ := H
  have B0 : 0 ≤ B := by have := (abs_nonneg _).trans (b 0); simpa using this
  obtain ⟨M, M0, hM⟩ := cut_slope
  have cu := lu.continuous
  have mf : Measurable fun x => ‖fderiv ℝ u x‖ ^ 2 := ((measurable_fderiv ℝ u).norm).pow_const 2
  have du : ∀ᵐ x : Space, DifferentiableAt ℝ u x := by
    have : ∀ n : ℕ, ∀ᵐ x : Space, x ∈ Metric.ball (0 : Space) n → DifferentiableAt ℝ u x := fun n => by
      obtain ⟨Q, hQ⟩ := lu.locallyLipschitzOn.exists_lipschitzOnWith_of_compact (isCompact_closedBall (0 : Space) n) (s := Metric.closedBall 0 n)
      filter_upwards [(hQ.mono Metric.ball_subset_closedBall).ae_differentiableWithinAt_of_mem (μ := volume)] with x hx hb
      exact (hx hb).differentiableAt (Metric.isOpen_ball.mem_nhds hb)
    filter_upwards [ae_all_iff.2 this] with x hx
    obtain ⟨n, hn⟩ := exists_nat_gt ‖x‖; exact hx n (by simpa using hn)
  set v : ℕ → Space → ℝ := fun n x => cut (n + 1) x * u x with hv
  have n1 : ∀ n : ℕ, (1 : ℝ) ≤ (n : ℝ) + 1 := fun n => by linarith [Nat.cast_nonneg (α := ℝ) n]
  have lv : ∀ n, ∃ q, LipschitzWith q (v n) := fun n => by
    have c1 : LocallyLipschitz (cut ((n : ℝ) + 1)) := (((cut_cd _).of_le (by simp)) : ContDiff ℝ 1 _).locallyLipschitz
    have l : LocallyLipschitz (v n) := fun x => by
      obtain ⟨q, s, hs, l1⟩ := c1 x; obtain ⟨q', s', hs', l2⟩ := lu x
      exact (Lat.mul ⟨q, s, hs, l1⟩ ⟨q', s', hs', l2⟩)
    exact lips l ((cut_cs (by linarith [n1 n])).mul_right)
  have cv : ∀ n, HasCompactSupport (v n) := fun n => (cut_cs (by linarith [n1 n])).mul_right
  have ineq := fun n => hh (v n) (lv n) (cv n)
  have dv : ∀ n, ∀ᵐ x : Space, fderiv ℝ (v n) x = cut (n + 1) x • fderiv ℝ u x + u x • fderiv ℝ (cut (n + 1)) x := fun n => du.mono fun x hx =>
    (((cut_cd _).differentiable (by simp) x).hasFDerivAt.mul hx.hasFDerivAt).fderiv
  have bd : ∀ n, ∀ᵐ x : Space, ‖fderiv ℝ (v n) x‖ ^ 2 ≤ (B + B * M) ^ 2 / (1 + ‖x‖) ^ 4 := fun n => by
    filter_upwards [dv n, b'] with x hx hb
    have p := one_far x
    have : ‖fderiv ℝ (v n) x‖ ≤ (B + B * M) / (1 + ‖x‖) ^ 2 := by
      rw [hx]; refine (norm_add_le _ _).trans ?_
      rw [norm_smul, norm_smul, add_div]
      refine add_le_add ?_ ?_
      · rw [Real.norm_of_nonneg (cut_01 _ _).1]; exact (mul_le_of_le_one_left (norm_nonneg _) (cut_01 _ _).2).trans hb
      · calc _ ≤ B / (1 + ‖x‖) * (M / (1 + ‖x‖)) := mul_le_mul (b x) (hM _ (n1 n) x) (norm_nonneg _) (by positivity)
          _ = _ := by field_simp
    calc _ ≤ ((B + B * M) / (1 + ‖x‖) ^ 2) ^ 2 := pow_le_pow_left₀ (norm_nonneg _) this 2
      _ = _ := by rw [div_pow]; congr 1; ring
  have dom : Integrable fun x : Space => (B + B * M) ^ 2 / (1 + ‖x‖) ^ 4 := by
    refine far_int (B := (B + B * M) ^ 2) ?_ (.of_forall fun x => ?_)
    · have : Continuous fun x : Space => (B + B * M) ^ 2 / (1 + ‖x‖) ^ 4 := continuous_const.div (by fun_prop) fun x => (pow_pos (one_far x) 4).ne'
      exact this.aestronglyMeasurable
    · have := one_far x; rw [abs_of_nonneg (by positivity)]
  have gn : ∀ n x, ‖gradient (v n) x‖ = ‖fderiv ℝ (v n) x‖ := fun n x => by unfold gradient; exact (InnerProductSpace.toDual ℝ Space).symm.norm_map _
  have iv : ∀ n, Integrable fun x => ‖fderiv ℝ (v n) x‖ ^ 2 := fun n => dom.mono' (((measurable_fderiv ℝ (v n)).norm).pow_const 2).aestronglyMeasurable ((bd n).mono fun x hx => by rw [Real.norm_of_nonneg (sq_nonneg _)]; exact hx)
  have lim : Tendsto (fun n => ∫ x, ‖fderiv ℝ (v n) x‖ ^ 2) atTop (𝓝 (∫ x, ‖fderiv ℝ u x‖ ^ 2)) := by
    refine tendsto_integral_of_dominated_convergence _ (fun n => (iv n).aestronglyMeasurable) dom (fun n => (bd n).mono fun x hx => by rw [Real.norm_of_nonneg (sq_nonneg _)]; exact hx) (.of_forall fun x => tendsto_const_nhds.congr' ?_)
    have a := (tendsto_natCast_atTop_atTop (R := ℝ)).eventually (tendsto_atTop_add_const_right atTop (1 : ℝ) tendsto_id |>.eventually (cut_one x))
    filter_upwards [a] with n hn
    have e : v n =ᶠ[𝓝 x] u := by filter_upwards [hn] with y hy; simp only [hv]; have : cut ((n : ℝ) + 1) y = 1 := hy; rw [this, one_mul]
    rw [e.fderiv_eq]
  have cm : ∀ n, Continuous fun x => (h x * v n x) ^ 2 := fun n => (ch.mul ((cut_cd _).continuous.mul cu)).pow 2
  have il : ∀ n, Integrable fun x => (h x * v n x) ^ 2 := fun n => (cm n).integrable_of_hasCompactSupport (by have := (cv n).mul_left (f := h); exact (this.comp_left (g := fun y : ℝ => y ^ 2) (by norm_num)))
  have F1 : ∫⁻ x, ENNReal.ofReal (h x ^ 2 * (u x * u x)) ≤ ENNReal.ofReal (4 * ∫ x, ‖fderiv ℝ u x‖ ^ 2) := by
    have e : ∀ x, ENNReal.ofReal (h x ^ 2 * (u x * u x)) = liminf (fun n => ENNReal.ofReal ((h x * v n x) ^ 2)) atTop := fun x => by
      refine (Tendsto.liminf_eq (tendsto_const_nhds.congr' ?_)).symm
      have a := (tendsto_natCast_atTop_atTop (R := ℝ)).eventually (tendsto_atTop_add_const_right atTop (1 : ℝ) tendsto_id |>.eventually (cut_one x))
      filter_upwards [a] with n hn
      have : cut ((n : ℝ) + 1) x = 1 := hn.self_of_nhds
      simp only [hv, this, one_mul]; congr 1; ring
    simp only [e]
    refine (lintegral_liminf_le fun n => (cm n).measurable.ennreal_ofReal).trans ?_
    refine (liminf_le_liminf (.of_forall fun n => ?_)).trans (le_of_eq (Tendsto.liminf_eq ((ENNReal.continuous_ofReal.tendsto _).comp (lim.const_mul 4))))
    rw [← ofReal_integral_eq_lintegral_ofReal (il n) (.of_forall fun x => sq_nonneg _)]
    refine ENNReal.ofReal_le_ofReal ?_
    have := ineq n; simp only [gn] at this; exact this
  have m1 : AEStronglyMeasurable fun x => h x ^ 2 * (u x * u x) := ((ch.pow 2).mul (cu.mul cu)).aestronglyMeasurable
  have p1 : ∀ x, 0 ≤ h x ^ 2 * (u x * u x) := fun x => mul_nonneg (sq_nonneg _) (mul_self_nonneg _)
  have I : Integrable fun x => h x ^ 2 * (u x * u x) := ⟨m1, by rw [hasFiniteIntegral_iff_ofReal (.of_forall p1)]; exact F1.trans_lt ENNReal.ofReal_lt_top⟩
  refine ⟨I, ?_⟩
  rw [← ENNReal.ofReal_le_ofReal_iff (by have : 0 ≤ ∫ x, ‖fderiv ℝ u x‖ ^ 2 := integral_nonneg fun x => sq_nonneg _; positivity), ofReal_integral_eq_lintegral_ofReal I (.of_forall p1)]
  exact F1

lemma pt_lip (t : ℝ) (x : Space) : Lat (fun x : Space => pt t x) x := .of ((pt_cd.comp (by fun_prop : ContDiff ℝ ∞ fun x : Space => (t, x))).contDiffAt.of_le (by simp))
/-- a kinked function, on a slice -/
lemma Kink.slice (h : Kink Z J F) (oJ : IsOpen J) (ht : t ∈ J) : LocallyLipschitz fun x : Space => F (pt t x) := fun x => (h.lat oJ (show pt t x 0 ∈ J from ht)).pre (φ := fun x : Space => pt t x) (pt_lip t x)
lemma D_slice (x : Space) (h : DifferentiableAt ℝ F (pt t x)) (v : Space) : fderiv ℝ (fun x : Space => F (pt t x)) x v = fderiv ℝ F (pt t x) (emb v) := by
  have : HasFDerivAt (fun x : Space => pt t x) (emb : Space →L[ℝ] Event) x := by
    have e : (fun x : Space => pt t x) = fun x => Pi.single 0 t + emb x := funext fun x => pt_eq t x
    rw [e]; exact emb.hasFDerivAt.const_add _
  exact DFunLike.congr_fun (h.hasFDerivAt.comp x this).fderiv v
lemma emb_single (i : Fin 3) : (emb (EuclideanSpace.single i 1) : Event) = Pi.single i.succ 1 := by
  ext c; refine Fin.cases ?_ (fun l => ?_) c
  · simp [emb]
  · by_cases q : l = i
    · subst q; simp [emb]
    · simp [emb, q]
lemma D_slice' (x : Space) (h : DifferentiableAt ℝ F (pt t x)) (i : Fin 3) : fderiv ℝ (fun x : Space => F (pt t x)) x (EuclideanSpace.single i 1) = D i.succ F (pt t x) := by rw [D_slice x h, emb_single]; rfl
section
variable (cZ : IsClosed Z) (oJ : IsOpen J) (nZ : volume Z = 0)
include cZ oJ nZ
/-- the slopes of an arrow that fades as 1/r^3 sum to nothing, if their sum fades as 1/r^4 -/
theorem spread0 {V : Fin 3 → Event → ℝ} (h : ∀ i, Kink Z J (V i)) (h3 : ∀ i, De Z J 3 (V i)) (hd : De Z J 4 fun e => ∑ i : Fin 3, D i.succ (V i) e) (ht : t ∈ J) : ∫ x : Space, ∑ i : Fin 3, D i.succ (V i) (pt t x) = 0 := by
  have nz : ∀ᵐ x : Space, x ∉ Z := by rw [ae_iff]; simpa using nZ
  have dn : Dense (Zᶜ : Set Space) := interior_eq_empty_iff_dense_compl.1 (Measure.interior_eq_empty_of_null nZ)
  have I := hd.int cZ oJ nZ le_rfl ht
  choose B B0 b using fun i => (h3 i).bd t t (by simpa using ht)
  have b1 : ∀ i (x : Space), |V i (pt t x)| ≤ B i / (1 + ‖x‖) ^ 3 := fun i x => by
    have cb : Continuous fun x : Space => B i / (1 + ‖x‖) ^ 3 := continuous_const.div (by fun_prop) fun x => (pow_pos (one_far x) 3).ne'
    have cl : IsClosed {x : Space | |V i (pt t x)| ≤ B i / (1 + ‖x‖) ^ 3} := isClosed_le ((h i).slice oJ ht).continuous.abs cb
    exact cl.closure_subset_iff.2 (fun x hx => by have := b i (pt t x) (by simp [pt_time]) (by rwa [place_pt]); rwa [place_pt] at this) (dn x)
  obtain ⟨M, M0, hM⟩ := cut_slope
  have n1 : ∀ n : ℕ, (1 : ℝ) ≤ (n : ℝ) + 1 := fun n => by linarith [Nat.cast_nonneg (α := ℝ) n]
  set v : ℕ → Fin 3 → Space → ℝ := fun n i x => cut (n + 1) x * V i (pt t x) with hv
  have cv : ∀ n i, HasCompactSupport (v n i) := fun n i => (cut_cs (by linarith [n1 n])).mul_right
  have lv : ∀ n i, LocallyLipschitz (v n i) := fun n i x => by
    obtain ⟨q, s, hs, l1⟩ := (((cut_cd ((n : ℝ) + 1)).of_le (by simp)) : ContDiff ℝ 1 _).locallyLipschitz x; obtain ⟨q', s', hs', l2⟩ := (h i).slice oJ ht x
    exact Lat.mul ⟨q, s, hs, l1⟩ ⟨q', s', hs', l2⟩
  have iv : ∀ n i, Integrable fun x => fderiv ℝ (v n i) x (EuclideanSpace.single i 1) := fun n i => by
    obtain ⟨q, hq⟩ := lips (lv n i) (cv n i)
    have ck := ((cv n i).fderiv ℝ).isCompact
    have on : IntegrableOn (fun x => fderiv ℝ (v n i) x (EuclideanSpace.single i 1)) (tsupport (fderiv ℝ (v n i))) :=
      IntegrableOn.of_bound ck.measure_lt_top (measurable_fderiv_apply_const ℝ _ _).aestronglyMeasurable q (.of_forall fun x => by
        have a := (fderiv ℝ (v n i) x).le_opNorm (EuclideanSpace.single i 1); rw [PiLp.norm_single, norm_one, mul_one] at a
        exact a.trans (norm_fderiv_le_of_lipschitz ℝ hq))
    refine (integrableOn_iff_integrable_of_support_subset fun x hx => ?_).1 on
    by_contra k; exact hx (by simp only [image_eq_zero_of_notMem_tsupport k]; rfl)
  have zero : ∀ n, ∫ x, ∑ i, fderiv ℝ (v n i) x (EuclideanSpace.single i 1) = 0 := fun n => by
    rw [integral_finsetSum _ fun i _ => iv n i]; exact Finset.sum_eq_zero fun i _ => flat volume (lv n i) (cv n i) _
  have form : ∀ n, ∀ᵐ x : Space, ∑ i, fderiv ℝ (v n i) x (EuclideanSpace.single i 1) = cut (n + 1) x * (∑ i : Fin 3, D i.succ (V i) (pt t x)) + ∑ i, V i (pt t x) * fderiv ℝ (cut (n + 1)) x (EuclideanSpace.single i 1) := fun n => nz.mono fun x hx => by
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    have dV := ((h i).1 (pt t x) ht (by rwa [place_pt])).differentiableAt (by simp)
    have dU : DifferentiableAt ℝ (fun x : Space => V i (pt t x)) x := by
      have a := pt_lip t x
      exact dV.comp x ((pt_cd.comp (by fun_prop : ContDiff ℝ ∞ fun x : Space => (t, x))).differentiable (by simp) x)
    have q := (((cut_cd ((n : ℝ) + 1)).differentiable (by simp) x).hasFDerivAt.fun_mul dU.hasFDerivAt).fderiv
    rw [← D_slice' x dV i, hv]; simp only []; rw [q]; rfl
  have lim : Tendsto (fun n : ℕ => ∫ x, ∑ i, fderiv ℝ (v n i) x (EuclideanSpace.single i 1)) atTop (𝓝 (∫ x : Space, ∑ i : Fin 3, D i.succ (V i) (pt t x))) := by
    have dom : Integrable fun x : Space => ((∑ i, B i) * M) / (1 + ‖x‖) ^ 4 := by
      refine far_int (B := (∑ i, B i) * M) ?_ (.of_forall fun x => ?_)
      · have : Continuous fun x : Space => ((∑ i, B i) * M) / (1 + ‖x‖) ^ 4 := continuous_const.div (by fun_prop) fun x => (pow_pos (one_far x) 4).ne'
        exact this.aestronglyMeasurable
      · have := one_far x; have := Finset.sum_nonneg (s := Finset.univ) fun i _ => B0 i; rw [abs_of_nonneg (by positivity)]
    refine tendsto_integral_of_dominated_convergence (fun x => ‖∑ i : Fin 3, D i.succ (V i) (pt t x)‖ + ((∑ i, B i) * M) / (1 + ‖x‖) ^ 4) (fun n => (integrable_finsetSum _ fun i _ => iv n i).aestronglyMeasurable) (I.norm.add dom) (fun n => ?_) ?_
    · filter_upwards [form n] with x hx
      have p := one_far x
      rw [hx]; refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
      · rw [norm_mul, Real.norm_of_nonneg (cut_01 _ _).1]; exact mul_le_of_le_one_left (norm_nonneg _) (cut_01 _ _).2
      · refine (norm_sum_le _ _).trans ?_
        rw [Finset.sum_mul, Finset.sum_div]; refine Finset.sum_le_sum fun i _ => ?_
        have a := (fderiv ℝ (cut ((n : ℝ) + 1)) x).le_opNorm (EuclideanSpace.single i 1); rw [PiLp.norm_single, norm_one, mul_one] at a
        rw [norm_mul]
        calc _ ≤ B i / (1 + ‖x‖) ^ 3 * (M / (1 + ‖x‖)) := mul_le_mul (b1 i x) (a.trans (hM _ (n1 n) x)) (norm_nonneg _) (by have := B0 i; positivity)
          _ = _ := by field_simp
    · filter_upwards [ae_all_iff.2 form] with x hx
      refine tendsto_const_nhds.congr' ?_
      have a := (tendsto_natCast_atTop_atTop (R := ℝ)).eventually (tendsto_atTop_add_const_right atTop (1 : ℝ) tendsto_id |>.eventually (cut_one x))
      filter_upwards [a] with n hn
      have e : cut ((n : ℝ) + 1) =ᶠ[𝓝 x] fun _ => 1 := hn
      rw [hx n, e.self_of_nhds, e.fderiv_eq]; simp
  exact tendsto_nhds_unique lim (tendsto_const_nhds.congr fun n => (zero n).symm)
/-- the weight rule for a ripple's fields -/
theorem Holds.slice {h : Space → ℝ} (H : Holds h) (k : Kink Z J F) (h1 : De Z J 1 F) (h2 : ∀ i : Fin 3, De Z J 2 (D i.succ F)) (ht : t ∈ J) :
    Integrable (fun x => h x ^ 2 * (F (pt t x) * F (pt t x))) ∧ ∫ x, h x ^ 2 * (F (pt t x) * F (pt t x)) ≤ 4 * ∫ x : Space, ∑ i : Fin 3, D i.succ F (pt t x) * D i.succ F (pt t x) := by
  have nz : ∀ᵐ x : Space, x ∉ Z := by rw [ae_iff]; simpa using nZ
  obtain ⟨B, B0, b⟩ := h1.bd t t (by simpa using ht)
  choose C C0 c using fun i => (h2 i).bd t t (by simpa using ht)
  have tI : ∀ x : Space, pt t x 0 ∈ Icc t t := fun x => by simp [pt_time]
  have cF := (k.slice oJ ht).continuous
  have dn : Dense (Zᶜ : Set Space) := interior_eq_empty_iff_dense_compl.1 (Measure.interior_eq_empty_of_null nZ)
  have b1 : ∀ x : Space, |F (pt t x)| ≤ (B + ∑ i, C i) / (1 + ‖x‖) := fun x => by
    have cb : Continuous fun x : Space => B / (1 + ‖x‖) := continuous_const.div (by fun_prop) fun x => (one_far x).ne'
    have cl : IsClosed {x : Space | |F (pt t x)| ≤ B / (1 + ‖x‖)} := isClosed_le cF.abs cb
    have : |F (pt t x)| ≤ B / (1 + ‖x‖) := cl.closure_subset_iff.2 (fun x hx => by have := b (pt t x) (tI x) (by rwa [place_pt]); rwa [place_pt, pow_one] at this) (dn x)
    exact this.trans (div_le_div_of_nonneg_right (le_add_of_nonneg_right (Finset.sum_nonneg fun i _ => C0 i)) (one_far x).le)
  have sq3 : ∀ x ∉ Z, ‖fderiv ℝ (fun x : Space => F (pt t x)) x‖ ^ 2 = ∑ i : Fin 3, D i.succ F (pt t x) * D i.succ F (pt t x) := fun x hx => by
    have d := (k.1 (pt t x) ht (by rwa [place_pt])).differentiableAt (by simp)
    rw [← (InnerProductSpace.toDual ℝ Space).symm.norm_map (fderiv ℝ (fun x : Space => F (pt t x)) x), EuclideanSpace.norm_sq_eq]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Real.norm_eq_abs, sq_abs, sq, ← D_slice' x d i]
    have : ((InnerProductSpace.toDual ℝ Space).symm (fderiv ℝ (fun x : Space => F (pt t x)) x)) i = fderiv ℝ (fun x : Space => F (pt t x)) x (EuclideanSpace.single i 1) := by
      have := InnerProductSpace.toDual_symm_apply (𝕜 := ℝ) (x := (EuclideanSpace.single i 1 : Space)) (y := fderiv ℝ (fun x : Space => F (pt t x)) x)
      rw [← this, EuclideanSpace.inner_single_right]; simp
    rw [this]
  have b2 : ∀ᵐ x : Space, ‖fderiv ℝ (fun x : Space => F (pt t x)) x‖ ≤ (B + ∑ i, C i) / (1 + ‖x‖) ^ 2 := nz.mono fun x hx => by
    have p := one_far x
    refine abs_le_of_sq_le_sq' (?_ : _ ^ 2 ≤ _ ^ 2) (by have := Finset.sum_nonneg (s := Finset.univ) fun i _ => C0 i; positivity) |>.2
    rw [sq3 x hx]
    have ci : ∀ i, |D i.succ F (pt t x)| ≤ C i / (1 + ‖x‖) ^ 2 := fun i => by have := c i (pt t x) (tI x) (by rwa [place_pt]); rwa [place_pt] at this
    calc _ ≤ ∑ i, |D i.succ F (pt t x)| * |D i.succ F (pt t x)| := Finset.sum_le_sum fun i _ => by rw [abs_mul_abs_self]
      _ ≤ (∑ i : Fin 3, |D i.succ F (pt t x)|) * ∑ i : Fin 3, |D i.succ F (pt t x)| := by rw [Finset.sum_mul]; exact Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (Finset.single_le_sum (f := fun i : Fin 3 => |D i.succ F (pt t x)|) (fun _ _ => abs_nonneg _) hi) (abs_nonneg _)
      _ ≤ (∑ i, C i / (1 + ‖x‖) ^ 2) * ∑ i, C i / (1 + ‖x‖) ^ 2 := by
          have a := Finset.sum_le_sum fun i (_ : i ∈ (Finset.univ : Finset (Fin 3))) => ci i
          exact mul_le_mul a a (Finset.sum_nonneg fun _ _ => abs_nonneg _) (Finset.sum_nonneg fun i _ => by have := C0 i; positivity)
      _ = ((∑ i, C i) / (1 + ‖x‖) ^ 2) ^ 2 := by rw [← Finset.sum_div]; ring
      _ ≤ _ := by have := Finset.sum_nonneg (s := Finset.univ) fun i _ => C0 i; gcongr; linarith
  obtain ⟨I, l⟩ := H.far (k.slice oJ ht) b1 b2
  exact ⟨I, l.trans (le_of_eq (by rw [integral_congr_ae (nz.mono fun x hx => sq3 x hx)]))⟩
end
end LCC14
