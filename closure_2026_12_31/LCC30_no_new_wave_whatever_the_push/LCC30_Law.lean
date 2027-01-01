import LCC30_Bits
import LCC1_Body
/-! LCC30, T5a, T5d, T5e: the law of the programs is one of these W; an empty halo is invisible; one round halo alone gives the law back. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC30
open LCC1

/-! ### the law is once differentiable -/
lemma pos_sq (x : ℝ) : HasDerivAt (fun x : ℝ => max x 0 ^ 2) (2 * max x 0) x := by
  rcases lt_trichotomy x 0 with h | h | h
  · rw [max_eq_right h.le, mul_zero]
    refine (hasDerivAt_const x (0 : ℝ)).congr_of_eventuallyEq ?_
    filter_upwards [Iio_mem_nhds h] with z (hz : z < 0); rw [max_eq_right hz.le]; ring
  · subst h
    rw [max_self, mul_zero]
    refine start (B := 1) fun t => ?_
    rw [mul_zero, sub_zero, one_mul, abs_of_nonneg (sq_nonneg _)]
    rcases le_total t 0 with k | k
    · rw [max_eq_right k]; nlinarith [sq_nonneg t]
    · rw [max_eq_left k]
  · rw [max_eq_left h.le]
    refine ((hasDerivAt_pow 2 x).congr_of_eventuallyEq ?_).congr_deriv (by simp)
    filter_upwards [Ioi_mem_nhds h] with z (hz : 0 < z); rw [max_eq_left hz.le]
lemma pos_cd : ContDiff ℝ 1 fun x : ℝ => max x 0 ^ 2 := contDiff_one_iff_deriv.2 ⟨fun x => (pos_sq x).differentiableAt, by
  have : deriv (fun x : ℝ => max x 0 ^ 2) = fun x => 2 * max x 0 := funext fun x => (pos_sq x).deriv
  rw [this]; fun_prop⟩
lemma S_eq (t : ℝ) : S t = 3 * max (2 * t - 1) 0 ^ 2 - 2 * ((2 * t - 1) * max (2 * t - 1) 0 ^ 2) + 3 * max (2 * t - 2) 0 ^ 2 + 2 * ((2 * t - 2) * max (2 * t - 2) 0 ^ 2) := by
  unfold S
  split_ifs with a b
  · rw [max_eq_right (by linarith), max_eq_right (by linarith)]; ring
  · rw [max_eq_left (by linarith), max_eq_left (by linarith)]; ring
  · push Not at a b
    rw [max_eq_left (by linarith), max_eq_right (by linarith)]; ring
lemma S_cd : ContDiff ℝ 1 S := by
  have e : S = fun t => 3 * max (2 * t - 1) 0 ^ 2 - 2 * ((2 * t - 1) * max (2 * t - 1) 0 ^ 2) + 3 * max (2 * t - 2) 0 ^ 2 + 2 * ((2 * t - 2) * max (2 * t - 2) 0 ^ 2) := funext S_eq
  have a : ContDiff ℝ 1 fun t : ℝ => max (2 * t - 1) 0 ^ 2 := pos_cd.comp (by fun_prop : ContDiff ℝ 1 fun t : ℝ => 2 * t - 1)
  have b : ContDiff ℝ 1 fun t : ℝ => max (2 * t - 2) 0 ^ 2 := pos_cd.comp (by fun_prop : ContDiff ℝ 1 fun t : ℝ => 2 * t - 2)
  rw [e]; fun_prop
lemma S_low {t : ℝ} (h : t ≤ 1 / 2) : S t = 0 := by simp only [S, h, ite_true]
lemma S_low' {t : ℝ} (h : t ≤ 1 / 2) : deriv S t = 0 := by
  have a : deriv S =ᶠ[𝓝[<] t] fun _ => 0 := by
    filter_upwards [self_mem_nhdsWithin] with z (hz : z < t)
    have : S =ᶠ[𝓝 z] fun _ => 0 := by filter_upwards [Iio_mem_nhds (hz.trans_le h)] with u (hu : u < 1 / 2) using S_low hu.le
    rw [this.deriv_eq]; simp
  have c : Tendsto (deriv S) (𝓝[<] t) (𝓝 (deriv S t)) := ((S_cd.continuous_deriv (by simp)).tendsto t).mono_left nhdsWithin_le_nhds
  exact tendsto_nhds_unique c (tendsto_const_nhds.congr' a.symm)
lemma S_high' {t : ℝ} (h : 1 ≤ t) : deriv S t = 0 := by
  have a : deriv S =ᶠ[𝓝[>] t] fun _ => 0 := by
    filter_upwards [self_mem_nhdsWithin] with z (hz : t < z)
    have : S =ᶠ[𝓝 z] fun _ => 1 := by
      filter_upwards [Ioi_mem_nhds (h.trans_lt hz)] with u (hu : 1 < u)
      have : ¬u ≤ 1 / 2 := by linarith
      simp only [S, this, ite_false, hu.le, ite_true]
    rw [this.deriv_eq]; simp
  have c : Tendsto (deriv S) (𝓝[>] t) (𝓝 (deriv S t)) := ((S_cd.continuous_deriv (by simp)).tendsto t).mono_left nhdsWithin_le_nhds
  exact tendsto_nhds_unique c (tendsto_const_nhds.congr' a.symm)

section law
variable (c : Par)
lemma door_pos : 0 < door c := by have := c.hG; have := c.ha; have := c.h0; unfold door; positivity
lemma U_d (p : Space) : HasFDerivAt (fun p : Space => c.W ‖p‖) (innerSL ℝ (c.w p)) p := by
  rw [hasFDerivAt_iff_isLittleO_nhds_zero]
  refine (Asymptotics.IsBigO.of_bound c.K (Eventually.of_forall fun q => ?_)).trans_isLittleO (Asymptotics.isLittleO_norm_pow_id one_lt_two)
  have := c.W_parabola p q 1
  simp only [one_smul, one_mul, one_pow, mul_one] at this
  rw [innerSL_apply_apply, norm_pow, norm_norm, Real.norm_eq_abs]; exact this
lemma U_cd : ContDiff ℝ 1 fun p : Space => c.W ‖p‖ := contDiff_one_iff_fderiv.2 ⟨fun p => (U_d c p).differentiableAt, by
  have : fderiv ℝ (fun p : Space => c.W ‖p‖) = fun p => innerSL ℝ (c.w p) := funext fun p => (U_d c p).fderiv
  rw [this]; exact (innerSL ℝ).continuous.comp c.w_lip.continuous⟩
/-- the bonus's slope as a vector -/
noncomputable def sv (p : Space) : Space := (deriv S (‖p‖ / door c) / (door c * ‖p‖)) • p
lemma S_near (p : Space) (h : ‖p‖ < door c / 2) : (fun p : Space => S (‖p‖ / door c)) =ᶠ[𝓝 p] fun _ => 0 := by
  have d := door_pos c
  filter_upwards [(continuous_norm.tendsto p).eventually (gt_mem_nhds h)] with q hq
  exact S_low (by rw [div_le_iff₀ d]; linarith)
lemma S_d (p : Space) : HasFDerivAt (fun p : Space => S (‖p‖ / door c)) (innerSL ℝ (sv c p)) p := by
  have d := door_pos c
  by_cases h : p = 0
  · subst h
    have : sv c 0 = 0 := by simp [sv]
    rw [this, map_zero]
    exact (hasFDerivAt_const (0 : ℝ) (0 : Space)).congr_of_eventuallyEq (S_near c 0 (by rw [norm_zero]; linarith))
  · have n : ‖p‖ ≠ 0 := norm_ne_zero_iff.2 h
    have a : HasFDerivAt (fun p : Space => ‖p‖) ((‖p‖)⁻¹ • innerSL ℝ p) p := by
      have k := (hasStrictFDerivAt_norm_sq p).hasFDerivAt.sqrt (by positivity)
      have e : (fun y : Space => √(‖y‖ ^ 2)) = fun y => ‖y‖ := funext fun y => Real.sqrt_sq (norm_nonneg y)
      rw [e] at k
      refine k.congr_fderiv ?_
      ext v; simp only [Real.sqrt_sq (norm_nonneg p), FunLike.coe_smul, Pi.smul_apply, innerSL_apply_apply, smul_eq_mul, nsmul_eq_mul, Pi.mul_apply, Pi.ofNat_apply, Nat.cast_ofNat]; field_simp
    have b := ((S_cd.differentiable (by simp)) (‖p‖ / door c)).hasDerivAt.comp_hasFDerivAt p (a.mul_const (door c)⁻¹)
    refine b.congr_fderiv ?_
    ext v; simp only [sv, FunLike.coe_smul, Pi.smul_apply, innerSL_apply_apply, smul_eq_mul, real_inner_smul_left]; field_simp
lemma Sn_cd : ContDiff ℝ 1 fun p : Space => S (‖p‖ / door c) := contDiff_iff_contDiffAt.2 fun p => by
  by_cases h : p = 0
  · subst h; exact contDiffAt_const.congr_of_eventuallyEq (S_near c 0 (by rw [norm_zero]; linarith [door_pos c]))
  · exact S_cd.contDiffAt.comp p ((contDiffAt_norm ℝ h).div_const _)
lemma sv_cont : Continuous (sv c) := by
  have : fderiv ℝ (fun p : Space => S (‖p‖ / door c)) = fun p => innerSL ℝ (sv c p) := funext fun p => (S_d c p).fderiv
  have k : Continuous fun p => innerSL ℝ (sv c p) := this ▸ (Sn_cd c).continuous_fderiv (by simp)
  have e : sv c = fun p => (InnerProductSpace.toDual ℝ Space).symm (innerSL ℝ (sv c p)) := by
    funext p; rw [LinearIsometryEquiv.eq_symm_apply]; ext v; simp
  rw [e]; exact (InnerProductSpace.toDual ℝ Space).symm.continuous.comp k

variable (b : ℝ) (κ : Type) [Fintype κ]
lemma lawR_cd : ContDiff ℝ 1 (lawR c b κ) := by
  have p : ∀ i, ContDiff ℝ 1 fun p : Option κ → Space => p i := fun i => contDiff_apply ℝ Space i
  have u := U_cd c
  have s := Sn_cd c
  unfold lawR
  exact (u.comp (p none)).add (ContDiff.sum fun k _ => ((u.comp ((p none).add (p (some k)))).sub (u.comp (p none))).sub (contDiff_const.mul (s.comp (p (some k)))))
end law

lemma local_of {ι : Type} [Fintype ι] {w : (ι → Space) → ℝ} (h : ContDiff ℝ 1 w) : Local fun _ : Pt => w :=
  ⟨h.continuous.comp continuous_snd, fun _ => h.differentiable (by simp), (h.continuous_fderiv (by simp)).comp continuous_snd⟩
theorem t5a : T5a := fun c b κ _ => local_of (lawR_cd c b κ)

/-! ### empty halos -/
section empty
variable {κ μ : Type} [Fintype κ] [Fintype μ]
/-- the pulls of the kinds κ, and none of the empty ones -/
def wide (p : Option κ → Space) : Option (κ ⊕ μ) → Space
  | none => p none
  | some (.inl k) => p (some k)
  | some (.inr _) => 0
/-- the same as a linear map -/
noncomputable def wideL : (Option κ → Space) →L[ℝ] (Option (κ ⊕ μ) → Space) := ContinuousLinearMap.pi fun i => match i with
  | none => ContinuousLinearMap.proj none
  | some (.inl k) => ContinuousLinearMap.proj (some k)
  | some (.inr _) => 0
omit [Fintype κ] [Fintype μ] in
lemma wideL_eq (p : Option κ → Space) : wideL (μ := μ) p = wide p := by
  funext i; rcases i with _ | k | m <;> rfl
lemma law_wide (c : Par) (b : ℝ) (p : Option κ → Space) : lawR c b (κ ⊕ μ) (wide p) = lawR c b κ p := by
  unfold lawR
  rw [Fintype.sum_sum_type]
  simp only [wide, add_zero, sub_self, norm_zero, zero_div, S_low (show (0 : ℝ) ≤ 1 / 2 by norm_num), mul_zero, Finset.sum_const_zero]
lemma law_wide' (c : Par) (b : ℝ) (p q : Option κ → Space) : fderiv ℝ (lawR c b (κ ⊕ μ)) (wide p) (wide q) = fderiv ℝ (lawR c b κ) p q := by
  have e : lawR c b κ = fun p => lawR c b (κ ⊕ μ) (wideL p) := funext fun p => by rw [wideL_eq, law_wide]
  have d := ((lawR_cd c b (κ ⊕ μ)).differentiable (by simp) (wideL p)).hasFDerivAt.comp p (wideL (κ := κ) (μ := μ)).hasFDerivAt
  have := d.fderiv
  rw [show (lawR c b (κ ⊕ μ) ∘ fun p => wideL p) = lawR c b κ from e.symm] at this
  rw [this, ContinuousLinearMap.comp_apply, wideL_eq, wideL_eq]
lemma sum_wide {M : Type*} [AddCommMonoid M] (g : Option (κ ⊕ μ) → M) (z : ∀ m, g (some (.inr m)) = 0) : ∑ i, g i = ∑ i : Option κ, g (i.map Sum.inl) := by
  rw [Fintype.sum_option, Fintype.sum_sum_type, Fintype.sum_option]; simp [z]

theorem t5d : T5d := by
  intro c b L κ μ _ _ N rho chi y nu chi' y' nu' hL hr hN F F' S C S' C'
  have H := flat_shape L
  have hW : Local fun _ : Pt => lawR c b κ := t5a c b κ
  have hW' : Local fun _ : Pt => lawR c b (κ ⊕ μ) := t5a c b (κ ⊕ μ)
  have hc := fun i => (F i).1; have hy := fun i => (F i).2; have hc' := fun i => (F' i).1; have hy' := fun i => (F' i).2
  have hr' : ∀ i, Continuous (more (μ := μ) rho i) := fun i => by rcases i with _ | k | m; exacts [hr _, hr _, continuous_const]
  have hm : ∀ i, Field L (more (μ := μ) chi i) := fun i => by rcases i with _ | k | m; exacts [hc _, hc _, Field.const 0]
  let nn : Option (κ ⊕ μ) → ℝ := fun i => match i with
    | none => nu none
    | some (.inl k) => nu (some k)
    | some (.inr _) => 0
  have a := (stillY_iff H hN hW hr hc hy).1 S
  -- the old pulls, and none for the empty kinds, serve
  have a' : ∀ G : Option (κ ⊕ μ) → Pt → ℝ, (∀ i, Field L (G i)) → ∫ x in box L, weak flat (more rho) (fun i => slope (more chi i)) nn G x = 0 := fun G hG => by
    rw [← a (fun i => G (i.map Sum.inl)) fun i => hG _]
    refine integral_congr_ae (ae_of_all _ fun x => ?_)
    unfold weak
    rw [sum_wide _ fun m => by simp [more, nn, slope_const, dot_zero_l]]
    exact Finset.sum_congr rfl fun i _ => by cases i <;> rfl
  have e := (pulls_fixed hL H hr' hm hc' a' ((stillY_iff H hN hW' hr' hc' hy').1 S')).2
  have w : ∀ x, (fun i => slope (chi' i) x) = wide fun i => slope (chi i) x := fun x => by
    funext i; rw [e]; rcases i with _ | k | m
    · rfl
    · rfl
    · exact slope_const 0
  refine ⟨?_, ?_⟩
  · unfold energy; simp only [w, law_wide]
  -- the old pushes solve the old equation
  have hz : ∀ i : Option κ, Field L (y' (i.map Sum.inl)) := fun i => hy' _
  have C2 : StillC L flat N (fun _ => lawR c b κ) rho chi (fun i => y' (i.map Sum.inl)) nu := (stillC_iff H hN hW hr hc hz).2 fun f hf => by
    have hf' : ∀ i, Field L (more (μ := μ) f i) := fun i => by rcases i with _ | k | m; exacts [hf _, hf _, Field.const 0]
    rw [← (stillC_iff H hN hW' hr' hc' hy').1 C' (more f) hf']
    refine integral_congr_ae (ae_of_all _ fun x => ?_)
    beta_reduce
    have wf : (fun i => slope (more (μ := μ) f i) x) = wide fun i => slope (f i) x := by
      funext i; rcases i with _ | k | m
      · rfl
      · rfl
      · exact slope_const 0
    rw [w, wf, law_wide', sum_wide _ fun m => by simp [more, slope_const, dot_zero_l]]
    congr 1
    exact Finset.sum_congr rfl fun i _ => by cases i <;> rfl
  exact pushes_fixed hL H hN hW hr hc hc hy hz (fun _ _ => rfl) C C2
end empty

/-! ### one round halo alone -/
/-- the push of one halo alone, by the law of the programs -/
noncomputable def one (c : Par) (b : ℝ) (P : Space) : Space := c.w P - bonus c b • sv c P
lemma one_cont (c : Par) (b : ℝ) : Continuous (one c b) := by
  have a : Continuous fun P => bonus c b • sv c P := (sv_cont c).const_smul (bonus c b)
  exact c.w_lip.continuous.sub a
lemma law_alone (c : Par) (b : ℝ) (P q : Space) : fderiv ℝ (lawR c b Unit) (alone P) (alone q) = ⟪one c b P, q⟫ := by
  let A : Space →L[ℝ] (Option Unit → Space) := ContinuousLinearMap.pi fun i => match i with
    | none => 0
    | some _ => ContinuousLinearMap.id ℝ Space
  have hA : ∀ q, A q = alone q := fun q => by funext i; rcases i with _ | k <;> rfl
  have d := ((lawR_cd c b Unit).differentiable (by simp) (A P)).hasFDerivAt.comp P A.hasFDerivAt
  have d2 : HasFDerivAt (fun q : Space => c.W ‖q‖ - bonus c b * S (‖q‖ / door c)) (innerSL ℝ (c.w P) - bonus c b • innerSL ℝ (sv c P)) P := (U_d c P).sub ((S_d c P).const_mul _)
  have e : (lawR c b Unit ∘ fun q => A q) = fun q => c.W ‖q‖ - bonus c b * S (‖q‖ / door c) := by
    funext q; simp only [Function.comp_apply, hA]; simp [lawR, alone, c.W_zero]
  rw [e] at d
  have := congrArg (fun l => l q) (d.unique d2)
  simp only [ContinuousLinearMap.comp_apply, hA] at this
  rw [this]; simp [one, inner_sub_left, real_inner_smul_left]
/-- past the door the bonus is used up -/
lemma one_past (c : Par) (b : ℝ) {P : Space} (h : door c ≤ ‖P‖) : one c b P = c.w P := by
  have : deriv S (‖P‖ / door c) = 0 := S_high' (by rw [le_div_iff₀ (door_pos c)]; linarith)
  simp [one, sv, this]

theorem t5e : T5e := by
  rintro c b rb rc phi y P h1 H ⟨v, mv, hv⟩ ⟨u, mu, hu⟩ ⟨p, mp, hp⟩ pos
  have hc := H.fields
  obtain ⟨K1, k1⟩ := hc.phi
  obtain ⟨K2, k2⟩ := hc.y
  obtain ⟨B, hB⟩ := hc.P_bound
  have G0 := c.four_pi
  have hG := c.hG
  have ha := c.ha
  have pi0 := Real.pi_pos
  -- the push's slope is the law's, almost everywhere
  obtain ⟨M, hM⟩ := (isCompact_closedBall (0 : Space) B).exists_bound_of_continuousOn (one_cont c b).continuousOn
  have mO : Measurable fun x => one c b (P x) := (one_cont c b).measurable.comp hc.P_meas
  have bO : ∀ x, ‖one c b (P x)‖ ≤ M := fun x => hM _ (by rw [mem_closedBall_zero_iff]; exact hB x)
  let h : ℝ → ℝ := fun s => c.slope |s| / |s| * s - bonus c b * (deriv S (|s| / door c) / (door c * |s|) * s)
  have mh : Measurable h := by
    have a1 : Measurable c.slope := c.slope_cont.measurable
    have a2 : Measurable (deriv S) := (S_cd.continuous_deriv (by simp)).measurable
    have a3 : Measurable fun s : ℝ => |s| := continuous_abs.measurable
    exact (((a1.comp a3).div a3).mul measurable_id).sub (((a2.comp (a3.div_const _)).div (a3.const_mul _)).mul measurable_id |>.const_mul _)
  have g3 := Round.gauss (V := fun x => gradient y x - one c b (P x)) (v := fun s => u s - h (p s)) (r := fun _ => (0 : ℝ)) (B := K2 + M) (mu.sub (mh.comp mp))
    (fun x => (norm_sub_le _ _).trans (add_le_add (grad_bound k2 x) (bO x)))
    (by
      filter_upwards [hu, hp, Round.off_zero] with x a1 a2 a3
      have n : ‖x‖ ≠ 0 := norm_ne_zero_iff.2 a3
      have q : ‖P x‖ = |p ‖x‖| := by rw [a2, norm_smul, norm_div, norm_norm, div_mul_cancel₀ _ n, Real.norm_eq_abs]
      rw [a1]
      simp only [one, Par.w, sv, q]
      rw [a2, smul_smul, smul_smul, smul_smul, ← sub_smul, ← sub_smul]
      congr 1; simp only [h]; field_simp)
    (locallyIntegrable_const 0) fun f hf => by
      have i1 : Integrable fun x => ⟪gradient y x, gradient f x⟫ := int_inner (grad_meas y) (grad_bound k2) hf.grad_int
      have i2 : Integrable fun x => ⟪one c b (P x), gradient f x⟫ := int_inner mO bO hf.grad_int
      have e := H.push f hf
      simp only [law_alone] at e
      have z := integral_sub i1 i2
      simp only [zero_mul, integral_zero]
      rw [e, sub_self] at z; rw [← z]
      exact integral_congr_ae (ae_of_all _ fun x => inner_sub_left _ _ _)
  have g1 := Round.gauss (r := fun x => -(4 * Real.pi * c.G) * (rb x + rc x)) mv (grad_bound k1) hv ((hc.rb.add hc.rc).smul (-(4 * Real.pi * c.G))) fun f hf => by
    rw [H.gravity f hf, ← integral_const_mul]; exact integral_congr_ae (ae_of_all _ fun x => by ring)
  have g2 := Round.gauss mp hB hp hc.rc H.source
  filter_upwards [g1, g2, g3, hv, hp, hu, H.rest, Round.off_zero] with x a1 a2 a8 a3 a4 a5 a6 a7 hr he hd
  have n : 0 < ‖x‖ := norm_pos_iff.2 a7
  have ys : gradient y x = one c b (P x) := by
    have q : ‖P x‖ = |p ‖x‖| := by rw [a4, norm_smul, norm_div, norm_norm, div_mul_cancel₀ _ n.ne', Real.norm_eq_abs]
    have z : u ‖x‖ = h (p ‖x‖) := by
      simp only [integral_zero, add_zero] at a8
      have : (4 * Real.pi * ‖x‖ ^ 2) ≠ 0 := by positivity
      linarith [(mul_eq_zero.1 a8).resolve_left this]
    rw [a5, z]
    simp only [one, Par.w, sv, q]
    rw [a4, smul_smul, smul_smul, smul_smul, ← sub_smul]
    congr 1; simp only [h]; field_simp
  have w : c.w (P x) = -gradient phi x := by rw [← one_past c b hd, ← ys]; exact (neg_eq_of_add_eq_zero_right (a6 hr)).symm
  obtain ⟨b1, b2⟩ := c.at_rest h1 he w
  have g0 : 0 < ‖gradient phi x‖ := (c.edge_pos h1).trans_le he
  rw [integral_const_mul, integral_add (Round.ball_int hc.rb _) (Round.ball_int hc.rc _)] at a1
  have tot : 0 ≤ (∫ z in Metric.ball (0 : Space) ‖x‖, rb z) + ∫ z in Metric.ball (0 : Space) ‖x‖, rc z := by
    rw [← integral_add (Round.ball_int hc.rb _) (Round.ball_int hc.rc _)]
    exact integral_nonneg_of_ae (ae_restrict_of_ae pos)
  generalize (∫ z in Metric.ball (0 : Space) ‖x‖, rb z) = Mb at *
  generalize (∫ z in Metric.ball (0 : Space) ‖x‖, rc z) = Mc at *
  have ev : v ‖x‖ * ‖x‖ ^ 2 = c.G * (Mb + Mc) := by
    have : 4 * Real.pi * (v ‖x‖ * ‖x‖ ^ 2 - c.G * (Mb + Mc)) = 0 := by linarith
    rcases mul_eq_zero.1 this with q | q
    · linarith
    · linarith
  have v0 : 0 ≤ v ‖x‖ := by
    by_contra bad; push Not at bad
    have := mul_neg_of_neg_of_pos bad (pow_pos n 2); have := mul_nonneg hG.le tot; linarith
  have gv : ‖gradient phi x‖ = v ‖x‖ := by
    rw [a3, norm_smul, norm_div, norm_norm, div_mul_cancel₀ _ n.ne', Real.norm_of_nonneg v0]
  have pp : p ‖x‖ = -‖P x‖ := by
    have e : (p ‖x‖ / ‖x‖) • x = -((‖P x‖ / ‖x‖) • x) := by
      rw [← a4]; conv_lhs => rw [b2, a3, smul_smul]
      rw [← a3, gv]; congr 2; rw [gv] at g0; field_simp
    have e2 : (p ‖x‖ / ‖x‖ + ‖P x‖ / ‖x‖) • x = 0 := by rw [add_smul, e]; simp
    have := (smul_eq_zero.1 e2).resolve_right a7
    rw [← add_div, div_eq_zero_iff] at this; linarith [this.resolve_right n.ne']
  have ec : Mc = 4 * Real.pi * ‖x‖ ^ 2 * ‖P x‖ := by rw [pp] at a2; linarith
  have two : c.G * Mc / ‖x‖ ^ 2 = c.a0 * ‖gradient phi x‖ / (c.a0 + ‖gradient phi x‖) + c.eps * ‖gradient phi x‖ := by
    rw [← b1, ec]; field_simp
  have sum : c.G * Mb / ‖x‖ ^ 2 + c.G * Mc / ‖x‖ ^ 2 = ‖gradient phi x‖ := by
    rw [gv, ← add_div, ← mul_add, ← ev]; field_simp
  rw [two] at sum
  have : ‖gradient phi x‖ ^ 2 / (c.a0 + ‖gradient phi x‖) = ‖gradient phi x‖ - c.a0 * ‖gradient phi x‖ / (c.a0 + ‖gradient phi x‖) := by field_simp; ring
  rw [this]; linarith
end LCC30
