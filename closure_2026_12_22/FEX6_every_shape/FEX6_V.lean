import FEX6_Statement

/-! FEX6, part V: no isolated body pushes itself, none turns itself, and the virial of every isolated body.
Three statements proved elsewhere are taken as named hypotheses: Stress, Edges, FlatFarAway. Plan: test the balance of forces with (s + e.x) times a round cutoff
of width R, put x = R y, and let R grow; everything left lives on the fixed shell 1 <= |y| <= 2, where the field is k y / |y|^2. -/
noncomputable section
open MeasureTheory Metric Filter Topology Set
open scoped ContDiff
namespace FEX6.V
open Astra63.Gap (Space)
open FEX1 (Test)

/-! ### small helpers, as in FEX4 and FEX5 -/


/-- a smooth step: 1 up to t = 1, 0 from t = 4 on -/
def st (t : ℝ) : ℝ := Real.smoothTransition ((4 - t) / 3)

lemma st_smooth : ContDiff ℝ ∞ st := Real.smoothTransition.contDiff.comp ((contDiff_const.sub contDiff_id).div_const 3)
lemma st_nn (t : ℝ) : 0 ≤ st t := Real.smoothTransition.nonneg _
lemma st_le (t : ℝ) : st t ≤ 1 := Real.smoothTransition.le_one _
lemma st_one {t : ℝ} (h : t ≤ 1) : st t = 1 := Real.smoothTransition.one_of_one_le (by linarith)
lemma st_zero {t : ℝ} (h : 4 ≤ t) : st t = 0 := Real.smoothTransition.zero_of_nonpos (by linarith)

lemma st_deriv : ∃ L : ℝ, 0 ≤ L ∧ ∀ t, |deriv st t| ≤ L ∧ (t < 1 → deriv st t = 0) ∧ (4 < t → deriv st t = 0) := by
  have hc : Continuous (deriv st) := st_smooth.continuous_deriv (by simp)
  have h1 : ∀ t, t < 1 → deriv st t = 0 := fun t ht => by
    have : st =ᶠ[𝓝 t] fun _ => (1 : ℝ) := by filter_upwards [Iio_mem_nhds ht] with s hs using st_one (le_of_lt hs)
    rw [this.deriv_eq]; simp
  have h4 : ∀ t, 4 < t → deriv st t = 0 := fun t ht => by
    have : st =ᶠ[𝓝 t] fun _ => (0 : ℝ) := by filter_upwards [Ioi_mem_nhds ht] with s hs using st_zero (le_of_lt hs)
    rw [this.deriv_eq]; simp
  obtain ⟨L, hL⟩ := (isCompact_Icc (a := (1 : ℝ)) (b := 4)).exists_bound_of_continuousOn hc.continuousOn
  refine ⟨max L 0, le_max_right _ _, fun t => ⟨?_, h1 t, h4 t⟩⟩
  rcases lt_or_ge t 1 with h | h
  · simp [h1 t h]
  rcases lt_or_ge 4 t with h' | h'
  · simp [h4 t h']
  · exact (hL t ⟨h, h'⟩).trans (le_max_left _ _)

lemma grad_continuous {v : Space → ℝ} (h : ContDiff ℝ 1 v) : Continuous fun x => gradient (𝕜 := ℝ) v x :=
  (InnerProductSpace.toDual ℝ Space).symm.continuous.comp (h.continuous_fderiv (by simp))

lemma eq_of_continuous {g g' : Space → Space} (h : Continuous g) (h' : Continuous g') (e : g' =ᵐ[volume] g) : g' = g :=
  (Continuous.ae_eq_iff_eq volume h' h).1 e

lemma inn (x y : Space) : inner ℝ x y = x 0 * y 0 + x 1 * y 1 + x 2 * y 2 := by
  rw [PiLp.inner_apply, Fin.sum_univ_three]; simp; ring

/-! ### the law's energy in one variable -/

/-- d = 2 c / a0^2 -/
def dd (K : SOB1.Coef) : ℝ := 2 * K.c / K.a0 ^ 2
lemma dd_pos (K : SOB1.Coef) : 0 < dd K := by unfold dd; positivity [K.c_pos, K.a0_pos]

/-- a function that starts at 0 and never falls is never negative -/
lemma from_zero {f f' : ℝ → ℝ} (h0 : f 0 = 0) (hd : ∀ s, 0 ≤ s → HasDerivAt f (f' s) s) (hp : ∀ s, 0 ≤ s → 0 ≤ f' s) {s : ℝ} (hs : 0 ≤ s) : 0 ≤ f s := by
  have hm : MonotoneOn f (Ici 0) := by
    apply monotoneOn_of_deriv_nonneg (convex_Ici 0) (fun x hx => (hd x hx).continuousAt.continuousWithinAt)
    · intro x hx; rw [interior_Ici] at hx; exact (hd x (le_of_lt hx)).differentiableAt.differentiableWithinAt
    · intro x hx; rw [interior_Ici] at hx; rw [(hd x (le_of_lt hx)).deriv]; exact hp x (le_of_lt hx)
  rw [← h0]; exact hm (mem_Ici.2 le_rfl) hs hs

lemma fB_up {s : ℝ} (hs : 0 ≤ s) : DRV1.LAT.fB s ≤ 2 / 3 * s ^ 3 := by
  have := from_zero (f := fun s => 2 / 3 * s ^ 3 - DRV1.LAT.fB s) (f' := fun s => 2 * s ^ 2 - (2 * s - 2 + 2 / (1 + s))) (by simp [DRV1.LAT.fB])
    (fun s hs => (((hasDerivAt_pow 3 s).const_mul (2 / 3)).sub (DRV1.LAT.fB_hasDeriv (by linarith))).congr_deriv (by norm_num; ring))
    (fun s hs => by
      have h1 : 0 < 1 + s := by linarith
      have e : 2 * s ^ 2 - (2 * s - 2 + 2 / (1 + s)) = 2 * s ^ 3 / (1 + s) := by field_simp; ring
      rw [e]; positivity) hs
  linarith

lemma fB_down {s : ℝ} (hs : 0 ≤ s) : 2 / 3 * s ^ 3 - s ^ 4 / 2 ≤ DRV1.LAT.fB s := by
  have := from_zero (f := fun s => DRV1.LAT.fB s - (2 / 3 * s ^ 3 - 1 / 2 * s ^ 4)) (f' := fun s => (2 * s - 2 + 2 / (1 + s)) - (2 * s ^ 2 - 2 * s ^ 3))
    (by simp [DRV1.LAT.fB])
    (fun s hs => ((DRV1.LAT.fB_hasDeriv (by linarith)).sub (((hasDerivAt_pow 3 s).const_mul (2 / 3)).sub ((hasDerivAt_pow 4 s).const_mul (1 / 2)))).congr_deriv
      (by norm_num; ring))
    (fun s hs => by
      have h1 : 0 < 1 + s := by linarith
      have e : (2 * s - 2 + 2 / (1 + s)) - (2 * s ^ 2 - 2 * s ^ 3) = 2 * s ^ 4 / (1 + s) := by field_simp; ring
      rw [e]; positivity) hs
  linarith

/-- three times the energy less flux times field, in the variable s = |w|/a0 -/
lemma ex_deriv {s : ℝ} (hs : 0 ≤ s) : HasDerivAt (fun s => 3 * DRV1.LAT.fB s - 2 * s ^ 3 / (1 + s)) (2 * s ^ 3 / (1 + s) ^ 2) s := by
  have h1 : 0 < 1 + s := by linarith
  refine (((DRV1.LAT.fB_hasDeriv (by linarith)).const_mul 3).sub (((hasDerivAt_pow 3 s).const_mul 2).div ((hasDerivAt_id s).const_add 1) h1.ne')).congr_deriv ?_
  simp only [id]; field_simp; push_cast; ring

lemma ex_nn {s : ℝ} (hs : 0 ≤ s) : 0 ≤ 3 * DRV1.LAT.fB s - 2 * s ^ 3 / (1 + s) :=
  from_zero (f := fun s => 3 * DRV1.LAT.fB s - 2 * s ^ 3 / (1 + s)) (by simp [DRV1.LAT.fB]) (fun s hs => ex_deriv hs) (fun s hs => by positivity) hs

lemma ex_le {s : ℝ} (hs : 0 ≤ s) : 3 * DRV1.LAT.fB s - 2 * s ^ 3 / (1 + s) ≤ s ^ 4 / 2 := by
  have := from_zero (f := fun s => 1 / 2 * s ^ 4 - (3 * DRV1.LAT.fB s - 2 * s ^ 3 / (1 + s))) (by simp [DRV1.LAT.fB])
    (fun s hs => ((hasDerivAt_pow 4 s).const_mul (1 / 2)).sub (ex_deriv hs))
    (fun s hs => by
      have h1 : 0 < 1 + s := by linarith
      have : 2 * s ^ 3 / (1 + s) ^ 2 ≤ 2 * s ^ 3 := div_le_self (by positivity) (by nlinarith)
      norm_num; linarith) hs
  linarith

/-! ### the same for the vector w -/

lemma Pf_s (K : SOB1.Coef) (w : Space) : K.Pf w = K.c * DRV1.LAT.fB (‖w‖ / K.a0) := by unfold SOB1.Coef.Pf; rw [K.norm_scale]

lemma Df_s (K : SOB1.Coef) (w : Space) : K.Df w = (dd K * (‖w‖ / (K.a0 + ‖w‖))) • w := FEX1.A23.Df_eq K w

lemma Pf_up (K : SOB1.Coef) (w : Space) : K.Pf w ≤ dd K / (3 * K.a0) * ‖w‖ ^ 3 := by
  have ha := K.a0_pos
  rw [Pf_s]
  refine (mul_le_mul_of_nonneg_left (fB_up (by positivity)) K.c_pos.le).trans (le_of_eq ?_)
  unfold dd; field_simp

lemma Pf_down (K : SOB1.Coef) (w : Space) : dd K / (3 * K.a0) * ‖w‖ ^ 3 - dd K / (4 * K.a0 ^ 2) * ‖w‖ ^ 4 ≤ K.Pf w := by
  have ha := K.a0_pos
  rw [Pf_s]
  refine (le_of_eq ?_).trans (mul_le_mul_of_nonneg_left (fB_down (by positivity)) K.c_pos.le)
  unfold dd; field_simp; ring

lemma Df_up (K : SOB1.Coef) (w : Space) : ‖K.Df w‖ ≤ dd K / K.a0 * ‖w‖ ^ 2 := by
  have ha := K.a0_pos; have hd := dd_pos K; have hw := norm_nonneg w
  rw [Df_s, norm_smul, Real.norm_of_nonneg (by positivity)]
  have : ‖w‖ / (K.a0 + ‖w‖) ≤ ‖w‖ / K.a0 := div_le_div_of_nonneg_left hw ha (by linarith)
  calc dd K * (‖w‖ / (K.a0 + ‖w‖)) * ‖w‖ ≤ dd K * (‖w‖ / K.a0) * ‖w‖ := by gcongr
    _ = _ := by ring

lemma ex_s (K : SOB1.Coef) (w : Space) : 3 * K.Pf w - inner ℝ (K.Df w) w = K.c * (3 * DRV1.LAT.fB (‖w‖ / K.a0) - 2 * (‖w‖ / K.a0) ^ 3 / (1 + ‖w‖ / K.a0)) := by
  have ha := K.a0_pos; have hw := norm_nonneg w
  have h1 : 0 < K.a0 + ‖w‖ := by linarith
  rw [Pf_s, Df_s, real_inner_smul_left, real_inner_self_eq_norm_sq]
  unfold dd
  have : 1 + ‖w‖ / K.a0 = (K.a0 + ‖w‖) / K.a0 := by field_simp
  rw [this]; field_simp

lemma exc_nn (K : SOB1.Coef) (w : Space) : 0 ≤ 3 * K.Pf w - inner ℝ (K.Df w) w := by
  rw [ex_s]; exact mul_nonneg K.c_pos.le (ex_nn (by have := K.a0_pos; positivity))

lemma exc_le (K : SOB1.Coef) (w : Space) : 3 * K.Pf w - inner ℝ (K.Df w) w ≤ dd K / (4 * K.a0 ^ 2) * ‖w‖ ^ 4 := by
  have ha := K.a0_pos
  rw [ex_s]
  refine (mul_le_mul_of_nonneg_left (ex_le (by positivity)) K.c_pos.le).trans (le_of_eq ?_)
  unfold dd; field_simp; ring

/-! ### the round cutoff -/

/-- 1 on the ball of radius R, 0 outside the ball of radius 2R -/
def cut (R : ℝ) (x : Space) : ℝ := st (‖R⁻¹ • x‖ ^ 2)
/-- the slope of the cutoff: its gradient at x is a(x/R) x / R^2 -/
def a (y : Space) : ℝ := 2 * deriv st (‖y‖ ^ 2)

lemma a_cont : Continuous a := continuous_const.mul ((st_smooth.continuous_deriv (by simp)).comp (continuous_norm.pow 2))
lemma a_in {y : Space} (h : ‖y‖ < 1) : a y = 0 := by
  obtain ⟨L, -, hL⟩ := st_deriv
  unfold a; rw [(hL _).2.1 (by nlinarith [norm_nonneg y]), mul_zero]
lemma a_out {y : Space} (h : 2 < ‖y‖) : a y = 0 := by
  obtain ⟨L, -, hL⟩ := st_deriv
  unfold a; rw [(hL _).2.2 (by nlinarith), mul_zero]

lemma cut_smooth (R : ℝ) : ContDiff ℝ ∞ (cut R) := st_smooth.comp ((contDiff_const_smul _).norm_sq ℝ)
lemma cut_nn (R : ℝ) (x : Space) : 0 ≤ cut R x := st_nn _
lemma cut_le (R : ℝ) (x : Space) : cut R x ≤ 1 := st_le _
lemma cut_one {R : ℝ} (hR : 0 < R) {x : Space} (h : ‖x‖ ≤ R) : cut R x = 1 := by
  apply st_one
  rw [norm_smul, Real.norm_of_nonneg (by positivity)]
  have : R⁻¹ * ‖x‖ ≤ 1 := by rw [inv_mul_le_iff₀ hR]; linarith
  exact pow_le_one₀ (by positivity) this
lemma cut_zero {R : ℝ} (hR : 0 < R) {x : Space} (h : 2 * R < ‖x‖) : cut R x = 0 := by
  apply st_zero
  rw [norm_smul, Real.norm_of_nonneg (by positivity)]
  have : 2 ≤ R⁻¹ * ‖x‖ := by rw [le_inv_mul_iff₀ hR]; linarith
  nlinarith
lemma cut_supp {R : ℝ} (hR : 0 < R) : HasCompactSupport (cut R) :=
  HasCompactSupport.intro (isCompact_closedBall 0 (2 * R)) fun x hx => cut_zero hR (by simpa using hx)
lemma slope_supp {R : ℝ} (hR : 0 < R) : HasCompactSupport (fun x : Space => a (R⁻¹ • x)) :=
  HasCompactSupport.intro (isCompact_closedBall 0 (2 * R)) fun x hx => a_out (by
    rw [mem_closedBall_zero_iff, not_le] at hx
    rw [norm_smul, Real.norm_of_nonneg (by positivity), lt_inv_mul_iff₀ hR]; linarith)

/-- the test function (s + e.x) cut_R and its gradient -/
def tst (R s : ℝ) (e : Space) (x : Space) : ℝ := (s + inner ℝ e x) * cut R x

lemma tst_test {R : ℝ} (hR : 0 < R) (s : ℝ) (e : Space) : Test (tst R s e) :=
  ⟨(contDiff_const.add (contDiff_const.inner ℝ contDiff_id)).mul (cut_smooth R), (cut_supp hR).mul_left⟩

lemma tst_grad (R s : ℝ) (e x v : Space) : inner ℝ v (gradient (𝕜 := ℝ) (tst R s e) x) =
    cut R x * inner ℝ v e + (R⁻¹ ^ 2 * a (R⁻¹ • x)) * ((s + inner ℝ e x) * inner ℝ v x) := by
  have h1 : HasFDerivAt (fun x : Space => s + inner ℝ e x) (innerSL ℝ e) x := ((innerSL ℝ e).hasFDerivAt).const_add s
  have h2 : HasFDerivAt (fun x : Space => ‖R⁻¹ • x‖ ^ 2) ((R⁻¹ ^ 2) • (2 • innerSL ℝ x)) x := by
    have : (fun x : Space => ‖R⁻¹ • x‖ ^ 2) = fun x => R⁻¹ ^ 2 * ‖x‖ ^ 2 := by
      funext x; rw [norm_smul, mul_pow, Real.norm_eq_abs, sq_abs]
    rw [this]; exact ((hasStrictFDerivAt_norm_sq x).hasFDerivAt).const_mul _
  have h3 : HasFDerivAt (cut R) (deriv st (‖R⁻¹ • x‖ ^ 2) • ((R⁻¹ ^ 2) • (2 • innerSL ℝ x))) x :=
    ((st_smooth.differentiable (by simp) _).hasDerivAt).comp_hasFDerivAt x h2
  have h4 : HasFDerivAt (fun x => (s + inner ℝ e x) * cut R x) _ x := h1.mul h3
  rw [real_inner_comm, FEX1.B.grad_inner, show tst R s e = fun x => (s + inner ℝ e x) * cut R x from rfl, HasFDerivAt.fderiv h4]
  simp only [_root_.add_apply, _root_.smul_apply, innerSL_apply_apply, smul_eq_mul, nsmul_eq_mul]
  rw [real_inner_comm e v, real_inner_comm x v]
  unfold a; push_cast; ring

/-! ### two changes of variables -/

/-- x = R y -/
lemma rescale {R : ℝ} (hR : 0 < R) (H : Space → ℝ) : (∫ x, (R⁻¹ ^ 2 * a (R⁻¹ • x)) * H x) = ∫ y, a y * (R * H (R • y)) := by
  have h := Measure.integral_comp_smul_of_nonneg (volume : Measure Space) (fun x => (R⁻¹ ^ 2 * a (R⁻¹ • x)) * H x) R (hR := hR.le)
  have h3 : Module.finrank ℝ Space = 3 := by simp [Space]
  rw [h3, smul_eq_mul, eq_inv_mul_iff_mul_eq₀ (by positivity), ← integral_const_mul] at h
  rw [← h]
  congr 1; funext y
  rw [smul_smul, inv_mul_cancel₀ hR.ne', one_smul]; field_simp

/-- limits on the fixed shell 1 <= |y| <= 2 -/
lemma shell {F : ℝ → Space → ℝ} {L : Space → ℝ} {C R0 : ℝ} (hF : ∀ R, Continuous (F R)) (hb : ∀ R, R0 ≤ R → ∀ y, 1 ≤ ‖y‖ → ‖y‖ ≤ 2 → |F R y| ≤ C)
    (hl : ∀ y, 1 ≤ ‖y‖ → Tendsto (fun R => F R y) atTop (𝓝 (L y))) : Tendsto (fun R => ∫ y, a y * F R y) atTop (𝓝 (∫ y, a y * L y)) := by
  have hs : HasCompactSupport a := HasCompactSupport.intro (isCompact_closedBall 0 2) fun x hx => a_out (by simpa using hx)
  apply tendsto_integral_filter_of_dominated_convergence (fun y => |a y| * C)
  · exact Eventually.of_forall fun R => (a_cont.mul (hF R)).aestronglyMeasurable
  · filter_upwards [eventually_ge_atTop R0] with R hR
    refine Eventually.of_forall fun y => ?_
    rw [Real.norm_eq_abs, abs_mul]
    rcases lt_or_ge ‖y‖ 1 with h | h
    · simp [a_in h]
    rcases lt_or_ge 2 ‖y‖ with h' | h'
    · simp [a_out h']
    exact mul_le_mul_of_nonneg_left (hb R hR y h h') (abs_nonneg _)
  · exact (a_cont.abs.integrable_of_hasCompactSupport hs.norm).mul_const C
  · refine Eventually.of_forall fun y => ?_
    rcases lt_or_ge ‖y‖ 1 with h | h
    · simp [a_in h]
    exact (hl y h).const_mul _

/-- the one explicit integral: the slope of the cutoff over |y| gives -4 pi -/
lemma slope_int : (∫ y : Space, a y * ‖y‖⁻¹) = -(4 * Real.pi) := by
  have h := integral_fun_norm_addHaar (volume : Measure Space) (fun r : ℝ => 2 * deriv st (r ^ 2) * r⁻¹)
  have h3 : Module.finrank ℝ Space = 3 := by simp [Space]
  have hv : (volume : Measure Space).real (ball 0 1) = Real.pi * 4 / 3 := by
    unfold Measure.real; rw [show (volume : Measure Space) (ball 0 1) = _ from EuclideanSpace.volume_ball_fin_three 0 1]
    rw [ENNReal.ofReal_one, one_pow, one_mul, ENNReal.toReal_ofReal (by positivity)]
  have h1 : (∫ r in Ioi (0 : ℝ), r ^ (3 - 1) • (2 * deriv st (r ^ 2) * r⁻¹)) = ∫ r in Ioi (0 : ℝ), deriv st (r ^ 2) * (2 * r) := by
    apply setIntegral_congr_fun measurableSet_Ioi
    intro r hr
    have : r ≠ 0 := ne_of_gt hr
    simp only [smul_eq_mul]; field_simp
  have hd : ∀ r : ℝ, HasDerivAt (fun r => st (r ^ 2)) (deriv st (r ^ 2) * (2 * r)) r := fun r => by
    have h := ((st_smooth.differentiable (by simp) (r ^ 2)).hasDerivAt).comp r (hasDerivAt_pow 2 r)
    refine h.congr_deriv (by norm_num)
  have hc : Continuous fun r : ℝ => deriv st (r ^ 2) * (2 * r) :=
    ((st_smooth.continuous_deriv (by simp)).comp (continuous_id.pow 2)).mul (continuous_const.mul continuous_id)
  have hcs : HasCompactSupport fun r : ℝ => deriv st (r ^ 2) * (2 * r) :=
    HasCompactSupport.intro (isCompact_closedBall (0 : ℝ) 2) fun r hr => by
      obtain ⟨L, -, hL⟩ := st_deriv
      rw [mem_closedBall_zero_iff, not_le, Real.norm_eq_abs] at hr
      rw [(hL _).2.2 (by rw [← sq_abs]; nlinarith), zero_mul]
  have h2 : (∫ r in Ioi (0 : ℝ), deriv st (r ^ 2) * (2 * r)) = 0 - st (0 ^ 2) := by
    apply integral_Ioi_of_hasDerivAt_of_tendsto' (fun r _ => hd r) (hc.integrable_of_hasCompactSupport hcs).integrableOn
    apply tendsto_const_nhds.congr'
    filter_upwards [eventually_ge_atTop (2 : ℝ)] with r hr
    exact (st_zero (by nlinarith)).symm
  rw [show (∫ y : Space, a y * ‖y‖⁻¹) = ∫ y : Space, (fun r : ℝ => 2 * deriv st (r ^ 2) * r⁻¹) ‖y‖ from rfl, h, h3, h1, h2, hv, st_one (by norm_num)]
  simp; ring

/-! ### the field far out, seen at scale R -/

/-- far away |x| |g x| stays below a constant -/
lemma far {g : Space → Space} {k : ℝ} (h : Tendsto (fun x : Space => ‖x‖ • g x - k • (‖x‖⁻¹ • x)) (cocompact Space) (𝓝 0)) :
    ∃ A R0 : ℝ, 0 ≤ A ∧ 1 ≤ R0 ∧ ∀ x : Space, R0 ≤ ‖x‖ → ‖x‖ * ‖g x‖ ≤ A := by
  have h1 : ∀ᶠ x in cocompact Space, ‖‖x‖ • g x - k • (‖x‖⁻¹ • x)‖ < 1 := by
    have := h.norm; rw [norm_zero] at this; exact this.eventually (gt_mem_nhds one_pos)
  rw [← Metric.cobounded_eq_cocompact, ← comap_norm_atTop, eventually_comap] at h1
  obtain ⟨R, hR⟩ := eventually_atTop.1 h1
  refine ⟨|k| + 1, max R 1, by positivity, le_max_right _ _, fun x hx => ?_⟩
  have h2 := hR ‖x‖ (le_trans (le_max_left _ _) hx) x rfl
  have hx0 : 0 < ‖x‖ := lt_of_lt_of_le one_pos (le_trans (le_max_right _ _) hx)
  have h3 : ‖k • (‖x‖⁻¹ • x)‖ = |k| := by
    rw [norm_smul, norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ hx0.ne', mul_one, Real.norm_eq_abs]
  have h4 := norm_sub_norm_le (‖x‖ • g x) (k • (‖x‖⁻¹ • x))
  rw [h3, norm_smul, norm_norm] at h4
  linarith

/-- R g(R y) settles to k y / |y|^2 -/
lemma lim_G {g : Space → Space} {k : ℝ} (h : Tendsto (fun x : Space => ‖x‖ • g x - k • (‖x‖⁻¹ • x)) (cocompact Space) (𝓝 0)) {y : Space} (hy : y ≠ 0) :
    Tendsto (fun R : ℝ => R • g (R • y)) atTop (𝓝 ((k * ‖y‖⁻¹ ^ 2) • y)) := by
  have hy0 : 0 < ‖y‖ := norm_pos_iff.2 hy
  have h1 : Tendsto (fun R : ℝ => R • y) atTop (cocompact Space) := by
    rw [← Metric.cobounded_eq_cocompact, ← tendsto_norm_atTop_iff_cobounded]
    refine (tendsto_id.atTop_mul_const hy0).congr' ?_
    filter_upwards [eventually_ge_atTop (0 : ℝ)] with R hR
    rw [norm_smul, Real.norm_of_nonneg hR]; rfl
  have h2 := ((h.comp h1).add_const (k • (‖y‖⁻¹ • y))).const_smul (‖y‖⁻¹)
  have e : ‖y‖⁻¹ • ((0 : Space) + k • (‖y‖⁻¹ • y)) = (k * ‖y‖⁻¹ ^ 2) • y := by
    rw [zero_add, smul_smul, smul_smul]; congr 1; ring
  rw [e] at h2
  refine h2.congr' ?_
  filter_upwards [eventually_gt_atTop (0 : ℝ)] with R hR
  have e2 : ‖R • y‖⁻¹ • (R • y) = ‖y‖⁻¹ • y := by
    rw [norm_smul, Real.norm_of_nonneg hR.le, smul_smul]; congr 1; field_simp
  simp only [Function.comp]
  rw [e2, sub_add_cancel, norm_smul, Real.norm_of_nonneg hR.le, smul_smul]
  congr 1; field_simp

/-- so R^2 times the flux settles too -/
lemma lim_V (K : SOB1.Coef) {γ : ℝ → Space} {G : Space} (h : Tendsto (fun R : ℝ => R • γ R) atTop (𝓝 G)) :
    Tendsto (fun R : ℝ => R ^ 2 • K.Df (γ R)) atTop (𝓝 ((dd K / K.a0 * ‖G‖) • G)) := by
  have ha := K.a0_pos
  have h1 : Tendsto (fun R : ℝ => dd K * (‖R • γ R‖ / (K.a0 + R⁻¹ * ‖R • γ R‖))) atTop (𝓝 (dd K * (‖G‖ / (K.a0 + 0 * ‖G‖)))) :=
    (h.norm.div ((tendsto_inv_atTop_zero.mul h.norm).const_add _) (by simp [ha.ne'])).const_mul _
  have h2 := h1.smul h
  rw [show dd K * (‖G‖ / (K.a0 + 0 * ‖G‖)) = dd K / K.a0 * ‖G‖ by rw [zero_mul, add_zero]; ring] at h2
  refine h2.congr' ?_
  filter_upwards [eventually_gt_atTop (0 : ℝ)] with R hR
  have hw := norm_nonneg (γ R)
  have : 0 < K.a0 + ‖γ R‖ := by linarith
  rw [Df_s, norm_smul, Real.norm_of_nonneg hR.le, inv_mul_cancel_left₀ hR.ne', smul_smul, smul_smul]
  congr 1; field_simp

/-- and R^3 times the energy -/
lemma lim_P (K : SOB1.Coef) {γ : ℝ → Space} {G : Space} (h : Tendsto (fun R : ℝ => R • γ R) atTop (𝓝 G)) :
    Tendsto (fun R : ℝ => R ^ 3 * K.Pf (γ R)) atTop (𝓝 (dd K / (3 * K.a0) * ‖G‖ ^ 3)) := by
  have ha := K.a0_pos
  have up : Tendsto (fun R : ℝ => dd K / (3 * K.a0) * ‖R • γ R‖ ^ 3) atTop (𝓝 (dd K / (3 * K.a0) * ‖G‖ ^ 3)) := (h.norm.pow 3).const_mul _
  have dn : Tendsto (fun R : ℝ => dd K / (3 * K.a0) * ‖R • γ R‖ ^ 3 - R⁻¹ * (dd K / (4 * K.a0 ^ 2) * ‖R • γ R‖ ^ 4)) atTop (𝓝 (dd K / (3 * K.a0) * ‖G‖ ^ 3)) := by
    have := up.sub (tendsto_inv_atTop_zero.mul ((h.norm.pow 4).const_mul (dd K / (4 * K.a0 ^ 2))))
    rwa [zero_mul, sub_zero] at this
  refine tendsto_of_tendsto_of_tendsto_of_le_of_le' dn up ?_ ?_
  · filter_upwards [eventually_gt_atTop (0 : ℝ)] with R hR
    have := mul_le_mul_of_nonneg_left (Pf_down K (γ R)) (pow_nonneg hR.le 3)
    refine (le_of_eq ?_).trans this
    rw [norm_smul, Real.norm_of_nonneg hR.le]; field_simp
  · filter_upwards [eventually_gt_atTop (0 : ℝ)] with R hR
    have := mul_le_mul_of_nonneg_left (Pf_up K (γ R)) (pow_nonneg hR.le 3)
    refine this.trans (le_of_eq ?_)
    rw [norm_smul, Real.norm_of_nonneg hR.le]; ring

/-- the stress of the field w, taken along e and v -/
def T (K : SOB1.Coef) (w e v : Space) : ℝ := K.Pf w * inner ℝ v e - inner ℝ w v * inner ℝ (K.Df w) e

lemma T_cont (K : SOB1.Coef) {p q r : Space → Space} (hp : Continuous p) (hq : Continuous q) (hr : Continuous r) : Continuous fun x => T K (p x) (q x) (r x) :=
  ((K.Pf_continuous.comp hp).mul (hr.inner hq)).sub ((hp.inner hr).mul ((K.Df_continuous.comp hp).inner hq))

/-- the stress far out in the scaled variable: R^3 T(g(Ry)) -/
def Q (K : SOB1.Coef) (g : Space → Space) (R : ℝ) (y v : Space) : ℝ := R ^ 3 * T K (g (R • y)) y v

lemma Q_cont (K : SOB1.Coef) {g : Space → Space} (hg : Continuous g) (R : ℝ) {v : Space → Space} (hv : Continuous v) : Continuous fun y => Q K g R y (v y) :=
  continuous_const.mul (T_cont K (hg.comp (continuous_const_smul R)) continuous_id hv)

lemma T_smul (K : SOB1.Coef) (w y v : Space) (R : ℝ) : T K w (R • y) v = R * T K w y v := by
  unfold T; rw [real_inner_smul_right, real_inner_smul_right]; ring

/-- the limit of Q -/
def Q0 (K : SOB1.Coef) (G y v : Space) : ℝ := dd K / (3 * K.a0) * ‖G‖ ^ 3 * inner ℝ v y - inner ℝ G v * (dd K / K.a0 * ‖G‖ * inner ℝ G y)

lemma Q_lim (K : SOB1.Coef) {g : Space → Space} {k : ℝ} (h : Tendsto (fun x : Space => ‖x‖ • g x - k • (‖x‖⁻¹ • x)) (cocompact Space) (𝓝 0))
    {y : Space} (hy : 1 ≤ ‖y‖) (v : Space) : Tendsto (fun R => Q K g R y v) atTop (𝓝 (Q0 K ((k * ‖y‖⁻¹ ^ 2) • y) y v)) := by
  have hy0 : y ≠ 0 := by rintro rfl; norm_num at hy
  have h1 := lim_G h hy0
  have h2 := ((lim_P K h1).mul_const (inner ℝ v y)).sub ((h1.inner (tendsto_const_nhds (x := v))).mul ((lim_V K h1).inner (tendsto_const_nhds (x := y))))
  rw [real_inner_smul_left ((k * ‖y‖⁻¹ ^ 2) • y) y] at h2
  refine h2.congr fun R => ?_
  unfold Q T; rw [real_inner_smul_left, real_inner_smul_left]; ring

lemma Q_bound (K : SOB1.Coef) {g : Space → Space} {A R0 : ℝ} (hA : 0 ≤ A) (h0 : 1 ≤ R0) (h : ∀ x : Space, R0 ≤ ‖x‖ → ‖x‖ * ‖g x‖ ≤ A) :
    ∃ B : ℝ, 0 ≤ B ∧ ∀ R, R0 ≤ R → ∀ y v : Space, 1 ≤ ‖y‖ → |Q K g R y v| ≤ B * (‖v‖ * ‖y‖) := by
  have ha := K.a0_pos; have hd := dd_pos K
  refine ⟨dd K / (3 * K.a0) * A ^ 3 + A * (dd K / K.a0 * A ^ 2), by positivity, fun R hR y v hy => ?_⟩
  have hR0 : 0 < R := by linarith
  have hw := norm_nonneg (g (R • y))
  have hG : R * ‖g (R • y)‖ ≤ A := by
    have e : ‖R • y‖ = R * ‖y‖ := by rw [norm_smul, Real.norm_of_nonneg hR0.le]
    have h1 := h (R • y) (by rw [e]; nlinarith)
    rw [e] at h1
    have : R * ‖g (R • y)‖ ≤ R * ‖y‖ * ‖g (R • y)‖ := by nlinarith [mul_nonneg hR0.le hw]
    linarith
  have hP : |R ^ 3 * K.Pf (g (R • y))| ≤ dd K / (3 * K.a0) * A ^ 3 := by
    rw [abs_of_nonneg (mul_nonneg (by positivity) (K.Pf_nonneg _))]
    calc _ ≤ R ^ 3 * (dd K / (3 * K.a0) * ‖g (R • y)‖ ^ 3) := mul_le_mul_of_nonneg_left (Pf_up K _) (by positivity)
      _ = dd K / (3 * K.a0) * (R * ‖g (R • y)‖) ^ 3 := by ring
      _ ≤ _ := by gcongr
  have hV : R ^ 2 * ‖K.Df (g (R • y))‖ ≤ dd K / K.a0 * A ^ 2 := by
    calc _ ≤ R ^ 2 * (dd K / K.a0 * ‖g (R • y)‖ ^ 2) := mul_le_mul_of_nonneg_left (Df_up K _) (by positivity)
      _ = dd K / K.a0 * (R * ‖g (R • y)‖) ^ 2 := by ring
      _ ≤ _ := by gcongr
  have e : Q K g R y v = R ^ 3 * K.Pf (g (R • y)) * inner ℝ v y - (R * inner ℝ (g (R • y)) v) * (R ^ 2 * inner ℝ (K.Df (g (R • y))) y) := by unfold Q T; ring
  have b1 : |R ^ 3 * K.Pf (g (R • y)) * inner ℝ v y| ≤ dd K / (3 * K.a0) * A ^ 3 * (‖v‖ * ‖y‖) := by
    rw [abs_mul]; exact mul_le_mul hP (abs_real_inner_le_norm _ _) (abs_nonneg _) (by positivity)
  have b2 : |R * inner ℝ (g (R • y)) v| ≤ A * ‖v‖ := by
    rw [abs_mul, abs_of_pos hR0]
    calc _ ≤ R * (‖g (R • y)‖ * ‖v‖) := mul_le_mul_of_nonneg_left (abs_real_inner_le_norm _ _) hR0.le
      _ = R * ‖g (R • y)‖ * ‖v‖ := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_right hG (norm_nonneg _)
  have b3 : |R ^ 2 * inner ℝ (K.Df (g (R • y))) y| ≤ dd K / K.a0 * A ^ 2 * ‖y‖ := by
    rw [abs_mul, abs_of_nonneg (by positivity : 0 ≤ R ^ 2)]
    calc _ ≤ R ^ 2 * (‖K.Df (g (R • y))‖ * ‖y‖) := mul_le_mul_of_nonneg_left (abs_real_inner_le_norm _ _) (by positivity)
      _ = R ^ 2 * ‖K.Df (g (R • y))‖ * ‖y‖ := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_right hV (norm_nonneg _)
  rw [e]
  refine (abs_sub _ _).trans ?_
  rw [abs_mul (R * _)]
  have b4 := mul_le_mul b2 b3 (abs_nonneg _) (by positivity)
  calc _ ≤ dd K / (3 * K.a0) * A ^ 3 * (‖v‖ * ‖y‖) + A * ‖v‖ * (dd K / K.a0 * A ^ 2 * ‖y‖) := add_le_add b1 b4
    _ = _ := by ring

/-! ### the balance of forces with the cutoff -/

/-- a body times a continuous function is integrable -/
lemma body_int {f : Space → ℝ} (hf : FEX6.Body f) {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [SecondCountableTopology E] {h : Space → E}
    (hh : Continuous h) : Integrable (fun x => f x • h x) volume := by
  obtain ⟨h1, h2, m, h3⟩ := hf
  have hK : IsCompact (tsupport f) := h2
  have i1 : IntegrableOn (fun x => f x • h x) (tsupport f) volume := by
    have := (hh.continuousOn (s := tsupport f)).integrableOn_compact (μ := volume) hK
    exact Integrable.bdd_smul this m h1.aestronglyMeasurable (Eventually.of_forall fun x => by rw [Real.norm_eq_abs]; exact h3 x)
  refine (integrableOn_iff_integrable_of_support_subset ?_).1 i1
  intro x hx
  apply subset_tsupport f
  intro h0; exact hx (by simp only [h0, zero_smul])

/-- what stands under the integral on the right -/
def I (K : SOB1.Coef) (g : Space → Space) (R s : ℝ) (e v x : Space) : ℝ :=
  cut R x * T K (g x) e v + (R⁻¹ ^ 2 * a (R⁻¹ • x)) * ((s + inner ℝ e x) * T K (g x) x v)

lemma cs_int {h j : Space → ℝ} (h1 : Continuous h) (h2 : HasCompactSupport h) (h3 : Continuous j) : Integrable (fun x => h x * j x) volume :=
  (h1.mul h3).integrable_of_hasCompactSupport h2.mul_right

lemma slope_cont (R : ℝ) : Continuous fun x : Space => R⁻¹ ^ 2 * a (R⁻¹ • x) := continuous_const.mul (a_cont.comp (continuous_const_smul _))

lemma I_int (K : SOB1.Coef) {g : Space → Space} (hg : Continuous g) {R : ℝ} (hR : 0 < R) (s : ℝ) (e v : Space) : Integrable (I K g R s e v) volume :=
  (cs_int (cut_smooth R).continuous (cut_supp hR) (T_cont K hg continuous_const continuous_const)).add
    (cs_int (slope_cont R) (slope_supp hR).mul_left ((continuous_const.add (continuous_const.inner continuous_id)).mul (T_cont K hg continuous_id continuous_const)))

/-- the balance of forces for (s + e.x) v, once the cutoff is wider than the body -/
lemma master {K : SOB1.Coef} (hS : FEX6.Stress K) (hE : FEX6.Edges K) {f : Space → ℝ} {g : Space → Space} (hf : FEX6.Body f) (hi : FEX2.Isolated K f g) (hg : Continuous g) :
    ∃ R1 : ℝ, 0 < R1 ∧ ∀ R, R1 ≤ R → ∀ (s : ℝ) (e v : Space), (∫ x, f x * ((s + inner ℝ e x) * inner ℝ (g x) v)) = ∫ x, I K g R s e v x := by
  obtain ⟨⟨u0, hu0⟩, hs, -⟩ := hi
  obtain ⟨u, hu, -, hug⟩ := hE f u0 g hf hu0 hs
  have hug' : ∀ x, gradient (𝕜 := ℝ) u x = g x := fun x => congrFun (eq_of_continuous hg (grad_continuous hu) hug) x
  obtain ⟨r, hr⟩ := (isBounded_iff_subset_closedBall (0 : Space)).1 (IsCompact.isBounded (hf.2.1 : IsCompact (tsupport f)))
  refine ⟨max r 1, by positivity, fun R hR s e v => ?_⟩
  have hR0 : 0 < R := lt_of_lt_of_le one_pos ((le_max_right _ _).trans hR)
  have h := hS f u g hf hu hug' hg hs (tst R s e) v (tst_test hR0 s e)
  have hc := (cut_smooth R).continuous
  have hlin : Continuous fun x : Space => s + inner ℝ e x := continuous_const.add (continuous_const.inner continuous_id)
  have i1 : Integrable (fun x => K.Pf (g x) * inner ℝ (gradient (𝕜 := ℝ) (tst R s e) x) v) volume := by
    have := (cs_int hc (cut_supp hR0) ((K.Pf_continuous.comp hg).mul (continuous_const (y := (inner ℝ v e : ℝ))))).add
      (cs_int (slope_cont R) (slope_supp hR0).mul_left ((K.Pf_continuous.comp hg).mul (hlin.mul (continuous_const.inner continuous_id : Continuous fun x : Space => (inner ℝ v x : ℝ)))))
    refine this.congr (Eventually.of_forall fun x => ?_)
    simp only [Pi.add_apply, Pi.mul_apply, Function.comp]
    rw [real_inner_comm v (gradient (𝕜 := ℝ) (tst R s e) x), tst_grad]; ring
  have i2 : Integrable (fun x => inner ℝ (g x) v * inner ℝ (K.Df (g x)) (gradient (𝕜 := ℝ) (tst R s e) x)) volume := by
    have := (cs_int hc (cut_supp hR0) ((hg.inner continuous_const : Continuous fun x => (inner ℝ (g x) v : ℝ)).mul
        ((K.Df_continuous.comp hg).inner continuous_const : Continuous fun x => (inner ℝ (K.Df (g x)) e : ℝ)))).add
      (cs_int (slope_cont R) (slope_supp hR0).mul_left ((hg.inner continuous_const : Continuous fun x => (inner ℝ (g x) v : ℝ)).mul
        (hlin.mul ((K.Df_continuous.comp hg).inner continuous_id : Continuous fun x => (inner ℝ (K.Df (g x)) x : ℝ)))))
    refine this.congr (Eventually.of_forall fun x => ?_)
    simp only [Pi.add_apply, Pi.mul_apply, Function.comp]
    rw [tst_grad]; ring
  rw [← integral_sub i1 i2] at h
  refine Eq.trans ?_ (h.trans ?_)
  · congr 1; funext x
    by_cases hx : f x = 0
    · simp [hx]
    · have : x ∈ closedBall (0 : Space) r := hr (subset_tsupport f hx)
      rw [mem_closedBall_zero_iff] at this
      unfold tst; rw [cut_one hR0 (this.trans ((le_max_left _ _).trans hR))]; ring
  · congr 1; funext x
    rw [real_inner_comm v (gradient (𝕜 := ℝ) (tst R s e) x), tst_grad, tst_grad]; unfold I T; ring

lemma mass_flat (K : SOB1.Coef) {M : ℝ} (hM : 0 ≤ M) : 0 ≤ FEX6.flat K M ∧ 4 * Real.pi * (dd K / K.a0) * FEX6.flat K M ^ 3 = M * FEX6.flat K M := by
  have ha := K.a0_pos; have hd := dd_pos K; have hp := Real.pi_pos
  refine ⟨Real.sqrt_nonneg _, ?_⟩
  have h : FEX6.flat K M ^ 2 = K.a0 * M / (4 * Real.pi * dd K) := Real.sq_sqrt (by change 0 ≤ K.a0 * M / (4 * Real.pi * dd K); positivity)
  rw [show FEX6.flat K M ^ 3 = FEX6.flat K M ^ 2 * FEX6.flat K M by ring, h]; field_simp

/-- the shell's share of the virial in the limit -/
lemma Q0_self (K : SOB1.Coef) {k : ℝ} (hk : 0 ≤ k) {y : Space} (hy : 1 ≤ ‖y‖) : Q0 K ((k * ‖y‖⁻¹ ^ 2) • y) y y = -(2 / 3 * (dd K / K.a0) * k ^ 3) * ‖y‖⁻¹ := by
  have hy0 : 0 < ‖y‖ := by linarith
  have ha := K.a0_pos
  unfold Q0
  rw [norm_smul, Real.norm_of_nonneg (by positivity), real_inner_smul_left, real_inner_self_eq_norm_sq]; field_simp; ring

/-- far out the stress has no turning part -/
lemma Q0_turn (K : SOB1.Coef) (κ : ℝ) (y e w : Space) : inner ℝ e y * Q0 K (κ • y) y w - inner ℝ w y * Q0 K (κ • y) y e = 0 := by
  unfold Q0; rw [real_inner_smul_left, real_inner_smul_left, real_inner_smul_left, real_inner_comm e y, real_inner_comm w y]; ring

/-- the excess of a field that falls as 1/|x| is integrable -/
lemma exc_int (K : SOB1.Coef) {g : Space → Space} (hg : Continuous g) {A R0 : ℝ} (h0 : 1 ≤ R0) (h : ∀ x : Space, R0 ≤ ‖x‖ → ‖x‖ * ‖g x‖ ≤ A) :
    Integrable (fun x => FEX6.excess K (g x)) volume := by
  have ha := K.a0_pos; have hd := dd_pos K
  have hc : Continuous fun x => FEX6.excess K (g x) := (continuous_const.mul (K.Pf_continuous.comp hg)).sub ((K.Df_continuous.comp hg).inner hg)
  have h3 : Module.finrank ℝ Space = 3 := by simp [Space]
  have hi : Integrable (fun x : Space => (1 + ‖x‖) ^ (-(4 : ℝ))) volume := integrable_one_add_norm (by rw [h3]; norm_num)
  refine hc.locallyIntegrable.integrable_of_isBigO_cocompact (g := fun x : Space => (1 + ‖x‖) ^ (-(4 : ℝ))) ?_ (hi.integrableAtFilter _)
  apply Asymptotics.IsBigO.of_bound (dd K / (4 * K.a0 ^ 2) * A ^ 4 * 16)
  rw [← Metric.cobounded_eq_cocompact, ← comap_norm_atTop, eventually_comap]
  filter_upwards [eventually_ge_atTop R0] with b hb x hx
  subst hx
  have hx1 : 1 ≤ ‖x‖ := h0.trans hb
  have hx0 : 0 < ‖x‖ := by linarith
  have e : (1 + ‖x‖) ^ (-(4 : ℝ)) = ((1 + ‖x‖) ^ 4)⁻¹ := by
    rw [Real.rpow_neg (by positivity)]; congr 1; exact_mod_cast Real.rpow_natCast (1 + ‖x‖) 4
  rw [e, Real.norm_of_nonneg (show 0 ≤ FEX6.excess K (g x) from exc_nn K (g x)), Real.norm_of_nonneg (by positivity)]
  refine (exc_le K (g x)).trans ?_
  have h4 : (‖x‖ * ‖g x‖) ^ 4 ≤ A ^ 4 := pow_le_pow_left₀ (by positivity) (h x hb) 4
  have h5 : (1 + ‖x‖) ^ 4 ≤ (2 * ‖x‖) ^ 4 := pow_le_pow_left₀ (by positivity) (by linarith) 4
  have h6 : ‖g x‖ ^ 4 ≤ A ^ 4 * 16 * ((1 + ‖x‖) ^ 4)⁻¹ := by
    rw [← div_eq_mul_inv, le_div_iff₀ (by positivity)]
    calc ‖g x‖ ^ 4 * (1 + ‖x‖) ^ 4 ≤ ‖g x‖ ^ 4 * (2 * ‖x‖) ^ 4 := by gcongr
      _ = 16 * (‖x‖ * ‖g x‖) ^ 4 := by ring
      _ ≤ _ := by linarith
  calc _ ≤ dd K / (4 * K.a0 ^ 2) * (A ^ 4 * 16 * ((1 + ‖x‖) ^ 4)⁻¹) := by gcongr
    _ = _ := by ring

/-- the cutoff goes away -/
lemma cut_lim {h : Space → ℝ} (hc : Continuous h) (hi : Integrable h volume) : Tendsto (fun R => ∫ x, cut R x * h x) atTop (𝓝 (∫ x, h x)) := by
  apply tendsto_integral_filter_of_dominated_convergence (fun x => |h x|)
  · exact Eventually.of_forall fun R => ((cut_smooth R).continuous.mul hc).aestronglyMeasurable
  · refine Eventually.of_forall fun R => Eventually.of_forall fun x => ?_
    rw [Real.norm_eq_abs, abs_mul, abs_of_nonneg (cut_nn R x)]
    exact mul_le_of_le_one_left (abs_nonneg _) (cut_le R x)
  · exact hi.abs
  · refine Eventually.of_forall fun x => tendsto_const_nhds.congr' ?_
    filter_upwards [eventually_ge_atTop (max ‖x‖ 1)] with R hR
    rw [cut_one (lt_of_lt_of_le one_pos ((le_max_right _ _).trans hR)) ((le_max_left _ _).trans hR), one_mul]

end FEX6.V

open FEX6.V
open Astra63.Gap (Space)

/-- no isolated body pushes itself -/
theorem FEX6.noSelfForce (K : SOB1.Coef) (hS : FEX6.Stress K) (hE : FEX6.Edges K) (hF : FEX6.FlatFarAway K) : FEX6.NoSelfForce K := by
  intro f g hf hf0 hi hg
  have hl := hF f g hf hf0 hi hg
  obtain ⟨A, R0, hA, h0, hb⟩ := far hl
  obtain ⟨B, hB, hQ⟩ := Q_bound K hA h0 hb
  obtain ⟨R1, h1, hm⟩ := master hS hE hf hi hg
  apply ext_inner_left ℝ
  intro v
  rw [← integral_inner (body_int hf hg), inner_zero_right]
  have e : (∫ x, inner ℝ v (f x • g x)) = ∫ x, f x * ((1 + inner ℝ (0 : Space) x) * inner ℝ (g x) v) := by
    congr 1; funext x; rw [real_inner_smul_right, inner_zero_left, real_inner_comm]; ring
  rw [e]
  have lim : Tendsto (fun R : ℝ => ∫ y, a y * (R⁻¹ * Q K g R y v)) atTop (𝓝 (∫ y : Space, a y * 0)) := by
    apply shell (C := B * (‖v‖ * 2)) (R0 := R0) (fun R => continuous_const.mul (Q_cont K hg R continuous_const))
    · intro R hR y h2 h3
      have hR1 : 1 ≤ R := h0.trans hR
      change |R⁻¹ * Q K g R y v| ≤ _
      rw [abs_mul, abs_of_nonneg (by positivity : 0 ≤ R⁻¹)]
      refine (mul_le_of_le_one_left (abs_nonneg _) (inv_le_one_of_one_le₀ hR1)).trans ((hQ R hR y v h2).trans ?_)
      gcongr
    · intro y hy
      have := tendsto_inv_atTop_zero.mul (Q_lim K hl hy v)
      rwa [zero_mul] at this
  simp only [mul_zero, integral_zero] at lim
  refine tendsto_nhds_unique (tendsto_const_nhds.congr' ?_) lim
  filter_upwards [eventually_ge_atTop R1] with R hR
  have hR0 : 0 < R := h1.trans_le hR
  have e2 : I K g R 1 0 v = fun x => (R⁻¹ ^ 2 * a (R⁻¹ • x)) * T K (g x) x v := by
    funext x; unfold I
    have : T K (g x) 0 v = 0 := by unfold T; simp
    rw [this, inner_zero_left]; ring
  rw [hm R hR, e2, rescale hR0]
  congr 1; funext y
  rw [T_smul]; unfold Q; field_simp

/-- and none turns itself -/
theorem FEX6.noSelfTorque (K : SOB1.Coef) (hS : FEX6.Stress K) (hE : FEX6.Edges K) (hF : FEX6.FlatFarAway K) : FEX6.NoSelfTorque K := by
  intro f g hf hf0 hi hg i j
  have hl := hF f g hf hf0 hi hg
  obtain ⟨A, R0, hA, h0, hb⟩ := far hl
  obtain ⟨B, hB, hQ⟩ := Q_bound K hA h0 hb
  obtain ⟨R1, h1, hm⟩ := master hS hE hf hi hg
  obtain ⟨e, he⟩ : ∃ e : Space, ∀ x : Space, inner ℝ e x = x i := ⟨EuclideanSpace.single i 1, fun x => by simp [EuclideanSpace.inner_single_left]⟩
  obtain ⟨w, hw⟩ : ∃ w : Space, ∀ x : Space, inner ℝ w x = x j := ⟨EuclideanSpace.single j 1, fun x => by simp [EuclideanSpace.inner_single_left]⟩
  have hin : ∀ p q : Space, Integrable (fun x => f x * ((0 + inner ℝ p x) * inner ℝ (g x) q)) volume := fun p q =>
    body_int hf (h := fun x => (0 + inner ℝ p x) * inner ℝ (g x) q) ((continuous_const.add (continuous_const.inner continuous_id)).mul (hg.inner continuous_const))
  have e1 : (∫ x, f x * (x i * g x j - x j * g x i)) =
      (∫ x, f x * ((0 + inner ℝ e x) * inner ℝ (g x) w)) - ∫ x, f x * ((0 + inner ℝ w x) * inner ℝ (g x) e) := by
    rw [← integral_sub (hin e w) (hin w e)]
    congr 1; funext x; rw [real_inner_comm w, real_inner_comm e, he, hw, he, hw]; ring
  rw [e1]
  have lim : Tendsto (fun R : ℝ => ∫ y, a y * (inner ℝ e y * Q K g R y w - inner ℝ w y * Q K g R y e)) atTop (𝓝 (∫ y : Space, a y * 0)) := by
    apply shell (C := ‖e‖ * 2 * (B * (‖w‖ * 2)) + ‖w‖ * 2 * (B * (‖e‖ * 2))) (R0 := R0) (fun R =>
      ((continuous_const.inner continuous_id).mul (Q_cont K hg R continuous_const)).sub ((continuous_const.inner continuous_id).mul (Q_cont K hg R continuous_const)))
    · intro R hR y h2 h3
      have b : ∀ p q : Space, |inner ℝ p y * Q K g R y q| ≤ ‖p‖ * 2 * (B * (‖q‖ * 2)) := fun p q => by
        rw [abs_mul]
        exact mul_le_mul ((abs_real_inner_le_norm _ _).trans (by gcongr)) ((hQ R hR y q h2).trans (by gcongr)) (abs_nonneg _) (by positivity)
      exact (abs_sub _ _).trans (add_le_add (b e w) (b w e))
    · intro y hy
      have := ((Q_lim K hl hy w).const_mul (inner ℝ e y)).sub ((Q_lim K hl hy e).const_mul (inner ℝ w y))
      rwa [Q0_turn] at this
  simp only [mul_zero, integral_zero] at lim
  refine tendsto_nhds_unique (tendsto_const_nhds.congr' ?_) lim
  filter_upwards [eventually_ge_atTop R1] with R hR
  have hR0 : 0 < R := h1.trans_le hR
  have e2 : (fun x => I K g R 0 e w x - I K g R 0 w e x) = fun x => (R⁻¹ ^ 2 * a (R⁻¹ • x)) * (inner ℝ e x * T K (g x) x w - inner ℝ w x * T K (g x) x e) := by
    funext x; unfold I
    have : T K (g x) e w = T K (g x) w e := by
      unfold T; rw [Df_s, real_inner_smul_left, real_inner_smul_left, real_inner_comm e w]; ring
    rw [this]; ring
  rw [hm R hR, hm R hR, ← integral_sub (I_int K hg hR0 _ _ _) (I_int K hg hR0 _ _ _), e2, rescale hR0]
  congr 1; funext y
  rw [T_smul, T_smul, real_inner_smul_right, real_inner_smul_right]; unfold Q; ring

/-- the virial of an isolated body -/
theorem FEX6.virial (K : SOB1.Coef) (hS : FEX6.Stress K) (hE : FEX6.Edges K) (hF : FEX6.FlatFarAway K) : FEX6.Virial K := by
  intro f g hf hf0 hi hg
  have hl := hF f g hf hf0 hi hg
  obtain ⟨A, R0, hA, h0, hb⟩ := far hl
  obtain ⟨B, hB, hQ⟩ := Q_bound K hA h0 hb
  obtain ⟨R1, h1, hm⟩ := master hS hE hf hi hg
  have hex := exc_int K hg h0 hb
  refine ⟨hex, fun x => exc_nn K (g x), ?_⟩
  obtain ⟨hk, hkM⟩ := mass_flat K (integral_nonneg hf0 : 0 ≤ ∫ y, f y)
  set M := ∫ y, f y
  set k := FEX6.flat K M
  have hexc : Continuous fun x => FEX6.excess K (g x) := (continuous_const.mul (K.Pf_continuous.comp hg)).sub ((K.Df_continuous.comp hg).inner hg)
  let e : Fin 3 → Space := fun i => EuclideanSpace.single i 1
  have he : ∀ (i : Fin 3) (x : Space), inner ℝ (e i) x = x i := fun i x => by simp [e, EuclideanSpace.inner_single_left]
  have he' : ∀ (i : Fin 3) (x : Space), inner ℝ x (e i) = x i := fun i x => by rw [real_inner_comm, he]
  have hee : ∀ i, (inner ℝ (e i) (e i) : ℝ) = 1 := fun i => by rw [he]; simp [e]
  have e1 : (∫ x, f x * inner ℝ (g x) x) = ∑ i, ∫ x, f x * ((0 + inner ℝ (e i) x) * inner ℝ (g x) (e i)) := by
    rw [← integral_finsetSum]
    · congr 1; funext x
      simp only [he, he', Fin.sum_univ_three]; rw [inn]; ring
    · intro i _
      exact body_int hf (h := fun x => (0 + inner ℝ (e i) x) * inner ℝ (g x) (e i))
        ((continuous_const.add (continuous_const.inner continuous_id)).mul (hg.inner continuous_const))
  have lim1 : Tendsto (fun R : ℝ => ∫ y, a y * Q K g R y y) atTop (𝓝 (∫ y : Space, a y * (-(2 / 3 * (dd K / K.a0) * k ^ 3) * ‖y‖⁻¹))) := by
    apply shell (C := B * (2 * 2)) (R0 := R0) (fun R => Q_cont K hg R continuous_id)
    · intro R hR y h2 h3
      exact (hQ R hR y y h2).trans (by gcongr)
    · intro y hy
      rw [← Q0_self K hk hy]; exact Q_lim K hl hy y
  have v1 : (∫ y : Space, a y * (-(2 / 3 * (dd K / K.a0) * k ^ 3) * ‖y‖⁻¹)) = 2 / 3 * M * k := by
    have : (fun y : Space => a y * (-(2 / 3 * (dd K / K.a0) * k ^ 3) * ‖y‖⁻¹)) = fun y => -(2 / 3 * (dd K / K.a0) * k ^ 3) * (a y * ‖y‖⁻¹) := by funext y; ring
    rw [this, integral_const_mul, slope_int]; linear_combination (2 / 3) * hkM
  rw [v1] at lim1
  have lim := lim1.add (cut_lim hexc hex)
  refine tendsto_nhds_unique (tendsto_const_nhds.congr' ?_) lim
  filter_upwards [eventually_ge_atTop R1] with R hR
  have hR0 : 0 < R := h1.trans_le hR
  have e2 : (∑ i, ∫ x, I K g R 0 (e i) (e i) x) = ∫ x, ((R⁻¹ ^ 2 * a (R⁻¹ • x)) * T K (g x) x x + cut R x * FEX6.excess K (g x)) := by
    rw [← integral_finsetSum _ (fun i _ => I_int K hg hR0 _ _ _)]
    congr 1; funext x
    unfold I T FEX6.excess
    simp only [he, he', Fin.sum_univ_three]
    rw [inn x x, inn (g x) x, inn (K.Df (g x)) x, inn (K.Df (g x)) (g x)]
    have h1 : ∀ i, (e i) i = 1 := fun i => by simp [e]
    rw [h1, h1, h1]; ring
  have i1 : Integrable (fun x => (R⁻¹ ^ 2 * a (R⁻¹ • x)) * T K (g x) x x) volume :=
    cs_int (slope_cont R) (slope_supp hR0).mul_left (T_cont K hg continuous_id continuous_id)
  rw [e1, Finset.sum_congr rfl (fun i _ => hm R hR 0 (e i) (e i)), e2, integral_add i1 (cs_int (cut_smooth R).continuous (cut_supp hR0) hexc), rescale hR0]
  congr 2; funext y
  congr 1
  unfold Q T; simp only [real_inner_smul_right, real_inner_smul_left]; ring

#print axioms FEX6.noSelfForce
#print axioms FEX6.noSelfTorque
#print axioms FEX6.virial
