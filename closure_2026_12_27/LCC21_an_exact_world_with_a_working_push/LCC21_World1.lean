import LCC21_Push
/-! THE WORLD, written out: functions of the height x, and their slopes. All of it is made of sines, cosines, cut-offs max(., 0), one exponential, square roots and sums. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21.World
open LCC1
open Real (sin cos exp)

/-! ### the layers |cos x| < 1/2, and what lies between them -/
noncomputable def qq (x : ℝ) : ℝ := max (1 - 4 * cos x ^ 2) 0
noncomputable def BB (x : ℝ) : ℝ := max (4 * cos x ^ 2 - 1) 0
lemma dqq (m : ℕ) (x : ℝ) : HasDerivAt (fun x => qq x ^ (m + 2)) ((m + 2) * qq x ^ (m + 1) * (8 * cos x * sin x)) x := by
  have a : HasDerivAt (fun x => 1 - 4 * cos x ^ 2) (8 * cos x * sin x) x := (((Real.hasDerivAt_cos x).fun_pow 2).const_mul 4).const_sub 1 |>.congr_deriv (by ring)
  exact HasDerivAt.comp (h₂ := fun u : ℝ => max u 0 ^ (m + 2)) x (cut_slope m _) a
lemma cqq (m : ℕ) : ContDiff ℝ m fun x => qq x ^ (m + 1) := (cut_cd m).comp (g := fun u : ℝ => max u 0 ^ (m + 1)) (by fun_prop)
lemma qq_cont : Continuous qq := by unfold qq; fun_prop
lemma BB_cont : Continuous BB := by unfold BB; fun_prop
lemma dBB (x : ℝ) : HasDerivAt (fun x => BB x ^ 2) (-(16 * cos x * sin x * BB x)) x := by
  have a : HasDerivAt (fun x => 4 * cos x ^ 2 - 1) (-(8 * cos x * sin x)) x := (((Real.hasDerivAt_cos x).fun_pow 2).const_mul 4).sub_const 1 |>.congr_deriv (by ring)
  exact (HasDerivAt.comp (h₂ := fun u : ℝ => max u 0 ^ (0 + 2)) x (cut_slope 0 _) a).congr_deriv (by unfold BB; push_cast; ring)
lemma cBB : ContDiff ℝ 1 fun x => BB x ^ 2 := (cut_cd 1).comp (g := fun u : ℝ => max u 0 ^ (1 + 1)) (by fun_prop)
lemma qq_nn (x : ℝ) : 0 ≤ qq x := le_max_right _ _
lemma BB_nn (x : ℝ) : 0 ≤ BB x := le_max_right _ _
lemma qq_le (x : ℝ) : qq x ≤ 1 := max_le (by nlinarith [sq_nonneg (cos x)]) zero_le_one
lemma qB (x : ℝ) : qq x * BB x = 0 := by
  unfold qq BB
  rcases le_total (4 * cos x ^ 2) 1 with h | h
  · rw [max_eq_right (sub_nonpos.2 h : 4 * cos x ^ 2 - 1 ≤ 0), mul_zero]
  · rw [max_eq_right (sub_nonpos.2 h : 1 - 4 * cos x ^ 2 ≤ 0), zero_mul]

variable (c : Par) (om : ℝ)

/-! ### the slope of the clock's rate and its slopes -/
noncomputable def w0 (x : ℝ) : ℝ := om * sin x * qq x ^ 4
noncomputable def w1 (x : ℝ) : ℝ := om * (cos x * qq x ^ 4 + 32 * (cos x * sin x ^ 2) * qq x ^ 3)
noncomputable def w2 (x : ℝ) : ℝ := om * (-(sin x) * qq x ^ 4 + (96 * cos x ^ 2 * sin x - 32 * sin x ^ 3) * qq x ^ 3 + 768 * (cos x ^ 2 * sin x ^ 3) * qq x ^ 2)
lemma dw0 (x : ℝ) : HasDerivAt (w0 om) (w1 om x) x :=
  (((Real.hasDerivAt_sin x).const_mul om).fun_mul (dqq 2 x)).congr_deriv (by unfold w1; push_cast; ring)
lemma dw1 (x : ℝ) : HasDerivAt (w1 om) (w2 om x) x := by
  have a := (Real.hasDerivAt_cos x).fun_mul (dqq 2 x)
  have b := (((Real.hasDerivAt_cos x).fun_mul ((Real.hasDerivAt_sin x).fun_pow 2)).const_mul 32).fun_mul (dqq 1 x)
  exact ((a.fun_add b).const_mul om).congr_deriv (by unfold w2; push_cast; ring)
lemma cw2 : Continuous (w2 om) := by have := qq_cont; unfold w2; fun_prop
lemma cw1 : ContDiff ℝ 2 (w1 om) := by
  have a : ContDiff ℝ 2 fun x => qq x ^ 3 := cqq 2
  have b : ContDiff ℝ 2 fun x => qq x ^ 4 := (cqq 3).of_le (by norm_cast)
  unfold w1; fun_prop
lemma cw0 : ContDiff ℝ 3 (w0 om) := by
  have b : ContDiff ℝ 3 fun x => qq x ^ 4 := cqq 3
  unfold w0; fun_prop

/-! ### the clock's rate, up to the length L -/
noncomputable def bump (u : ℝ) : ℝ := max (1 - 4 * u ^ 2) 0 ^ 4
lemma bump_cont : Continuous bump := by unfold bump; fun_prop
noncomputable def HH (x : ℝ) : ℝ := om * ∫ u in (cos x)..1, bump u
noncomputable def NN (x : ℝ) : ℝ := 1 + HH om x
lemma dHH (x : ℝ) : HasDerivAt (HH om) (w0 om x) x := by
  have a : HasDerivAt (fun v => ∫ u in v..1, bump u) (-bump (cos x)) (cos x) :=
    intervalIntegral.integral_hasDerivAt_left (bump_cont.intervalIntegrable _ _) (bump_cont.stronglyMeasurableAtFilter _ _) bump_cont.continuousAt
  exact ((HasDerivAt.comp (h₂ := fun v => ∫ u in v..1, bump u) x a (Real.hasDerivAt_cos x)).const_mul om).congr_deriv (by unfold w0 bump qq; ring)
lemma dNN (x : ℝ) : HasDerivAt (NN om) (w0 om x) x := (dHH om x).const_add 1
lemma cNN : ContDiff ℝ 3 (NN om) := by
  rw [show (3 : WithTop ℕ∞) = 2 + 1 by norm_num, contDiff_succ_iff_deriv]
  refine ⟨fun x => (dNN om x).differentiableAt, fun h => absurd h (by decide), ?_⟩
  rw [show deriv (NN om) = w0 om from funext fun x => (dNN om x).deriv]; exact (cw0 om).of_le (by norm_num)
/-- how far it varies in all: 128/315 of om -/
lemma bump_all : ∫ u in (-1 : ℝ)..1, bump u = 128 / 315 := by
  have i : ∀ a b : ℝ, IntervalIntegrable bump volume a b := fun a b => bump_cont.intervalIntegrable a b
  have o : ∀ u : ℝ, 1 / 4 ≤ u ^ 2 → bump u = 0 := fun u h => by unfold bump; rw [max_eq_right (by linarith)]; norm_num
  have z1 : ∫ u in (-1 : ℝ)..(-(1 / 2)), bump u = 0 := by
    rw [intervalIntegral.integral_congr (g := fun _ => (0 : ℝ)) fun u hu => ?_]; · simp
    rw [uIcc_of_le (by norm_num)] at hu; exact o u (by nlinarith [hu.2])
  have z2 : ∫ u in (1 / 2 : ℝ)..1, bump u = 0 := by
    rw [intervalIntegral.integral_congr (g := fun _ => (0 : ℝ)) fun u hu => ?_]; · simp
    rw [uIcc_of_le (by norm_num)] at hu; exact o u (by nlinarith [hu.1])
  have z3 : ∫ u in (-(1 / 2) : ℝ)..(1 / 2), bump u = 128 / 315 := by
    have d : ∀ u : ℝ, HasDerivAt (fun u : ℝ => u - 16 / 3 * u ^ 3 + 96 / 5 * u ^ 5 - 256 / 7 * u ^ 7 + 256 / 9 * u ^ 9) ((1 - 4 * u ^ 2) ^ 4) u := fun u =>
      ((((((hasDerivAt_id u).sub ((hasDerivAt_pow 3 u).const_mul (16 / 3))).add ((hasDerivAt_pow 5 u).const_mul (96 / 5))).sub ((hasDerivAt_pow 7 u).const_mul (256 / 7))).add ((hasDerivAt_pow 9 u).const_mul (256 / 9)))).congr_deriv (by push_cast; ring)
    rw [intervalIntegral.integral_congr (g := fun u => (1 - 4 * u ^ 2) ^ 4) fun u hu => ?_, intervalIntegral.integral_eq_sub_of_hasDerivAt (fun u _ => d u) (Continuous.intervalIntegrable (by fun_prop) _ _)]
    · norm_num
    · rw [uIcc_of_le (by norm_num)] at hu
      have : u ^ 2 ≤ 1 / 4 := by nlinarith [hu.1, hu.2]
      show max (1 - 4 * u ^ 2) 0 ^ 4 = _; rw [max_eq_left (by linarith)]
  rw [← intervalIntegral.integral_add_adjacent_intervals (i (-1) (-(1 / 2))) (i _ 1), ← intervalIntegral.integral_add_adjacent_intervals (i (-(1 / 2)) (1 / 2)) (i _ 1), z1, z2, z3]; norm_num
lemma HH_bd {om : ℝ} (h : 0 ≤ om) (x : ℝ) : 0 ≤ HH om x ∧ HH om x ≤ 128 / 315 * om := by
  have b0 : ∀ u, 0 ≤ bump u := fun u => by unfold bump; positivity
  have i : ∀ a b : ℝ, IntervalIntegrable bump volume a b := fun a b => bump_cont.intervalIntegrable a b
  have a : 0 ≤ ∫ u in (cos x)..1, bump u := intervalIntegral.integral_nonneg (Real.cos_le_one x) fun u _ => b0 u
  have b : 0 ≤ ∫ u in (-1 : ℝ)..(cos x), bump u := intervalIntegral.integral_nonneg (Real.neg_one_le_cos x) fun u _ => b0 u
  have e := intervalIntegral.integral_add_adjacent_intervals (i (-1) (cos x)) (i _ 1)
  rw [bump_all] at e
  unfold HH; constructor
  · positivity
  · nlinarith

/-! ### the shape -/
noncomputable def ph (x : ℝ) : ℝ := om * cos x
noncomputable def ph1 (x : ℝ) : ℝ := -(om * sin x)
lemma dph (x : ℝ) : HasDerivAt (ph om) (ph1 om x) x := ((Real.hasDerivAt_cos x).const_mul om).congr_deriv (by unfold ph1; ring)
noncomputable def Ph (x : ℝ) : ℝ := om ^ 2 / 40 * qq x ^ 5
lemma dPh (x : ℝ) : HasDerivAt (Ph om) (w0 om x * ph om x) x := ((dqq 3 x).const_mul (om ^ 2 / 40)).congr_deriv (by unfold w0 ph; push_cast; ring)
/-- lengths along the sheets, up to L -/
noncomputable def bb (x : ℝ) : ℝ := exp (Ph om x) / NN om x
noncomputable def qh (x : ℝ) : ℝ := w0 om x * ph om x - w0 om x / NN om x
noncomputable def qh1 (x : ℝ) : ℝ := w1 om x * ph om x + w0 om x * ph1 om x - w1 om x / NN om x + w0 om x ^ 2 / NN om x ^ 2
noncomputable def r0 : ℝ := 1 / (4 + c.eps)
/-- lengths along the height, up to L, squared -/
noncomputable def EE (x : ℝ) : ℝ := (1 - c.eps * r0 c ^ 2 * (1 + 2 * w1 om x) ^ 2 - NN om x ^ 2 * ph om x ^ 2) / NN om x
noncomputable def E1 (x : ℝ) : ℝ := (-(4 * (c.eps * r0 c ^ 2) * (1 + 2 * w1 om x) * w2 om x) - 2 * NN om x * w0 om x * ph om x ^ 2 - 2 * NN om x ^ 2 * ph om x * ph1 om x - EE c om x * w0 om x) / NN om x
noncomputable def ll (x : ℝ) : ℝ := √(EE c om x)

/-! ### the push's potential and the flux -/
noncomputable def RR (x : ℝ) : ℝ := r0 c * (HH om x + w0 om x ^ 2)
noncomputable def R1 (x : ℝ) : ℝ := r0 c * w0 om x * (1 + 2 * w1 om x)
noncomputable def jj (x : ℝ) : ℝ := R1 c om x / (ll c om x * NN om x)
noncomputable def j1 (x : ℝ) : ℝ := r0 c * (w1 om x * (1 + 2 * w1 om x) + 2 * w0 om x * w2 om x) / (ll c om x * NN om x) - jj c om x * (E1 c om x / (2 * EE c om x) + w0 om x / NN om x)
noncomputable def FF (x : ℝ) : ℝ := sin x ^ 2 + BB x ^ 2
noncomputable def TT (x : ℝ) : ℝ := sin x / √(FF x)
noncomputable def T1 (x : ℝ) : ℝ := cos x * BB x * (BB x + 8 * sin x ^ 2) / (FF x * √(FF x))
noncomputable def dl : ℝ := 2 * r0 c * om
/-- the flux without its units; b^2 times it; and that one's slope -/
noncomputable def kf (x : ℝ) : ℝ := dl c om * TT x + c.eps * jj c om x
noncomputable def JJ (x : ℝ) : ℝ := bb om x ^ 2 * kf c om x
noncomputable def J1 (x : ℝ) : ℝ := 2 * bb om x ^ 2 * qh om x * kf c om x + bb om x ^ 2 * (dl c om * T1 x + c.eps * j1 c om x)

lemma FF_ge (x : ℝ) : 1 / 2 ≤ FF x := by
  have e := Real.sin_sq_add_cos_sq x
  unfold FF
  rcases le_total (1 / 2) (sin x ^ 2) with h | h
  · nlinarith [sq_nonneg (BB x)]
  · have : 1 ≤ BB x := le_max_of_le_left (by linarith)
    nlinarith [sq_nonneg (sin x)]
lemma FF_pos (x : ℝ) : 0 < FF x := lt_of_lt_of_le (by norm_num) (FF_ge x)
lemma dTT (x : ℝ) : HasDerivAt TT (T1 x) x := by
  have f := FF_pos x
  have s := Real.sqrt_pos.2 f
  have d : HasDerivAt FF (2 * sin x * cos x - 16 * cos x * sin x * BB x) x := (((Real.hasDerivAt_sin x).fun_pow 2).fun_add (dBB x)).congr_deriv (by push_cast; ring)
  refine ((Real.hasDerivAt_sin x).fun_div (d.sqrt f.ne') s.ne').congr_deriv ?_
  have q : √(FF x) ^ 2 = FF x := Real.sq_sqrt f.le
  have e : FF x = sin x ^ 2 + BB x ^ 2 := rfl
  unfold T1
  rw [div_eq_div_iff (pow_ne_zero 2 s.ne') (mul_ne_zero f.ne' s.ne')]
  field_simp
  rw [q, e]; ring
lemma cFF : ContDiff ℝ 1 FF := (by fun_prop : ContDiff ℝ 1 fun x => sin x ^ 2).add cBB
lemma cTT : ContDiff ℝ 1 TT := (Real.contDiff_sin).div (cFF.sqrt fun x => (FF_pos x).ne') fun x => (Real.sqrt_pos.2 (FF_pos x)).ne'
/-- where gravity pulls, T is a sign and has no slope -/
lemma w_T1 (x : ℝ) : w0 om x * T1 x = 0 := by
  have : qq x ^ 4 * BB x = 0 := by rw [pow_succ, mul_assoc, qB, mul_zero]
  unfold w0 T1
  rw [show om * sin x * qq x ^ 4 * (cos x * BB x * (BB x + 8 * sin x ^ 2) / (FF x * √(FF x))) = om * sin x * cos x * (BB x + 8 * sin x ^ 2) / (FF x * √(FF x)) * (qq x ^ 4 * BB x) by ring, this, mul_zero]
end LCC21.World
