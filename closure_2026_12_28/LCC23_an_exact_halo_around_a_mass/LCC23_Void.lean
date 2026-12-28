import LCC23_Ratio
/-! WHERE THERE IS NO MATTER BUT STILL A PUSH: the flux falls like 1/t^2, and the slope and the pull follow by one integral. From the size a on; Sa: the slope there; P: t^2 times the flux. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC23
open LCC1 LCC2 LCC3 LCC13 LCC21 LCC22

/-- THE SECOND RELATION FOLLOWS from the first and from the balance of weight and push -/
lemma two_of {d e : ℝ} (n : Nums e d) {S X O : ℝ → ℝ} {t S' X' O' : ℝ} (hS : HasDerivAt S S' t) (hX : HasDerivAt X X' t) (hO : HasDerivAt O O' t)
    (h1 : ∀ᶠ v in 𝓝 t, S v ^ 2 + 2 * S v * v * X v + 2 * v ^ 2 * st d e (O v) = 1) (b : (X t - S') * X t = (2 * O t + t * O') * push d e (O t)) :
    S t * (X t + S' + t * X') + t * X t ^ 2 - 2 * t * push d e (O t) * O t + 2 * t * st d e (O t) = 0 := by
  have w := HasDerivAt.comp (h₂ := st d e) t (st_D n (O t)) hO
  have D := ((hS.fun_pow 2).fun_add (((hS.const_mul 2).fun_mul (hasDerivAt_id t)).fun_mul hX)).fun_add ((((hasDerivAt_id t).fun_pow 2).const_mul 2).fun_mul w)
  have z := D.unique ((hasDerivAt_const t (1 : ℝ)).congr_of_eventuallyEq (by filter_upwards [h1] with v hv; exact hv))
  simp only [id_eq, Function.comp_apply] at z; push_cast at z
  linear_combination (1 / 2) * z + t * b
/-- how far a function moves whose slope is t^2 times something not above 6 -/
lemma cube_bd {f g : ℝ → ℝ} {a b : ℝ} (hf : ∀ t ∈ Icc a b, HasDerivAt f (t ^ 2 * g t) t) (hg : ∀ t ∈ Icc a b, |g t| ≤ 6) : ∀ t ∈ Icc a b, |f t - f a| ≤ 2 * (t ^ 3 - a ^ 3) := by
  have key := image_norm_le_of_norm_deriv_right_le_deriv_boundary (f := fun t => f t - f a) (f' := fun t => t ^ 2 * g t) (a := a) (b := b) (B := fun t => 2 * (t ^ 3 - a ^ 3)) (B' := fun t => 6 * t ^ 2)
    (fun t ht => ((hf t ht).continuousAt.continuousWithinAt).sub continuousWithinAt_const) (fun s hs => ((hf s ⟨hs.1, hs.2.le⟩).sub_const (f a)).hasDerivWithinAt) (by simp)
    (fun s => ((((hasDerivAt_id s).fun_pow 3).sub_const (a ^ 3)).const_mul 2).congr_deriv (by simp; ring)) (fun s hs => by
      rw [Real.norm_eq_abs, abs_mul, abs_of_nonneg (sq_nonneg s), mul_comm]; exact mul_le_mul_of_nonneg_right (hg s ⟨hs.1, hs.2.le⟩) (sq_nonneg s))
  exact fun t ht => key ht

/-- the pull keeps within bounds: the bare inequality -/
lemma pull_num {S Y M w wa a v Sa X : ℝ} (a0 : 0 < a) (hv : a ≤ v) (s1 : 98 / 100 ≤ S) (s2 : S ≤ 1) (S1 : 99 / 100 ≤ Sa) (S2 : Sa ≤ 1) (x0 : 0 ≤ X) (x1 : X ≤ 33 / 20) (a1 : a ≤ 1 / 6400)
    (w1 : 0 ≤ w) (w2 : w ≤ M) (w3 : 0 ≤ wa) (w4 : wa ≤ M) (m : M ≤ 2706 / 1000 * a ^ 2) (o : 2 * S * v * Y = 1 - S ^ 2 - 2 * w) (one : a * (1 - Sa ^ 2) = 2 * Sa * a ^ 2 * X + 2 * a * wa) (V1 : a * Sa ^ 2 + (v - a) * (1 - 2 * M) ≤ S ^ 2 * v) : |Y| ≤ 17 / 10 := by
  have v0 : 0 < v := a0.trans_le hv
  have M0 : 0 ≤ M := w1.trans w2
  have Mv : M ≤ 1 / 2000 * v := by
    have c1 : a ^ 2 ≤ 1 / 6400 * v := by rw [pow_two]; exact mul_le_mul a1 hv a0.le (by norm_num)
    linarith
  have Sv : 0 < S * v := mul_pos (by linarith) v0
  have sq1 : S ^ 2 ≤ 1 := pow_le_one₀ (by linarith) s2
  have Sl : 98 / 100 * v ≤ S * v := mul_le_mul_of_nonneg_right s1 v0.le
  rw [abs_le]; constructor
  · by_contra bad; push Not at bad
    have c2 : S * v * Y < S * v * -(17 / 10) := mul_lt_mul_of_pos_left bad Sv
    linarith
  · have k1 : v * (1 - S ^ 2) ≤ 2 * (Sa * a ^ 2 * X) + 2 * v * M := by
      have c3 : a * wa ≤ a * M := mul_le_mul_of_nonneg_left w4 a0.le
      linarith
    have k2 : Sa * a ^ 2 * X ≤ v ^ 2 * (33 / 20) := by
      have b1 : a ^ 2 ≤ v ^ 2 := pow_le_pow_left₀ a0.le hv 2
      have b2 : Sa * X ≤ 1 * (33 / 20) := mul_le_mul S2 x1 x0 (by norm_num)
      have b4 := mul_le_mul b1 b2 (mul_nonneg (by linarith) x0) (sq_nonneg v)
      linarith
    have k4 : v * M ≤ v * (1 / 2000 * v) := mul_le_mul_of_nonneg_left Mv v0.le
    have k5 : 0 ≤ v * w := mul_nonneg v0.le w1
    by_contra bad; push Not at bad
    have c4 : S * v * (17 / 10) < S * v * Y := mul_lt_mul_of_pos_left bad Sv
    have c5 : v * (S * v * (17 / 10)) < v * (S * v * Y) := mul_lt_mul_of_pos_left c4 v0
    have c6 : v * (98 / 100 * v) ≤ v * (S * v) := mul_le_mul_of_nonneg_left Sl v0.le
    have c7 : v * (2 * S * v * Y) = v * (1 - S ^ 2 - 2 * w) := by rw [o]
    have c8 : 0 < v ^ 2 := pow_pos v0 2
    nlinarith
noncomputable def wv (d e a P v : ℝ) : ℝ := max v a ^ 2 * st d e (P / max v a ^ 2)
noncomputable def Vv (d e a Sa P t : ℝ) : ℝ := a * Sa ^ 2 + ∫ v in a..t, (1 - 2 * wv d e a P v)
noncomputable def Su (d e a Sa P t : ℝ) : ℝ := √(Vv d e a Sa P t / t)
noncomputable def Xu (d e a Sa P t : ℝ) : ℝ := (1 - Su d e a Sa P t ^ 2 - 2 * t ^ 2 * st d e (P / t ^ 2)) / (2 * t * Su d e a Sa P t)
structure Void (d e a Sa P : ℝ) : Prop where
  a0 : 0 < a
  P0 : 0 < P
  S1 : 99 / 100 ≤ Sa
  S2 : Sa ≤ 1
  few : P * push d e (P / a ^ 2) ≤ 1 / 1000
section
variable {d e a Sa P : ℝ} (n : Nums e d) (h : Void d e a Sa P)
include n h
lemma wv_c : Continuous (wv d e a P) := by
  have m : ∀ v : ℝ, max v a ^ 2 ≠ 0 := fun v => pow_ne_zero 2 (h.a0.trans_le (le_max_right v a)).ne'
  have c := st_c n
  unfold wv; exact ((continuous_id.max continuous_const).pow 2).mul (c.comp (continuous_const.div ((continuous_id.max continuous_const).pow 2) m))
lemma wv_bd (v : ℝ) : 0 ≤ wv d e a P v ∧ wv d e a P v ≤ P * push d e (P / a ^ 2) := by
  have m : 0 < max v a := h.a0.trans_le (le_max_right v a)
  have q : 0 ≤ P / max v a ^ 2 := (div_pos h.P0 (by positivity)).le
  refine ⟨mul_nonneg (sq_nonneg _) (st_nn n q), ?_⟩
  have b := mul_le_mul_of_nonneg_left (st_le n q) (sq_nonneg (max v a))
  have c : push d e (P / max v a ^ 2) ≤ push d e (P / a ^ 2) := push_mono n (div_le_div_of_nonneg_left h.P0.le (by have := h.a0; positivity) (pow_le_pow_left₀ h.a0.le (le_max_right v a) 2))
  calc wv d e a P v ≤ max v a ^ 2 * (P / max v a ^ 2 * push d e (P / max v a ^ 2)) := b
    _ = P * push d e (P / max v a ^ 2) := by have := m.ne'; field_simp
    _ ≤ _ := mul_le_mul_of_nonneg_left c h.P0.le
omit n h in
lemma wv_eq {t : ℝ} (ht : a ≤ t) : wv d e a P t = t ^ 2 * st d e (P / t ^ 2) := by unfold wv; rw [max_eq_left ht]
lemma Vv_D (t : ℝ) : HasDerivAt (Vv d e a Sa P) (1 - 2 * wv d e a P t) t :=
  (((continuous_const.sub (continuous_const.mul (wv_c n h))).integral_hasStrictDerivAt a t).hasDerivAt.const_add _)
lemma Vv_c : Continuous (Vv d e a Sa P) := continuous_iff_continuousAt.2 fun t => (Vv_D n h t).continuousAt
omit n h in
lemma Vv_a : Vv d e a Sa P a = a * Sa ^ 2 := by unfold Vv; rw [intervalIntegral.integral_same, add_zero]
/-- how far V stays behind t -/
lemma Vv_bd {t : ℝ} (ht : a ≤ t) : a * Sa ^ 2 + (t - a) * (1 - 2 * (P * push d e (P / a ^ 2))) ≤ Vv d e a Sa P t ∧ Vv d e a Sa P t ≤ a * Sa ^ 2 + (t - a) := by
  have c : Continuous fun v => 1 - 2 * wv d e a P v := continuous_const.sub (continuous_const.mul (wv_c n h))
  have A := intervalIntegral.integral_mono_on (μ := volume) ht (Continuous.intervalIntegrable (show Continuous fun _ : ℝ => 1 - 2 * (P * push d e (P / a ^ 2)) from continuous_const) a t) (c.intervalIntegrable a t) fun v _ => by linarith [(wv_bd n h v).2]
  have B := intervalIntegral.integral_mono_on (μ := volume) ht (c.intervalIntegrable a t) (Continuous.intervalIntegrable (show Continuous fun _ : ℝ => (1 : ℝ) from continuous_const) a t) fun v _ => by linarith [(wv_bd n h v).1]
  rw [intervalIntegral.integral_const, smul_eq_mul] at A B
  unfold Vv; constructor <;> linarith
section
variable {t : ℝ} (ht : a ≤ t)
include ht
omit n in
lemma t_0 : 0 < t := h.a0.trans_le ht
lemma V_bd : 98 / 100 * t ≤ Vv d e a Sa P t ∧ Vv d e a Sa P t ≤ t := by
  obtain ⟨p, q⟩ := Vv_bd n h ht
  have s1 := pow_le_pow_left₀ (by norm_num) h.S1 2
  have s2 := pow_le_one₀ (by linarith [h.S1]) h.S2 (n := 2)
  have := h.few; have a0 := h.a0
  constructor <;> nlinarith [sub_nonneg.2 ht]
lemma Su_sq : Su d e a Sa P t ^ 2 = Vv d e a Sa P t / t := Real.sq_sqrt (div_nonneg (by have := (V_bd n h ht).1; have := t_0 h ht; nlinarith) (t_0 h ht).le)
lemma Su_bd : 98 / 100 ≤ Su d e a Sa P t ∧ Su d e a Sa P t ≤ 1 := by
  obtain ⟨p, q⟩ := V_bd n h ht; have t0 := t_0 h ht
  refine ⟨Real.le_sqrt_of_sq_le ?_, Real.sqrt_le_one.2 ?_⟩
  · refine le_trans (by norm_num) ((le_div_iff₀ t0).2 p)
  · rw [div_le_one t0]; exact q
lemma Su_D : HasDerivAt (Su d e a Sa P) (Xu d e a Sa P t) t := by
  have t0 := t_0 h ht; have s := (Su_bd n h ht).1; have v := (V_bd n h ht).1
  have D := ((Vv_D n h t).fun_div (hasDerivAt_id t) t0.ne').sqrt (by simp only [id_eq]; exact (div_pos (by nlinarith) t0).ne')
  refine HasDerivAt.congr_deriv (f := Su d e a Sa P) D ?_
  simp only [id_eq]; change _ / (2 * Su d e a Sa P t) = _
  have q := Su_sq n h ht
  have s0 : Su d e a Sa P t ≠ 0 := by intro h; rw [h] at s; norm_num at s
  have e1 : Vv d e a Sa P t = Su d e a Sa P t ^ 2 * t := by rw [q]; field_simp
  rw [wv_eq ht, e1]; unfold Xu
  have := t0.ne'
  field_simp
  ring
omit n in
lemma Ov_D : HasDerivAt (fun t => P / t ^ 2) (-(2 * P / t ^ 3)) t := by
  have t0 := (t_0 h ht).ne'
  refine HasDerivAt.congr_deriv (f := fun t => P / t ^ 2) ((hasDerivAt_const t P).fun_div ((hasDerivAt_id t).fun_pow 2) (by simpa using t0)) ?_
  simp only [id_eq]; push_cast; field_simp; ring
lemma Xu_D : ∃ X', HasDerivAt (Xu d e a Sa P) X' t := by
  have t0 := (t_0 h ht).ne'; have s := (Su_bd n h ht).1
  have s0 : Su d e a Sa P t ≠ 0 := by intro h; rw [h] at s; norm_num at s
  have w := HasDerivAt.comp (h₂ := st d e) t (st_D n _) (Ov_D h ht)
  have D := Su_D n h ht
  exact ⟨_, HasDerivAt.fun_div (((D.fun_pow 2).const_sub 1).fun_sub ((((hasDerivAt_id t).fun_pow 2).const_mul 2).fun_mul w)) (((hasDerivAt_id t).const_mul 2).fun_mul D) (mul_ne_zero (mul_ne_zero two_ne_zero t0) s0)⟩
lemma one_v : Su d e a Sa P t ^ 2 + 2 * Su d e a Sa P t * t * Xu d e a Sa P t + 2 * t ^ 2 * st d e (P / t ^ 2) = 1 := by
  have t0 := (t_0 h ht).ne'; have s := (Su_bd n h ht).1
  have s0 : Su d e a Sa P t ≠ 0 := by intro h; rw [h] at s; norm_num at s
  unfold Xu; field_simp; ring
lemma one_near : ∀ᶠ v in 𝓝 t, Su d e a Sa P v ^ 2 + 2 * Su d e a Sa P v * v * Xu d e a Sa P v + 2 * v ^ 2 * st d e (P / v ^ 2) = 1 := by
  have s := (Su_bd n h ht).1
  have a1 : ∀ᶠ v in 𝓝 t, 0 < Su d e a Sa P v := (Su_D n h ht).continuousAt.eventually_const_lt (by linarith)
  filter_upwards [a1, Ioi_mem_nhds (t_0 h ht)] with v v1 v2
  have v2 : 0 < v := v2
  unfold Xu; field_simp; ring
omit n in
lemma flux_v : 2 * (P / t ^ 2) + t * -(2 * P / t ^ 3) = 0 := by have := (t_0 h ht).ne'; field_simp; ring
/-- the second relation there -/
lemma two_v {X' : ℝ} (hX : HasDerivAt (Xu d e a Sa P) X' t) : Su d e a Sa P t * (Xu d e a Sa P t + Xu d e a Sa P t + t * X') + t * Xu d e a Sa P t ^ 2 - 2 * t * push d e (P / t ^ 2) * (P / t ^ 2) + 2 * t * st d e (P / t ^ 2) = 0 :=
  two_of n (Su_D n h ht) hX (Ov_D h ht) (one_near n h ht) (by rw [flux_v h ht]; ring)
end
omit n in
/-- at its start the pull is what the first relation says -/
lemma at_a {X : ℝ} (one : Sa ^ 2 + 2 * Sa * a * X + 2 * a ^ 2 * st d e (P / a ^ 2) = 1) : Su d e a Sa P a = Sa ∧ Xu d e a Sa P a = X := by
  have s0 : 0 < Sa := by linarith [h.S1]
  have a1 := h.a0.ne'
  have s : Su d e a Sa P a = Sa := by unfold Su; rw [Vv_a, mul_div_cancel_left₀ _ a1]; exact Real.sqrt_sq s0.le
  refine ⟨s, ?_⟩
  unfold Xu; rw [s]; have := s0.ne'; field_simp; linear_combination -one
/-- the pull keeps within bounds -/
lemma pull_bd {X : ℝ} (one : Sa ^ 2 + 2 * Sa * a * X + 2 * a ^ 2 * st d e (P / a ^ 2) = 1) (x0 : 0 ≤ X) (x1 : X ≤ 33 / 20) (a1 : a ≤ 1 / 6400) (o1 : P / a ^ 2 ≤ 82 / 100) (z1 : push d e (P / a ^ 2) ≤ 33 / 10) {v : ℝ} (hv : a ≤ v) : |Xu d e a Sa P v| ≤ 17 / 10 := by
  have a0 := h.a0
  have m : P * push d e (P / a ^ 2) ≤ 2706 / 1000 * a ^ 2 := by
    have p : P ≤ 82 / 100 * a ^ 2 := (div_le_iff₀ (by positivity)).1 o1
    have := mul_le_mul p z1 (push_nn n _) (by positivity); linarith
  obtain ⟨s1, s2⟩ := Su_bd n h hv
  have o := one_v n h hv
  have V1 := (Vv_bd n h hv).1
  obtain ⟨w1, w2⟩ := wv_bd n h v; rw [wv_eq hv] at w1 w2
  obtain ⟨w3, w4⟩ := wv_bd n h a; rw [wv_eq le_rfl] at w3 w4
  have q := Su_sq n h hv; have v0 := (t_0 h hv).ne'
  have e1 : Vv d e a Sa P v = Su d e a Sa P v ^ 2 * v := by rw [q]; field_simp
  rw [e1] at V1
  exact pull_num a0 hv s1 s2 h.S1 h.S2 x0 x1 a1 w1 w2 w3 w4 m (by linear_combination o) (by linear_combination (-a) * one) V1
/-- t^2 times the pull hardly moves -/
theorem pull_v {X : ℝ} (one : Sa ^ 2 + 2 * Sa * a * X + 2 * a ^ 2 * st d e (P / a ^ 2) = 1) (x0 : 0 ≤ X) (x1 : X ≤ 33 / 20) (a1 : a ≤ 1 / 6400) (o1 : P / a ^ 2 ≤ 82 / 100) (z1 : push d e (P / a ^ 2) ≤ 33 / 10) {t : ℝ} (ht : a ≤ t) :
    |t ^ 2 * Xu d e a Sa P t - a ^ 2 * X| ≤ 2 * (t ^ 3 - a ^ 3) := by
  have a0 := h.a0
  have bd : ∀ v, a ≤ v → |Xu d e a Sa P v| ≤ 17 / 10 := fun v hv => pull_bd n h one x0 x1 a1 o1 z1 hv
  have x := (at_a h one).2
  rw [← x]
  have key := cube_bd (f := fun t => t ^ 2 * Xu d e a Sa P t) (g := fun v => (2 * push d e (P / v ^ 2) * (P / v ^ 2) - 2 * st d e (P / v ^ 2) - Xu d e a Sa P v ^ 2) / Su d e a Sa P v) (a := a) (b := t) (fun v hv => ?_) (fun v hv => ?_) t ⟨ht, le_rfl⟩
  · exact key
  · obtain ⟨X', hX⟩ := Xu_D n h hv.1
    have o := two_v n h hv.1 hX
    have s0 : Su d e a Sa P v ≠ 0 := by have := (Su_bd n h hv.1).1; intro h; rw [h] at this; norm_num at this
    refine (((hasDerivAt_id v).fun_pow 2).fun_mul hX).congr_deriv ?_
    simp only [id_eq]; push_cast
    field_simp
    linear_combination v * o
  · have s1 := (Su_bd n h hv.1).1; have b := bd v hv.1
    have v0 := t_0 h hv.1
    have p0 : 0 ≤ P / v ^ 2 := (div_pos h.P0 (by positivity)).le
    have r : P / v ^ 2 ≤ P / a ^ 2 := div_le_div_of_nonneg_left h.P0.le (by positivity) (pow_le_pow_left₀ a0.le hv.1 2)
    have z := (push_mono n r).trans z1; have z0 := push_nn n (P / v ^ 2)
    have l := st_le n p0; have l0 := st_nn n p0
    have zo := mul_le_mul z (r.trans o1) p0 (by norm_num)
    have sq := sq_nonneg (Xu d e a Sa P v)
    have b2 : Xu d e a Sa P v ^ 2 ≤ (17 / 10) ^ 2 := by rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) b 2
    rw [abs_div, abs_of_pos (by linarith : 0 < Su d e a Sa P v), div_le_iff₀ (by linarith), abs_le]
    constructor <;> nlinarith
end
end LCC23
