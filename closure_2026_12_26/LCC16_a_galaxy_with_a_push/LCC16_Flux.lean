import LCC16_Prof
/-! The galaxy's flux, push and calm charge, as functions of the distance squared u. From u = 1 to 4 the push carries the calm charge; inside it the flux is even; beyond u = 4 there is no calm charge. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC16
open LCC1 LCC2 LCC3 LCC14
open LCC9 (stiff door carry slope_under)
variable {u t : ℝ}

/-- clock and size inside matter -/
noncomputable def nI (t : ℝ) : ℝ := 1 + ga / 4 * (t - 3 * rr)
noncomputable def fI (t : ℝ) : ℝ := 1 - ga / 4 * (t - 3 * rr)
lemma nn_in (h : u ≤ rr) : nn u = nI u := by unfold nn nI; rw [phi_in h]; ring
lemma ff_in (h : u ≤ rr) : ff u = fI u := by unfold ff fI; rw [phi_in h]; ring
/-- the push that carries, in units of a0 -/
noncomputable def EE (t : ℝ) : ℝ := √t / (10 * nI t * fI t ^ 3)
noncomputable def BB (t : ℝ) : ℝ := 1 / (1 + EE t) + 3 / 1000
/-- the flux over the distance -/
noncomputable def ph (t : ℝ) : ℝ := ga * (fI t / nI t) * BB t
noncomputable def EE1 (t : ℝ) : ℝ := EE t * (1 / (2 * t) - ga / 4 / nI t + 3 * (ga / 4) / fI t)
noncomputable def ph1 (t : ℝ) : ℝ := ga * ((-(ga / 4) * nI t - fI t * (ga / 4)) / nI t ^ 2 * BB t + fI t / nI t * (-EE1 t / (1 + EE t) ^ 2))

lemma rr4 : (4 : ℝ) < rr := by unfold rr; norm_num
section
variable (h1 : 1 ≤ t) (h4 : t ≤ 4)
include h1 h4
lemma band : 1 ≤ fI t ∧ fI t ≤ 1 + 1 / 2000000 ∧ 1 - 1 / 2000000 ≤ nI t ∧ nI t ≤ 1 := by
  have r := h4.trans rr4.le; have p : 0 ≤ t := by linarith
  rw [← nn_in r, ← ff_in r]; exact ⟨ff_ge t, ff_le p, nn_ge p, nn_le t⟩
lemma root : 1 ≤ √t ∧ √t ≤ 2 := by
  constructor
  · rw [Real.one_le_sqrt]; exact h1
  · rw [show (2 : ℝ) = √(2 ^ 2) by rw [Real.sqrt_sq (by norm_num)]]; exact Real.sqrt_le_sqrt (by linarith)
lemma EE_b : 999 / 10000 * √t ≤ EE t ∧ EE t ≤ 1001 / 10000 * √t := by
  obtain ⟨a, b, c, d⟩ := band h1 h4; obtain ⟨s1, s2⟩ := root h1 h4
  have f3 : 1 ≤ fI t ^ 3 := one_le_pow₀ a
  have f3' : fI t ^ 3 ≤ 1 + 1 / 10000 := (pow_le_pow_left₀ (by linarith) b 3).trans (by norm_num)
  have lo : 10 * (1 - 1 / 2000000) ≤ 10 * nI t * fI t ^ 3 := by nlinarith
  have hi : 10 * nI t * fI t ^ 3 ≤ 10 * (1 + 1 / 10000) := by nlinarith
  unfold EE; constructor
  · rw [le_div_iff₀ (by linarith)]; nlinarith
  · rw [div_le_iff₀ (by linarith)]; nlinarith
lemma EE_c : 999 / 10000 ≤ EE t ∧ EE t ≤ 2002 / 10000 := by
  obtain ⟨a, b⟩ := EE_b h1 h4; obtain ⟨s1, s2⟩ := root h1 h4; constructor <;> linarith
lemma BB_b : 83 / 100 ≤ BB t ∧ BB t ≤ 913 / 1000 := by
  obtain ⟨a, b⟩ := EE_c h1 h4
  unfold BB; constructor
  · have : (8300 / 10000 : ℝ) ≤ 1 / (1 + EE t) := by rw [le_div_iff₀ (by linarith)]; linarith
    linarith
  · have : 1 / (1 + EE t) ≤ 910 / 1000 := by rw [div_le_iff₀ (by linarith)]; linarith
    linarith
lemma fn_b : 1 ≤ fI t / nI t ∧ fI t / nI t ≤ 1 + 1 / 500000 := by
  obtain ⟨a, b, c, d⟩ := band h1 h4
  constructor
  · rw [le_div_iff₀ (by linarith)]; linarith
  · rw [div_le_iff₀ (by linarith)]; nlinarith
lemma ph_b : 83 / 100 * ga ≤ ph t ∧ ph t ≤ 92 / 100 * ga := by
  obtain ⟨a, b⟩ := BB_b h1 h4; obtain ⟨c, d⟩ := fn_b h1 h4; have g := ga0
  unfold ph; constructor
  · nlinarith [mul_pos g (by linarith : 0 < BB t), mul_le_mul c a (by norm_num) (by linarith)]
  · have : fI t / nI t * BB t ≤ (1 + 1 / 500000) * (913 / 1000) := mul_le_mul d b (by linarith) (by norm_num)
    nlinarith
lemma EE_d : HasDerivAt EE (EE1 t) t := by
  obtain ⟨a, b, c, d⟩ := band h1 h4
  have n1 : HasDerivAt nI (ga / 4) t := by unfold nI; simpa using (((hasDerivAt_id t).sub_const (3 * rr)).const_mul (ga / 4)).const_add 1
  have f1 : HasDerivAt fI (-(ga / 4)) t := by unfold fI; simpa using (((hasDerivAt_id t).sub_const (3 * rr)).const_mul (ga / 4)).const_sub 1
  have m : HasDerivAt (fun t => 10 * nI t * fI t ^ 3) (10 * (ga / 4) * fI t ^ 3 + 10 * nI t * (3 * fI t ^ 2 * -(ga / 4))) t := by
    have := (n1.const_mul 10).mul (f1.pow 3); refine this.congr_deriv ?_; norm_num
  have p : 0 < t := by linarith
  have q : √t ^ 2 = t := Real.sq_sqrt p.le
  have s := Real.sqrt_pos.2 p; have hn : 0 < nI t := by linarith
  have hf : 0 < fI t := by linarith
  refine ((Real.hasDerivAt_sqrt p.ne').div m (show 10 * nI t * fI t ^ 3 ≠ 0 by positivity)).congr_deriv ?_
  unfold EE1 EE
  generalize √t = s at *; subst q
  field_simp; ring
lemma ph_d : HasDerivAt ph (ph1 t) t := by
  obtain ⟨a, b, c, d⟩ := band h1 h4; obtain ⟨e1, e2⟩ := EE_c h1 h4
  have n1 : HasDerivAt nI (ga / 4) t := by unfold nI; simpa using (((hasDerivAt_id t).sub_const (3 * rr)).const_mul (ga / 4)).const_add 1
  have f1 : HasDerivAt fI (-(ga / 4)) t := by unfold fI; simpa using (((hasDerivAt_id t).sub_const (3 * rr)).const_mul (ga / 4)).const_sub 1
  have b1 : HasDerivAt BB (-EE1 t / (1 + EE t) ^ 2) t := by
    have := ((hasDerivAt_const t (1 : ℝ)).div ((EE_d h1 h4).const_add 1) (show 1 + EE t ≠ 0 by linarith)).add_const (3 / 1000)
    refine this.congr_deriv ?_; ring
  refine (((f1.div n1 (by linarith)).const_mul ga).mul b1).congr_deriv ?_
  unfold ph1; simp only [Pi.div_apply]; ring
set_option maxHeartbeats 1600000 in
/-- the calm charge in the shell: above zero, and less than all matter -/
lemma calm_b : ga ≤ 3 * ph t + 2 * t * ph1 t ∧ 3 * ph t + 2 * t * ph1 t ≤ 275 / 100 * ga := by
  obtain ⟨a, b, c, d⟩ := band h1 h4; obtain ⟨e1, e2⟩ := EE_c h1 h4; obtain ⟨b1, b2⟩ := BB_b h1 h4; obtain ⟨r1, r2⟩ := fn_b h1 h4
  have hn : 0 < nI t := by linarith
  have hf : 0 < fI t := by linarith
  have g := ga0; have gs : ga ≤ 1 / 10000000 := by unfold ga; norm_num
  set y := 1 / (1 + EE t) with hy
  have y1 : 83 / 100 ≤ y := by rw [hy, le_div_iff₀ (by linarith)]; linarith
  have y2 : y ≤ 91 / 100 := by rw [hy, div_le_iff₀ (by linarith)]; linarith
  have E : EE t * y = 1 - y := by rw [hy]; field_simp; ring
  set δ := 2 * t * (-(ga / 4 / nI t) + 3 * (ga / 4) / fI t) with hd
  have x1 : ga / 4 / nI t ≤ 1 / 10000 := by rw [div_le_iff₀ hn]; nlinarith
  have x1' : 0 ≤ ga / 4 / nI t := by positivity
  have x2 : 3 * (ga / 4) / fI t ≤ 1 / 10000 := by rw [div_le_iff₀ hf]; nlinarith
  have x2' : 0 ≤ 3 * (ga / 4) / fI t := by positivity
  have d1 : |δ| ≤ 1 / 1000 := by rw [hd, abs_le]; constructor <;> nlinarith
  obtain ⟨d2, d3⟩ := abs_le.1 d1
  have t0 : t ≠ 0 := by linarith
  have k : 2 * t * (-EE1 t / (1 + EE t) ^ 2) = -(1 + δ) * (y * (1 - y)) := by
    rw [← E, hy, hd]; unfold EE1; field_simp; ring
  set z := 2 * t * ((ga / 4 * nI t + fI t * (ga / 4)) / nI t ^ 2) with hz
  have z0 : 0 ≤ z := by rw [hz]; positivity
  have z1 : z ≤ 1 / 1000 := by
    have : (ga / 4 * nI t + fI t * (ga / 4)) / nI t ^ 2 ≤ 1 / 10000 := by rw [div_le_iff₀ (by positivity)]; nlinarith [mul_self_nonneg (nI t - 1)]
    rw [hz]; nlinarith [show 0 ≤ (ga / 4 * nI t + fI t * (ga / 4)) / nI t ^ 2 by positivity]
  have K : 3 * ph t + 2 * t * ph1 t = ga * (fI t / nI t * (3 * BB t + 2 * t * (-EE1 t / (1 + EE t) ^ 2)) - z * BB t) := by unfold ph ph1; rw [hz]; field_simp; ring
  have B : BB t = y + 3 / 1000 := rfl
  set q := 3 * BB t + 2 * t * (-EE1 t / (1 + EE t) ^ 2) with hq
  have yy : 0 ≤ y * (1 - y) := mul_nonneg (by linarith) (by linarith)
  have yy' : y * (1 - y) ≤ 1 / 4 := by nlinarith [mul_self_nonneg (y - 1 / 2)]
  have q1 : 2 ≤ q := by rw [hq, k, B]; nlinarith
  have q2 : q ≤ 274 / 100 := by rw [hq, k, B]; nlinarith
  have w1 : 2 ≤ fI t / nI t * q := by nlinarith
  have w2 : fI t / nI t * q ≤ 2741 / 1000 := (mul_le_mul r2 q2 (by linarith) (by norm_num)).trans (by norm_num)
  have w3 : 0 ≤ z * BB t := mul_nonneg z0 (by linarith)
  have w4 : z * BB t ≤ 1 / 1000 := by nlinarith
  have l1 := mul_le_mul_of_nonneg_left (show (1 : ℝ) ≤ fI t / nI t * q - z * BB t by linarith) g.le
  have l2 := mul_le_mul_of_nonneg_left (show fI t / nI t * q - z * BB t ≤ 275 / 100 by linarith) g.le
  rw [K]; constructor
  · linarith
  · linarith
end
lemma EE_cd (h : 0 < t) (n0 : nI t ≠ 0) (f0 : fI t ≠ 0) : ContDiffAt ℝ ∞ EE t :=
  (Real.contDiffAt_sqrt h.ne').div (by unfold nI fI; fun_prop) (by positivity)
lemma ph_cd (h1 : 1 ≤ t) (h4 : t ≤ 4) : ContDiffAt ℝ ∞ ph t := by
  obtain ⟨a, b, c, d⟩ := band h1 h4; obtain ⟨e1, e2⟩ := EE_c h1 h4
  have E := EE_cd (t := t) (by linarith) (by linarith) (by linarith)
  have hn : nI t ≠ 0 := by linarith
  have cn : ContDiffAt ℝ ∞ nI t := by unfold nI; fun_prop
  have cf : ContDiffAt ℝ ∞ fI t := by unfold fI; fun_prop
  exact (contDiffAt_const.mul (cf.div cn hn)).mul ((contDiffAt_const.div (contDiffAt_const.add E) (by linarith)).add contDiffAt_const)

/-! ### the flux at all distances -/
/-- the flux over the distance, everywhere -/
noncomputable def pp (u : ℝ) : ℝ := ph (max 1 (min u 4)) * 8 / (max u 4 * √(max u 4))
lemma root4 : √(4 : ℝ) = 2 := by rw [show (4 : ℝ) = 2 ^ 2 by norm_num]; exact Real.sqrt_sq (by norm_num)
lemma pp_in (h : u ≤ 1) : pp u = ph 1 := by unfold pp; rw [min_eq_left (by linarith), max_eq_left h, max_eq_right (by linarith), root4]; ring
lemma pp_mid (h : 1 ≤ u) (h' : u ≤ 4) : pp u = ph u := by unfold pp; rw [min_eq_left h', max_eq_right h, max_eq_right h', root4]; ring
lemma pp_out (h : 4 ≤ u) : pp u = ph 4 * 8 / (u * √u) := by unfold pp; rw [min_eq_right h, max_eq_right (by norm_num), max_eq_left h]
lemma clamp (u : ℝ) : 1 ≤ max 1 (min u 4) ∧ max 1 (min u 4) ≤ 4 := ⟨le_max_left _ _, max_le (by norm_num) (min_le_right _ _)⟩
lemma pp_pos (u : ℝ) : 0 < pp u := by
  have a := (ph_b (clamp u).1 (clamp u).2).1; have g := ga0
  have m : 0 < max u 4 := lt_max_of_lt_right (by norm_num)
  have := Real.sqrt_pos.2 m; have : 0 < ph (max 1 (min u 4)) := by linarith
  unfold pp; positivity
lemma pp_le (u : ℝ) : pp u ≤ 92 / 100 * ga := by
  obtain ⟨a, b⟩ := ph_b (clamp u).1 (clamp u).2; have g := ga0
  have m : 4 ≤ max u 4 := le_max_right _ _
  have s : 2 ≤ √(max u 4) := root4 ▸ Real.sqrt_le_sqrt m
  have k : 8 ≤ max u 4 * √(max u 4) := by nlinarith
  unfold pp; rw [div_le_iff₀ (by linarith)]; nlinarith
lemma ph4 : ph 4 ≤ 8375 / 10000 * ga := by
  obtain ⟨e1, e2⟩ := EE_b (t := 4) (by norm_num) le_rfl; rw [root4] at e1; obtain ⟨c, d⟩ := fn_b (t := 4) (by norm_num) le_rfl; have g := ga0
  have : 1 / (1 + EE 4) ≤ 8336 / 10000 := by rw [div_le_iff₀ (by linarith)]; linarith
  have b : BB 4 ≤ 8367 / 10000 := by unfold BB; linarith
  have p := (BB_b (t := 4) (by norm_num) le_rfl).1
  have : fI 4 / nI 4 * BB 4 ≤ (1 + 1 / 500000) * (8367 / 10000) := mul_le_mul d b (by linarith) (by norm_num)
  unfold ph; nlinarith
lemma pp_far (h : 0 ≤ u) : pp u * (1 + u) ≤ 5 * ga := by
  have g := ga0
  rcases le_total u 4 with q | q
  · nlinarith [pp_le u, pp_pos u]
  · rw [pp_out q]
    have s : 2 ≤ √u := root4 ▸ Real.sqrt_le_sqrt q
    have p := ph4; have p' := (ph_b (t := 4) (by norm_num) le_rfl).1
    have k : 2 * u ≤ u * √u := by nlinarith
    rw [div_mul_eq_mul_div, div_le_iff₀ (by positivity)]; nlinarith
lemma pp_lat (u : ℝ) : Lat pp u := by
  have m : 0 < max u 4 := lt_max_of_lt_right (by norm_num)
  have a : Lat (fun u => max 1 (min u 4)) u := (((lat_max 1 (min u 4)).pre (φ := fun u => min u 4) (lat_min 4 u))).congr (.of_forall fun y => max_comm _ _)
  have b := a.post (φ := ph) ((ph_cd (clamp u).1 (clamp u).2).of_le (by simp))
  have c := (lat_max 4 u).post (φ := fun v => √v) (Real.contDiffAt_sqrt m.ne')
  have := Real.sqrt_pos.2 m
  exact (b.mul (Lat.const 8)).div ((lat_max 4 u).mul c) (by positivity)
lemma pp_cont : Continuous pp := continuous_iff_continuousAt.2 fun u => (pp_lat u).cont
lemma pp_cd (h1 : u ≠ 1) (h4 : u ≠ 4) : ContDiffAt ℝ ∞ pp u := by
  rcases lt_or_gt_of_ne h1 with h | h
  · exact contDiffAt_const.congr_of_eventuallyEq (by filter_upwards [Iio_mem_nhds h] with y hy; exact pp_in (le_of_lt hy))
  · rcases lt_or_gt_of_ne h4 with q | q
    · exact (ph_cd h.le q.le).congr_of_eventuallyEq (by filter_upwards [Ioi_mem_nhds h, Iio_mem_nhds q] with y hy hy'; exact pp_mid (le_of_lt hy) (le_of_lt hy'))
    · have p : 0 < u := by linarith
      refine ContDiffAt.congr_of_eventuallyEq (f := fun u => ph 4 * 8 / (u * √u)) ?_ (by filter_upwards [Ioi_mem_nhds q] with y hy; exact pp_out (le_of_lt hy))
      have := Real.sqrt_pos.2 p
      exact contDiffAt_const.div (contDiffAt_id.mul (Real.contDiffAt_sqrt p.ne')) (show u * √u ≠ 0 by positivity)
/-- the size of the flux in the slice -/
noncomputable def ll (u : ℝ) : ℝ := pp u * √u / ff u ^ 4
/-- the push there -/
noncomputable def sl (u : ℝ) : ℝ := cc.slope (ll u)
lemma ll_nonneg (u : ℝ) : 0 ≤ ll u := by have := pp_pos u; have := ff_pos u; have := Real.sqrt_nonneg u; unfold ll; positivity
lemma ll_le' (u : ℝ) : ll u ≤ pp u * √u := div_le_self (mul_nonneg (pp_pos u).le (Real.sqrt_nonneg u)) (one_le_pow₀ (ff_ge u))
lemma ll_cont : Continuous ll := (pp_cont.mul Real.continuous_sqrt).div (ff_cont.pow 4) fun u => pow_ne_zero _ (ff_pos u).ne'
lemma sl_cont : Continuous sl := cc.slope_cont.comp ll_cont
lemma sl_nonneg (u : ℝ) : 0 ≤ sl u := cc.slope_nonneg _
/-- in the shell the push carries -/
lemma ll_mid (h1 : 1 ≤ u) (h4 : u ≤ 4) : ll u = carry cc (1 / 2000000 * EE u) := by
  obtain ⟨e1, e2⟩ := EE_c h1 h4; obtain ⟨a, b, c, d⟩ := band h1 h4
  have hn : 0 < nI u := by linarith
  have hf : 0 < fI u := by linarith
  have m : 741 / 10000 ≤ EE u / (1 + EE u) := by rw [le_div_iff₀ (by linarith)]; linarith
  rw [cc_carry, show 1 / 2000000 * EE u * 2000000 = EE u by ring]
  have E0 : 1 + EE u ≠ 0 := by linarith
  have k : ll u = 1 / 2000000 * (EE u * BB u) := by
    unfold ll; rw [pp_mid h1 h4, ff_in (h4.trans rr4.le)]; unfold ph
    have : EE u * (10 * nI u * fI u ^ 3) = √u := by unfold EE; field_simp
    rw [← this]; unfold ga; field_simp; ring
  rw [k]; unfold flux BB; rw [max_eq_right m]; field_simp
lemma sl_mid (h1 : 1 ≤ u) (h4 : u ≤ 4) : sl u = 1 / 2000000 * EE u := by unfold sl; rw [ll_mid h1 h4]; exact LCC9.slope_carry cc (by have := (EE_c h1 h4).1; linarith)
lemma sl_edge (h1 : 1 ≤ u) (h4 : u ≤ 4) : cc.edge < sl u := by rw [sl_mid h1 h4, cc_edge]; have := (EE_c h1 h4).1; linarith
/-- the flux beyond the shell -/
lemma ll_out (h : 4 ≤ u) : ll u ≤ 67 / 10 * ga / u := by
  have p : 0 < u := by linarith
  have s := Real.sqrt_pos.2 p
  refine (ll_le' u).trans ?_
  rw [pp_out h, show ph 4 * 8 / (u * √u) * √u = ph 4 * 8 / u by field_simp]
  exact div_le_div_of_nonneg_right (by linarith [ph4]) p.le
lemma ll_b (u : ℝ) : ll u ≤ 17 / 200000000 := by
  have g : ga = 1 / 20000000 := rfl
  rcases le_total u 1 with h | h
  · have s : √u ≤ 1 := Real.sqrt_le_one.2 h
    refine (ll_le' u).trans ?_
    have := pp_le u; have := pp_pos u; have := Real.sqrt_nonneg u; rw [g] at *; nlinarith
  · rcases le_total u 4 with q | q
    · obtain ⟨e1, e2⟩ := EE_c h q
      have m : 741 / 10000 ≤ EE u / (1 + EE u) := by rw [le_div_iff₀ (by linarith)]; linarith
      have m' : EE u / (1 + EE u) ≤ 1669 / 10000 := by rw [div_le_iff₀ (by linarith)]; linarith
      rw [ll_mid h q, cc_carry, show 1 / 2000000 * EE u * 2000000 = EE u by ring]; unfold flux; rw [max_eq_right m]; linarith
    · refine (ll_out q).trans ?_
      rw [div_le_iff₀ (by linarith), g]; linarith
lemma sl_b (u : ℝ) : sl u ≤ 21 / 200000000 := by
  have k : ll u ≤ carry cc (21 / 200000000) := by
    refine (ll_b u).trans ?_
    rw [cc_carry]; unfold flux
    have : (1735 / 10000 : ℝ) ≤ max (741 / 10000) (21 / 200000000 * 2000000 / (1 + 21 / 200000000 * 2000000)) := le_max_of_le_right (by norm_num)
    linarith
  exact (cc.slope_mono k).trans (LCC9.slope_carry cc (by norm_num)).le
/-- no push near the middle, nor beyond matter -/
lemma ll_low (h : u < 1 / 4) : ll u < door cc := by
  have s : √u ≤ 1 / 2 := by rw [show (1 / 2 : ℝ) = √((1 / 2) ^ 2) by rw [Real.sqrt_sq (by norm_num)]]; exact Real.sqrt_le_sqrt (by linarith)
  have g : ga = 1 / 20000000 := rfl
  refine (ll_le' u).trans_lt ?_
  have := pp_le u; have := pp_pos u; have := Real.sqrt_nonneg u; rw [cc_door]; rw [g] at *; nlinarith
lemma ll_far (h : rr ≤ u) : ll u < door cc := by
  refine (ll_out (rr4.le.trans h)).trans_lt ?_
  rw [div_lt_iff₀ (rr0.trans_le h), cc_door]; unfold rr at h; unfold ga; linarith
lemma sl_low (h : u < 1 / 4) : sl u = 0 := slope_under cc (ll_low h).le
lemma sl_far (h : rr ≤ u) : sl u = 0 := slope_under cc (ll_far h).le
/-- the push's energy is next to nothing -/
lemma W_b (u : ℝ) : 0 ≤ cc.W (ll u) ∧ cc.W (ll u) ≤ 1 / 100000000000000 := by
  refine ⟨LCC9.W_nonneg cc _, (W_small cc).trans ?_⟩
  have a := ll_b u; have b := sl_b u; have a' := ll_nonneg u; have b' := sl_nonneg u
  calc ll u * sl u ≤ 17 / 200000000 * (21 / 200000000) := mul_le_mul a b b' (by norm_num)
    _ ≤ _ := by norm_num
lemma W_far (h : rr ≤ u) : cc.W (ll u) = 0 := LCC9.W_flat cc (ll_far h).le
lemma W_low (h : u < 1 / 4) : cc.W (ll u) = 0 := LCC9.W_flat cc (ll_low h).le
lemma ll_lat (h : 0 < u) : Lat ll u := ((pp_lat u).mul (.of (Real.contDiffAt_sqrt h.ne'))).div ((ff_lat u).pow 4) (pow_ne_zero _ (ff_pos u).ne')
lemma sl_lat (h : 0 < u) : Lat sl u := by
  obtain ⟨K, t, ht, k⟩ := ll_lat h
  exact ⟨_, t, ht, cc.slope_lip.comp_lipschitzOnWith k⟩
lemma ll_cd (h0 : 0 < u) (h1 : u ≠ 1) (h4 : u ≠ 4) (h : u ≠ rr) : ContDiffAt ℝ ∞ ll u := ((pp_cd h1 h4).mul (Real.contDiffAt_sqrt h0.ne')).div ((ff_cd h).pow 4) (pow_ne_zero _ (ff_pos u).ne')
end LCC16
