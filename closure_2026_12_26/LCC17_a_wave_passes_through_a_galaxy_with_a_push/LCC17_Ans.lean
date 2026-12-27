import LCC17_Solve
/-! The answer for every w from 1 to 2: that the six equations are such a system, that it has an answer, and how evenly it changes with w. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
/-! ### off the edges all the galaxy's functions are smooth -/
section
variable {u : ℝ} (n : u ∉ Zs) (h : 0 < u)
include n h
lemma c_n : ContDiffAt ℝ ∞ nn u := nn_cd (offr n h.le)
lemma c_f : ContDiffAt ℝ ∞ ff u := ff_cd (offr n h.le)
lemma c_ps : ContDiffAt ℝ ∞ psi u := psi_cd (offr n h.le)
lemma c_ph : ContDiffAt ℝ ∞ phi u := phi_cd (offr n h.le)
lemma c_sl : ContDiffAt ℝ ∞ sl u := sl_cd (in_Us n h.le)
lemma c_W : ContDiffAt ℝ ∞ (fun u => cc.W (ll u)) u := Wl_cd (in_Us n h.le)
lemma c_ll : ContDiffAt ℝ ∞ ll u := ll_cd h (off1 n h.le) (off4 n h.le) (offr n h.le)
lemma c_id : ContDiffAt ℝ ∞ (fun u : ℝ => u) u := contDiffAt_id
omit n in
lemma c_sq : ContDiffAt ℝ ∞ (fun u => √u) u := Real.contDiffAt_sqrt h.ne'
lemma c_m0 : ContDiffAt ℝ ∞ m0 u := ((c_ph n h).mul (c_ps n h)).add ((contDiffAt_const.mul (c_id n h)).mul ((c_ps n h).pow 2))
lemma c_m1 : ContDiffAt ℝ ∞ m1 u := (((c_f n h).pow 5).mul (c_n n h)).mul (c_W n h)
lemma c_if {F : ℝ → ℝ} (c : ContDiffAt ℝ ∞ F u) : ContDiffAt ℝ ∞ (fun u => if u < rr then F u else 0) u := by
  rcases lt_or_gt_of_ne (offr n h.le) with q | q
  · exact c.congr_of_eventuallyEq (by filter_upwards [Iio_mem_nhds q] with y hy; exact ite_eq_left hy)
  · exact contDiffAt_const.congr_of_eventuallyEq (f := fun _ => (0 : ℝ)) (by filter_upwards [Ioi_mem_nhds q] with y hy; exact ite_eq_right (not_lt.2 (le_of_lt hy)))
lemma c_m0d : ContDiffAt ℝ ∞ m0d u := c_if n h (contDiffAt_const.mul ((c_ps n h).pow 2))
lemma c_de : ContDiffAt ℝ ∞ de u := c_if n h ((contDiffAt_const.mul ((c_ps n h).pow 2)).add ((((((contDiffAt_const.mul ((c_f n h).pow 5)).mul (c_n n h)).mul (c_sl n h)).mul (c_ll n h))).div (c_id n h) h.ne'))
lemma c_Kp (j : Fin 2) : ContDiffAt ℝ ∞ (Kp j) u := by
  have a : ContDiffAt ℝ ∞ (fun u => 2 * psi u / ff u ^ 2) u := (contDiffAt_const.mul (c_ps n h)).div ((c_f n h).pow 2) (pow_ne_zero _ (ff_pos u).ne')
  fin_cases j
  · exact a
  · exact a.sub ((((c_n n h).mul (c_f n h)).mul (c_sl n h)).div (c_sq h) (Real.sqrt_pos.2 h).ne')
lemma c_ka (j : Fin 2) : ContDiffAt ℝ ∞ (ka j) u := ((c_Kp n h j).mul (c_n n h)).div ((c_f n h).pow 5) (pow_ne_zero _ (ff_pos u).ne')
lemma c_Ma (j : Fin 2) : ContDiffAt ℝ ∞ (Ma j) u := by
  fin_cases j
  · exact mo_cd n h.le
  · exact mc_cd (off1 n h.le) (off4 n h.le)
lemma c_th {w : ℝ} (hw : w ∈ Icc (1 : ℝ) 2) : ContinuousAt (th w) u := by
  unfold th
  refine (tendsto_finset_sum _ fun j _ => ?_).neg
  exact (((c_Ma n h j).continuousAt.mul (c_Kp n h j).continuousAt).div (continuousAt_const.sub (c_ka n h j).continuousAt) (by have := wk hw j h; linarith))
end
/-! ### the densities change evenly along r -/
section
variable {s w : ℝ} {F : ℝ → Fin 6 → ℝ} (hw : w ∈ Icc (1 : ℝ) 2) (h : 0 < s) (n : s ^ 2 ∉ Zs) (cF : ContinuousAt F s)
lemma rcp {G : ℝ → ℝ} (g : ContinuousAt G (s ^ 2)) : ContinuousAt (fun r => G (r ^ 2)) s := ContinuousAt.comp (f := fun r : ℝ => r ^ 2) (x := s) g (sq_d s).continuousAt
lemma vv_ct : ContinuousAt vv s := (vv_d s).continuousAt
include h in
lemma swing_ct {G G' : ℝ → ℝ} (g : ∀ z, z ≠ 0 → HasDerivAt G (G' z) z) (hw : w ∈ Icc (1 : ℝ) 2) : ContinuousAt (fun r => G (w * xx r)) s :=
  ContinuousAt.comp (f := fun r : ℝ => w * xx r) (x := s) (g _ (lz hw h).1.ne').continuousAt (continuousAt_const.mul (xx_d s).continuousAt)
include hw h n cF
lemma dd_ct (i : Fin 6) : ContinuousAt (fun r => dd w r (F r) i) s := by
  have u0 : 0 < s ^ 2 := by positivity
  have hr : s ^ 2 ≠ rr := offr n u0.le
  have f := fun j => continuousAt_pi.1 cF j
  have idc : ContinuousAt (fun r : ℝ => r) s := continuousAt_id
  have cE : ContinuousAt Er s := (Er_d h.le).continuousAt
  have cn := rcp nn_cont.continuousAt (s := s); have cf := rcp ff_cont.continuousAt (s := s); have cp := rcp psi_ct.continuousAt (s := s)
  have cR : ContinuousAt Rr s := idc.mul (cf.pow 2)
  have cq : ContinuousAt qa s := (cf.pow 7).div cn (np s).ne'
  have ce : ContinuousAt ea s := cn.mul cf
  have q0 : qa s ≠ 0 := by have := qa_b h; linarith
  have e0 : ea s ≠ 0 := by have := ea_b h; linarith
  have R0 : Rr s ≠ 0 := by have := (R_b h).1; linarith
  have v0 := (vv0 s).ne'
  have n1 : qa s * s ^ 4 ≠ 0 := mul_ne_zero q0 (by positivity)
  have n2 : 2 * Rr s * s ≠ 0 := mul_ne_zero (mul_ne_zero two_ne_zero R0) h.ne'
  have n3 : 2 * ea s * s ^ 3 ≠ 0 := mul_ne_zero (mul_ne_zero two_ne_zero e0) (by positivity)
  have n4 : 8 * ea s ≠ 0 := mul_ne_zero (by norm_num) e0
  have k : ∀ {a : ℝ}, ContinuousAt (fun _ : ℝ => a) s := by intro a; exact continuousAt_const
  have cw : ContinuousAt ww s := (ww_d h hr).continuousAt
  have cw' : ContinuousAt ww' s := by
    have c1 := rcp (ps1_ct u0 hr)
    exact (((((k.div (idc.pow 2) (by positivity)).neg).sub ((k.mul cp).div cf (fp s).ne')).sub (((k.mul (idc.pow 2)).mul c1).div cf (fp s).ne')).sub (((k.mul (idc.pow 2)).mul (cp.pow 2)).div (cf.pow 2) (pow_ne_zero _ (fp s).ne')))
  have cx : ContinuousAt xx s := (xx_d s).continuousAt
  have cpot : ContinuousAt pot s := ((((k.mul (vv_ct.pow 2)).div (idc.pow 2) (by positivity)).add ((vv_ct.mul cw).pow 2)).sub (vv_ct.mul ((((idc.mul cp).mul (cf.add (k.mul cn))).div (cf.pow 4) (pow_ne_zero _ (fp s).ne') |>.mul cw).add (vv_ct.mul cw')))).sub (k.div (cx.pow 2) (pow_ne_zero _ (xx_p h).ne'))
  have ct := rcp (c_th n u0 hw)
  have c0 := rcp (c_m0 n u0).continuousAt; have c0d := rcp (c_m0d n u0).continuousAt; have c1 := rcp (c_m1 n u0).continuousAt; have cd := rcp (c_de n u0).continuousAt
  have S := swing_ct h (fun z hz => Sz_d hz) hw; have S' := swing_ct (G' := fun z => (6 / z ^ 2 - 1) * Sz z) h (fun z hz => Sd_d hz) hw; have C := swing_ct h (fun z hz => Cz_d hz) hw; have C' := swing_ct (G' := fun z => (6 / z ^ 2 - 1) * Cz z) h (fun z hz => Cd_d hz) hw
  have hhp : ContinuousAt (fun r => hp w r (F r)) s := ((f 0).mul S).add ((f 1).mul C)
  have hhz : ContinuousAt (fun r => hz w r (F r)) s := k.mul (((f 0).mul S').add ((f 1).mul C'))
  have hP : ContinuousAt (fun r => PP w r (F r)) s := (cR.mul hhp).add (((f 5).mul cE).mul k)
  have hY : ContinuousAt (fun r => Yt w r (F r)) s := (k.div (cq.mul (idc.pow 4)) n1).mul hP
  have hX : ContinuousAt (fun r => Xt w r (F r)) s := (k.div ((k.mul cR).mul idc) n2).mul (hhz.add ((vv_ct.mul cw).mul hhp))
  have hta : ContinuousAt (fun r => ta w r (F r)) s := hY.add ((f 2).add ((f 3).div (idc.pow 5) (by positivity)))
  have hal : ContinuousAt (fun r => al w r (F r)) s := hX.add (f 2)
  have hOm : ContinuousAt (fun r => Om w r (F r)) s := (f 4).add ((k.mul c1).mul hta)
  have hs1 : ContinuousAt (fun r => s1 w r (F r)) s := (vv_ct.div cR R0).mul (((((k.mul (idc.pow 5)).mul (f 2)).mul ct)).add (((((idc.pow 4).mul cE).mul hOm).add (((f 5).mul (cE.pow 2)).neg)).mul k))
  have he2 : ContinuousAt (fun r => e2 w r (F r)) s := ((((((k.mul (f 5)).mul cE).div (cq.mul (idc.pow 4)) n1).mul k).add ((((f 5).mul cE).div ((k.mul ce).mul (idc.pow 3)) n3).sub (((idc.pow 2).mul (f 4)).div (k.mul ce) n4)))).add ((((idc.pow 2).mul c0).div ce e0).mul hta)
  have hf2 : ContinuousAt (fun r => f2 w r (F r)) s := (cpot.mul hhp).add ((((k.mul cR).mul vv_ct).mul he2).add ((vv_ct.mul cw).mul hs1))
  have iv : ContinuousAt (fun r => 1 / vv r) s := k.div vv_ct v0
  fin_cases i
  · exact iv.mul ((hs1.mul C').add ((C.mul hf2).mul k))
  · exact iv.neg.mul (((S.mul hf2).mul k).add (hs1.mul S'))
  · exact (f 3).div (idc.pow 6) (by positivity)
  · have cqd : ContinuousAt qd s := ((idc.mul cp).mul ((k.div cf (fp s).ne').add (k.div cn (np s).ne'))).neg
    exact ((((idc.pow 5).mul cqd).mul hY)).add ((((k.mul (idc.pow 6)).mul (f 2)).div cq q0).mul ct)
  · exact (k.mul idc).mul ((((((k.mul cd).mul hal).add ((k.mul c0d).mul hta)).add ((k.mul (c1.div (idc.pow 2) (by positivity))).mul (hal.add (k.mul hta))))).add ((k.mul (f 2)).mul (k.mul ct)))
  · exact (idc.pow 4).mul hOm
end
/-! ### the system -/
theorem sys6 {w : ℝ} (hw : w ∈ Icc (1 : ℝ) 2) : Sys (Fin 6) NN' ups pp6 gg6 (dd w) where
  thin := NN_co
  shut := NN_cl
  pc := p6_c
  p0 := p6_0
  gi i _ h := g6_i i h
  gh i _ h := g6_h i h
  sub := dd_s w
  le s h _ c c0 F hF i := by
    fin_cases i
    · exact (row0 h c0 hF w hw).1
    · exact (row1 h c0 hF w hw).1
    · exact row2 h hF w
    · exact (row3 h c0 hF w hw).1
    · exact (row4 h c0 hF w hw).1
    · exact (row5 h c0 hF w hw).1
  ct F cF i s hs := (dd_ct hw hs.1 hs.2 (cF.continuousAt (Ioi_mem_nhds hs.1)) i).continuousWithinAt
/-- one swing of empty space comes in and goes out: that is what stands at the start -/
def F00 : Fin 6 → ℝ := ![1, 0, 0, 0, 0, 0]
lemma F00_le (i : Fin 6) (r : ℝ) (h : 0 < r) : |F00 i| ≤ pp6 i r := by
  have := (p6_0 i r h).le
  fin_cases i
  · change |(1 : ℝ)| ≤ 1; rw [abs_one]
  all_goals (change |(0 : ℝ)| ≤ _; rw [abs_zero]; exact this)
/-! ### how evenly it changes with w -/
/-- how fast the densities may change with w -/
noncomputable def G6 (i : Fin 6) (r : ℝ) : ℝ := ![9 / 10 * (Er r * √(Er r)), 24 / 10 * (r ^ 5 * Er r ^ 5) * (Er r * √(Er r)), 0, 24 / 10000 * (r ^ 6 * Er r ^ 5), 1 / 1000 * Er r ^ 7, 4 / 100000 * (r ^ 4 * Er r ^ 6)] i
section
variable {r : ℝ}
lemma dc0 : ContinuousOn (fun r => 9 / 10 * (Er r * √(Er r))) (Ici 0) := continuousOn_const.mul (Er_ct.mul sE_ct)
lemma dc1 : ContinuousOn (fun r => 24 / 10 * (r ^ 5 * Er r ^ 5) * (Er r * √(Er r))) (Ici 0) := (continuousOn_const.mul ((idc.pow 5).mul (Er_ct.pow 5))).mul (Er_ct.mul sE_ct)
lemma dc3 : ContinuousOn (fun r => 24 / 10000 * (r ^ 6 * Er r ^ 5)) (Ici 0) := continuousOn_const.mul ((idc.pow 6).mul (Er_ct.pow 5))
lemma dc5 : ContinuousOn (fun r => 4 / 100000 * (r ^ 4 * Er r ^ 6)) (Ici 0) := continuousOn_const.mul ((idc.pow 4).mul (Er_ct.pow 6))
lemma G6_i (i : Fin 6) (h : 0 < r) : IntegrableOn (G6 i) (Dm (ups i) r) := by
  fin_cases i
  · exact up_i dc0 r
  · exact up_i dc1 r
  · exact integrableOn_zero
  · exact up_i dc3 r
  · exact (dn 5 h).1.const_mul _
  · exact up_i dc5 r
lemma i46 (h : 0 < r) : ∫ s in Ioc 0 r, s ^ 4 * Er s ^ 6 = (r * Er r) ^ 5 / 5 := by
  rw [up_eq (q := fun s => s ^ 4 * Er s ^ 6) (Q := fun s => (s * Er s) ^ 5 / 5) h (fun s hs => ((((hasDerivAt_id' s).fun_mul (Er_d hs)).fun_pow 5).div_const 5).congr_deriv ?_) ((idc.pow 4).mul (Er_ct.pow 6))]
  · norm_num
  · have : 1 - s * Er s = Er s := by have p := Er_p hs; unfold Er; field_simp; ring
    calc _ = (s * Er s) ^ 4 * (Er s * (1 - s * Er s)) := by push_cast; ring
      _ = _ := by rw [this]; ring
lemma G6_h (i : Fin 6) (h : 0 < r) : ∫ s in Dm (ups i) r, G6 i s ≤ 3 * pp6 i r := by
  have E := E0 h
  fin_cases i
  · change ∫ s in Ioc 0 r, 9 / 10 * (Er s * √(Er s)) ≤ 3 * 1
    rw [integral_const_mul]; linarith [i32 h]
  · change ∫ s in Ioc 0 r, 24 / 10 * (s ^ 5 * Er s ^ 5) * (Er s * √(Er s)) ≤ 3 * (2 * (r ^ 5 * Er r ^ 5))
    refine (up_le (q := fun s => 24 / 10 * (r ^ 5 * Er r ^ 5) * (Er s * √(Er s))) h dc1 (continuousOn_const.mul (Er_ct.mul sE_ct)) fun s hs l => ?_).trans ?_
    · have := E0 hs; have := sE0 hs; have := pow_le_pow_left₀ (by positivity) (rho_mono hs l) 5; rw [mul_pow, mul_pow] at this; gcongr
    · rw [integral_const_mul]; have := mul_le_mul_of_nonneg_left (i32 h) (by positivity : 0 ≤ 24 / 10 * (r ^ 5 * Er r ^ 5)); have : 0 < r ^ 5 * Er r ^ 5 := by positivity
      linarith
  · change ∫ s in Ioi r, (0 : ℝ) ≤ 3 * (1 / 1000 * Er r ^ 3)
    rw [integral_zero]; positivity
  · change ∫ s in Ioc 0 r, 24 / 10000 * (s ^ 6 * Er s ^ 5) ≤ 3 * (1 / 1000 * (r ^ 6 * Er r ^ 4))
    refine (up_le (q := fun _ => 24 / 10000 * (r ^ 6 * Er r ^ 5)) h dc3 continuousOn_const fun s hs l => ?_).trans ?_
    · have e := E0 hs; have := pow_le_pow_left₀ (by positivity) (rho_mono hs l) 5; rw [mul_pow, mul_pow] at this
      calc 24 / 10000 * (s ^ 6 * Er s ^ 5) = 24 / 10000 * (s * (s ^ 5 * Er s ^ 5)) := by ring
        _ ≤ 24 / 10000 * (r * (r ^ 5 * Er r ^ 5)) := by gcongr
        _ = _ := by ring
    · rw [setIntegral_const, Real.volume_real_Ioc_of_le h.le, smul_eq_mul]
      have : r * Er r ≤ 1 := by rw [rrh h]; exact rh1 h
      have := mul_le_mul_of_nonneg_left this (by positivity : 0 ≤ r ^ 6 * Er r ^ 4); have : 0 < r ^ 6 * Er r ^ 4 := by positivity
      nlinarith
  · change ∫ s in Ioi r, 1 / 1000 * Er s ^ (5 + 2) ≤ 3 * (1 / 4000 * Er r ^ 6)
    rw [integral_const_mul, (dn 5 h).2]; have : 0 < Er r ^ 6 := by positivity
    norm_num; linarith
  · change ∫ s in Ioc 0 r, 4 / 100000 * (s ^ 4 * Er s ^ 6) ≤ 3 * (1 / 4000 * (r ^ 5 * Er r ^ 5))
    rw [integral_const_mul, i46 h, mul_pow]; have : 0 < r ^ 5 * Er r ^ 5 := by positivity
    linarith
/-- the densities for two values of w -/
lemma G6_l {w w' : ℝ} (hw : w ∈ Icc (1 : ℝ) 2) (hw' : w' ∈ Icc (1 : ℝ) 2) (h : 0 < r) {F : Fin 6 → ℝ} (hF : ∀ j, |F j| ≤ 2 * pp6 j r) (i : Fin 6) : |dd w r F i - dd w' r F i| ≤ |w - w'| * G6 i r := by
  have E := E0 h; have E1 := E1 h; have s0 := sE0 h; have a := abs_nonneg (w - w')
  have go : ∀ {c a b : ℝ}, a * Er r ≤ 2 * c * b → c * 2 = Er r * (c / Er r * 2) → a ≤ b * (2 * c / Er r) := fun {c a b} h _ => by rw [mul_div_assoc', le_div_iff₀ E]; linarith
  have e : ∀ c : ℝ, c * 2 = Er r * (c / Er r * 2) := fun c => by field_simp
  fin_cases i
  · refine (go ((row0 h zero_le_two hF w hw).2 w' hw') (e _)).trans (mul_le_mul_of_nonneg_left (le_of_eq ?_) a)
    change 2 * (45 / 100 * (Er r ^ 2 * √(Er r))) / Er r = 9 / 10 * (Er r * √(Er r)); field_simp; ring
  · refine (go ((row1 h zero_le_two hF w hw).2 w' hw') (e _)).trans (mul_le_mul_of_nonneg_left (le_of_eq ?_) a)
    change 2 * (12 / 10 * (r ^ 5 * Er r ^ 5) * (Er r ^ 2 * √(Er r))) / Er r = 24 / 10 * (r ^ 5 * Er r ^ 5) * (Er r * √(Er r)); field_simp; ring
  · change |F 3 / r ^ 6 - F 3 / r ^ 6| ≤ |w - w'| * 0; simp
  · refine (go ((row3 h zero_le_two hF w hw).2 w' hw') (e _)).trans (mul_le_mul_of_nonneg_left (le_of_eq ?_) a)
    change 2 * (12 / 10000 * (r ^ 6 * Er r ^ 6)) / Er r = 24 / 10000 * (r ^ 6 * Er r ^ 5); field_simp; ring
  · refine (go ((row4 h zero_le_two hF w hw).2 w' hw') (e _)).trans (mul_le_mul_of_nonneg_left (le_of_eq ?_) a)
    change 2 * (5 / 10000 * Er r ^ 8) / Er r = 1 / 1000 * Er r ^ 7; field_simp; ring
  · have := (row5' h zero_le_two hF w hw).2 w' hw'
    rw [sub_sub_sub_cancel_right] at this
    refine (go this (e _)).trans (mul_le_mul_of_nonneg_left ?_ a)
    change 2 * (2 / 100000 * (r ^ 4 * Er r ^ 11)) / Er r ≤ 4 / 100000 * (r ^ 4 * Er r ^ 6)
    have := mn h 4 6 0 4
    calc _ = 4 / 100000 * (r ^ 4 * Er r ^ 10) := by field_simp; ring
      _ ≤ _ := by gcongr
end
/-! ### the answer -/
theorem ans {w : ℝ} (hw : w ∈ Icc (1 : ℝ) 2) : ∃ F : ℝ → Fin 6 → ℝ, ContinuousOn F (Ioi 0) ∧ (∀ r, 0 < r → ∀ i, |F r i| ≤ 2 * pp6 i r) ∧ ∀ r, 0 < r → ∀ i, F r i = F00 i + J (ups i) r fun s => dd w s (F s) i :=
  fix (sys6 hw) F00 F00_le
/-- the six, for every w from 1 to 2, at the distance r -/
noncomputable def Fs (w : Icc (1 : ℝ) 2) : ℝ → Fin 6 → ℝ := (ans w.2).choose
section
variable (w w' : Icc (1 : ℝ) 2) {r : ℝ} (h : 0 < r)
lemma Fs_ct : ContinuousOn (Fs w) (Ioi 0) := (ans w.2).choose_spec.1
include h
lemma Fs_b (i : Fin 6) : |Fs w r i| ≤ 2 * pp6 i r := (ans w.2).choose_spec.2.1 r h i
lemma Fs_e (i : Fin 6) : Fs w r i = F00 i + J (ups i) r fun s => dd w s (Fs w s) i := (ans w.2).choose_spec.2.2 r h i
/-- THE ANSWER CHANGES EVENLY WITH w, at all distances alike -/
theorem Fs_l (i : Fin 6) : |Fs w r i - Fs w' r i| ≤ 6 * |(w : ℝ) - w'| * pp6 i r := by
  have := near (sys6 w.2) (sys6 w'.2) (Fs_ct w) (Fs_ct w') (fun r h => Fs_b w h) (fun r h => Fs_b w' h) (fun r h => Fs_e w h) (fun r h => Fs_e w' h) (abs_nonneg ((w : ℝ) - w')) (by norm_num : (0 : ℝ) ≤ 3) (fun i r h => G6_i i h) (fun i r h => G6_h i h) (fun s hs _ F hF i => G6_l w.2 w'.2 hs hF i) r h i
  linarith
/-- and it does what the equations say -/
theorem Fs_d (n : r ^ 2 ∉ Zs) (i : Fin 6) : HasDerivAt (fun r => Fs w r i) (dd w r (Fs w r) i) r := by
  have H := sys6 w.2
  have D := fun r (h : 0 < r) => (H.dens (Fs_ct w) zero_le_two (fun r h => Fs_b w h) i h).2
  have c : ContinuousAt (fun s => dd w s (Fs w s) i) r := dd_ct w.2 h n ((Fs_ct w).continuousAt (Ioi_mem_nhds h)) i
  have sm : StronglyMeasurableAtFilter (fun s => dd w s (Fs w s) i) (𝓝 r) := by
    refine ContinuousAt.stronglyMeasurableAtFilter (s := Ioi 0 \ NN') (isOpen_Ioi.sdiff NN_cl) (fun x hx => dd_ct w.2 hx.1 hx.2 ((Fs_ct w).continuousAt (Ioi_mem_nhds hx.1)) i) r ⟨h, n⟩
  have k := (intervalIntegral.integral_hasDerivAt_right (a := r) (by simp) sm c).const_add (F00 i + J (ups i) r fun s => dd w s (Fs w s) i)
  refine k.congr_of_eventuallyEq ?_
  filter_upwards [Ioi_mem_nhds h] with y hy
  rw [Fs_e w hy, J_step h hy D, add_assoc]
end
end LCC17
