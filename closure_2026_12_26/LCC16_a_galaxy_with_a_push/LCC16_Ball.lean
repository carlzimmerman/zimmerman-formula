import LCC16_Flux
import LCC14_Cloud
/-! The galaxy put together: fields, matter, the thin set where slopes jump; it is a galaxy in LCC14's sense. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC16
open LCC1 LCC2 LCC3 LCC14
open LCC9 (stiff door carry slope_under dir)
variable {u : ℝ} {x : Space} {e : Event}

/-- the slope in u of the push's potential -/
noncomputable def Y1 (u : ℝ) : ℝ := -(nn u * ff u * sl u / (2 * √u))
noncomputable def YY (u : ℝ) : ℝ := ∫ s in (0 : ℝ)..u, Y1 s
/-- calm charge, and ordinary matter -/
noncomputable def mc (u : ℝ) : ℝ := if u < 1 then 3 * ph 1 else if u < 4 then 3 * ph u + 2 * u * ph1 u else 0
noncomputable def mo (u : ℝ) : ℝ := if u < rr then ff u * (3 * ga - ff u ^ 5 * cc.W (ll u)) - mc u else 0
/-- where slopes jump: at u = 1, 4, where matter ends, where the push sets in, and where the law begins -/
def Zs : Set ℝ := {u | 0 ≤ u ∧ (u = 1 ∨ u = 4 ∨ u = rr ∨ ll u = door cc ∨ sl u = cc.edge)}
def gz : Set Space := {x | ‖x‖ ^ 2 ∈ Zs}
noncomputable def gs : Rest := ⟨fun x => nn (‖x‖ ^ 2), fun x => ff (‖x‖ ^ 2), fun x => YY (‖x‖ ^ 2), fun x => -pp (‖x‖ ^ 2) • x, 0⟩
noncomputable def gk : Fin 2 → Kind := ![⟨fun x => mo (‖x‖ ^ 2), fun _ => 0, 0⟩, ⟨fun x => mc (‖x‖ ^ 2), fun x => mc (‖x‖ ^ 2), 1⟩]
lemma gk0 : gk 0 = ⟨fun x => mo (‖x‖ ^ 2), fun _ => 0, 0⟩ := rfl
lemma gk1 : gk 1 = ⟨fun x => mc (‖x‖ ^ 2), fun x => mc (‖x‖ ^ 2), 1⟩ := rfl
lemma load_gs (x : Space) : load gs x = ll (‖x‖ ^ 2) := by
  change ‖-pp (‖x‖ ^ 2) • x‖ / _ = _
  rw [norm_smul, norm_neg, Real.norm_of_nonneg (pp_pos _).le]; unfold ll; rw [Real.sqrt_sq (norm_nonneg _)]; rfl

/-! ### the thin set -/
lemma Zs_cl : IsClosed Zs := by
  have : Zs = Ici 0 ∩ ({1} ∪ ({4} ∪ ({rr} ∪ (ll ⁻¹' {door cc} ∪ sl ⁻¹' {cc.edge})))) := by ext u; simp [Zs]; intro _; tauto
  rw [this]
  exact isClosed_Ici.inter (isClosed_singleton.union (isClosed_singleton.union (isClosed_singleton.union ((isClosed_singleton.preimage ll_cont).union (isClosed_singleton.preimage sl_cont)))))
lemma ff_anti : Antitone ff := antitone_of_deriv_nonpos (fun u => (ff_d u).differentiableAt) fun u => by rw [(ff_d u).deriv]; linarith [psi_pos u]
lemma up_in : StrictMonoOn ll (Icc 0 1) := fun a ha b hb h => by
  have s : √a < √b := Real.sqrt_lt_sqrt ha.1 h
  have p : 0 < ph 1 := by have := (ph_b (t := 1) le_rfl (by norm_num)).1; linarith [ga0]
  have f : ff b ^ 4 ≤ ff a ^ 4 := pow_le_pow_left₀ (ff_pos b).le (ff_anti h.le) 4
  unfold ll; rw [pp_in ha.2, pp_in hb.2]
  exact div_lt_div₀ (mul_lt_mul_of_pos_left s p) f (by positivity) (pow_pos (ff_pos b) 4)
lemma down_out : StrictAntiOn ll (Ici 4) := by
  have m : StrictMonoOn (fun u => u * ff u ^ 4) (Ici 4) := by
    have d : ∀ u, HasDerivAt (fun u => u * ff u ^ 4) (1 * ff u ^ 4 + u * (4 * ff u ^ 3 * -(psi u / 2))) u := fun u => by
      have := (hasDerivAt_id u).mul ((ff_d u).pow 4); refine this.congr_deriv ?_; simp
    refine strictMonoOn_of_deriv_pos (convex_Ici 4) (fun u _ => (d u).continuousAt.continuousWithinAt) fun u hu => ?_
    rw [interior_Ici] at hu; rw [(d u).deriv]
    have p : (0 : ℝ) ≤ u := by have : (4 : ℝ) < u := hu; linarith
    have a := psi_far p; have b := ff_ge u; have c : 0 < ff u ^ 3 := pow_pos (ff_pos u) 3
    have g : ga * rr / 2 ≤ 1 / 10 := by unfold ga rr; norm_num
    have : 0 < ff u ^ 3 * (ff u - 2 * (psi u * u)) := mul_pos c (by linarith)
    linarith
  intro a ha b hb h
  have a4 : (4 : ℝ) ≤ a := ha
  have b4 : (4 : ℝ) ≤ b := hb
  have p : 0 < ph 4 := by have := (ph_b (t := 4) (by norm_num) le_rfl).1; linarith [ga0]
  have k : ∀ u : ℝ, 4 ≤ u → ll u = ph 4 * 8 / (u * ff u ^ 4) := fun u h => by
    have q : 0 < u := by linarith
    have := Real.sqrt_pos.2 q; have := ff_pos u
    unfold ll; rw [pp_out h]; field_simp
  rw [k a a4, k b b4]
  have q : 0 < a := by linarith
  exact div_lt_div_of_pos_left (by positivity) (by have := ff_pos a; positivity) (m ha hb h)
lemma one_level (v : ℝ) : ({u | 0 ≤ u ∧ ll u = v} \ Ioo 1 4).Countable := by
  have a : ({u | 0 ≤ u ∧ ll u = v} ∩ Icc 0 1).Subsingleton := fun a ha b hb => up_in.injOn ha.2 hb.2 (ha.1.2.trans hb.1.2.symm)
  have b : ({u | 0 ≤ u ∧ ll u = v} ∩ Ici 4).Subsingleton := fun a ha b hb => down_out.injOn ha.2 hb.2 (ha.1.2.trans hb.1.2.symm)
  refine (a.countable.union b.countable).mono fun u hu => ?_
  by_cases h : u ≤ 1
  · exact .inl ⟨hu.1, hu.1.1, h⟩
  · exact .inr ⟨hu.1, not_lt.1 fun h' => hu.2 ⟨not_le.1 h, h'⟩⟩
lemma edge0 : 0 < cc.edge := by rw [cc_edge]; norm_num
lemma Zs_co : Zs.Countable := by
  refine (((countable_singleton 1).union ((countable_singleton 4).union (countable_singleton rr))).union ((one_level (door cc)).union (one_level (carry cc cc.edge)))).mono fun u hu => ?_
  obtain ⟨p, h | h | h | h | h⟩ := hu
  · exact .inl (.inl h)
  · exact .inl (.inr (.inl h))
  · exact .inl (.inr (.inr h))
  · refine .inr (.inl ⟨⟨p, h⟩, fun q => ?_⟩)
    have := sl_edge q.1.le q.2.le; have z : sl u = 0 := by unfold sl; rw [h]; exact slope_under cc le_rfl
    rw [z] at this; exact absurd this (not_lt.2 edge0.le)
  · refine .inr (.inr ⟨⟨p, ?_⟩, fun q => (sl_edge q.1.le q.2.le).ne' h⟩)
    have d : door cc < ll u := by
      by_contra n; have : sl u = 0 := slope_under cc (not_lt.1 n)
      rw [h] at this; exact edge0.ne' this
    have := LCC14.carry_slope cc d; rw [← this]; congr 1
lemma gz_cl : IsClosed gz := Zs_cl.preimage (by fun_prop)
lemma gz_null : volume gz = 0 := rnd_null Zs_co
section
variable (h : u ∉ Zs) (h0 : 0 ≤ u)
include h h0
lemma off1 : u ≠ 1 := fun q => h ⟨h0, .inl q⟩
lemma off4 : u ≠ 4 := fun q => h ⟨h0, .inr (.inl q)⟩
lemma offr : u ≠ rr := fun q => h ⟨h0, .inr (.inr (.inl q))⟩
lemma offd : ll u ≠ door cc := fun q => h ⟨h0, .inr (.inr (.inr (.inl q)))⟩
lemma offe : sl u ≠ cc.edge := fun q => h ⟨h0, .inr (.inr (.inr (.inr q)))⟩
end
lemma shell_off (h1 : 1 < u) (h4 : u < 4) : u ∉ Zs := by
  rintro ⟨_, h | h | h | h | h⟩
  · exact h1.ne' h
  · exact h4.ne h
  · exact (h4.trans rr4).ne h
  · have := sl_edge h1.le h4.le; have z : sl u = 0 := by unfold sl; rw [h]; exact slope_under cc le_rfl
    rw [z] at this; exact absurd this (not_lt.2 edge0.le)
  · exact (sl_edge h1.le h4.le).ne' h

/-! ### the push's potential -/
/-- where all is smooth -/
def Us : Set ℝ := {u | u < 1 / 4} ∪ {u | (0 < u ∧ u ≠ 1 ∧ u ≠ 4 ∧ u ≠ rr) ∧ ll u ∈ fine cc}
lemma Us_op : IsOpen Us := by
  refine isOpen_Iio.union (IsOpen.inter ?_ ((fine_open cc).preimage ll_cont))
  exact isOpen_Ioi.inter (isOpen_ne.inter (isOpen_ne.inter isOpen_ne))
lemma in_Us (h : u ∉ Zs) (h0 : 0 ≤ u) : u ∈ Us := by
  by_cases q : u < 1 / 4
  · exact .inl q
  · exact .inr ⟨⟨by linarith [not_lt.1 q], off1 h h0, off4 h h0, offr h h0⟩, offd h h0, offe h h0⟩
lemma sl_cd (h : u ∈ Us) : ContDiffAt ℝ ∞ sl u := by
  rcases h with h | ⟨⟨p, a, b, c⟩, f⟩
  · exact contDiffAt_const.congr_of_eventuallyEq (by filter_upwards [Iio_mem_nhds h] with y hy; exact sl_low hy)
  · exact (slope_cd cc cc_1 f).comp u (ll_cd p a b c)
lemma Wl_cd (h : u ∈ Us) : ContDiffAt ℝ ∞ (fun u => cc.W (ll u)) u := by
  rcases h with h | ⟨⟨p, a, b, c⟩, f⟩
  · exact contDiffAt_const.congr_of_eventuallyEq (by filter_upwards [Iio_mem_nhds h] with y hy; exact W_low hy)
  · exact (W_cd cc cc_1 f).comp u (ll_cd p a b c)
lemma Y1_cd (h : u ∈ Us) : ContDiffAt ℝ ∞ Y1 u := by
  rcases id h with q | ⟨⟨p, a, b, c⟩, f⟩
  · exact contDiffAt_const.congr_of_eventuallyEq (f := fun _ => (0 : ℝ)) (by filter_upwards [Iio_mem_nhds q] with y hy; unfold Y1; rw [sl_low hy]; simp)
  · have := Real.sqrt_pos.2 p
    exact ((((nn_cd c).mul (ff_cd c)).mul (sl_cd h)).div (contDiffAt_const.mul (Real.contDiffAt_sqrt p.ne')) (by positivity)).neg
lemma Y1_lat (u : ℝ) : Lat Y1 u := by
  by_cases q : u < 1 / 4
  · exact (Lat.const (0 : ℝ)).congr (by filter_upwards [Iio_mem_nhds q] with y hy; unfold Y1; rw [sl_low hy]; simp)
  · have p : 0 < u := by linarith [not_lt.1 q]
    have := Real.sqrt_pos.2 p
    exact ((((nn_lat u).mul (ff_lat u)).mul (sl_lat p)).div ((Lat.const 2).mul (.of (Real.contDiffAt_sqrt p.ne'))) (by positivity)).neg
lemma YY_d (u : ℝ) : HasDerivAt YY (Y1 u) u := by
  have c : Continuous Y1 := continuous_iff_continuousAt.2 fun u => (Y1_lat u).cont
  exact (c.integral_hasStrictDerivAt 0 u).hasDerivAt
lemma YY_cd (h : u ∈ Us) : ContDiffAt ℝ ∞ YY u := cd_up Us_op (fun u _ => YY_d u) (fun _ h => Y1_cd h) h

/-! ### matter -/
lemma mc_in (h : u < 1) : mc u = 3 * ph 1 := ite_eq_left h
lemma mc_mid (h : 1 ≤ u) (h' : u < 4) : mc u = 3 * ph u + 2 * u * ph1 u := by unfold mc; rw [ite_eq_right (not_lt.2 h), ite_eq_left h']
lemma mc_out (h : 4 ≤ u) : mc u = 0 := by unfold mc; rw [ite_eq_right (by linarith), ite_eq_right (not_lt.2 h)]
lemma mo_in (h : u < rr) : mo u = ff u * (3 * ga - ff u ^ 5 * cc.W (ll u)) - mc u := ite_eq_left h
lemma mo_out (h : rr ≤ u) : mo u = 0 := ite_eq_right (not_lt.2 h)
lemma mc_b (u : ℝ) : 0 ≤ mc u ∧ mc u ≤ 28 / 10 * ga := by
  have g := ga0
  rcases lt_or_ge u 1 with h | h
  · rw [mc_in h]; obtain ⟨a, b⟩ := ph_b (t := 1) le_rfl (by norm_num); constructor <;> linarith
  · rcases lt_or_ge u 4 with q | q
    · rw [mc_mid h q]; obtain ⟨a, b⟩ := calm_b h q.le; constructor <;> linarith
    · rw [mc_out q]; constructor <;> linarith
lemma mc_shell (h : 1 ≤ u) (h' : u < 4) : ga ≤ mc u := by rw [mc_mid h h']; exact (calm_b h h'.le).1
/-- all matter, in the ball -/
lemma all_b (h : 0 ≤ u) : 299 / 100 * ga ≤ ff u * (3 * ga - ff u ^ 5 * cc.W (ll u)) ∧ ff u * (3 * ga - ff u ^ 5 * cc.W (ll u)) ≤ 301 / 100 * ga := by
  obtain ⟨w0, w1⟩ := W_b u
  have f1 := ff_ge u; have f2 := ff_le h
  have f5 : ff u ^ 5 ≤ 2 := (pow_le_pow_left₀ (by linarith) f2 5).trans (by norm_num)
  have f5' : 0 < ff u ^ 5 := pow_pos (ff_pos u) 5
  have g : ga = 1 / 20000000 := rfl
  have a : ff u ^ 5 * cc.W (ll u) ≤ 2 * (1 / 100000000000000) := mul_le_mul f5 w1 w0 (by norm_num)
  have b : 0 ≤ ff u ^ 5 * cc.W (ll u) := by positivity
  rw [g]; constructor <;> nlinarith
lemma mo_b (h : 0 ≤ u) : 0 ≤ mo u ∧ mo u ≤ 301 / 100 * ga := by
  have g := ga0
  rcases lt_or_ge u rr with q | q
  · rw [mo_in q]; obtain ⟨a, b⟩ := all_b h; obtain ⟨c, d⟩ := mc_b u; constructor <;> linarith
  · rw [mo_out q]; constructor <;> linarith
lemma mo_shell (h : 0 ≤ u) (h' : u < rr) : ga / 10 ≤ mo u := by rw [mo_in h']; obtain ⟨a, b⟩ := all_b h; obtain ⟨c, d⟩ := mc_b u; linarith [ga0]
lemma both_b (h : 0 ≤ u) : mo u + mc u ≤ 301 / 100 * ga := by
  rcases lt_or_ge u rr with q | q
  · rw [mo_in q]; linarith [(all_b h).2]
  · rw [mo_out q, mc_out (rr4.le.trans q)]; linarith [ga0]
lemma ph1_cd (h1 : 1 ≤ u) (h4 : u ≤ 4) : ContDiffAt ℝ ∞ ph1 u := by
  obtain ⟨a, b, c, d⟩ := band h1 h4; obtain ⟨e1, e2⟩ := EE_c h1 h4
  have p : 0 < u := by linarith
  have E := EE_cd (t := u) p (by linarith) (by linarith)
  have hn : nI u ≠ 0 := by linarith
  have hf : fI u ≠ 0 := by linarith
  have h0 : 1 + EE u ≠ 0 := by linarith
  have cn : ContDiffAt ℝ ∞ nI u := by unfold nI; fun_prop
  have cf : ContDiffAt ℝ ∞ fI u := by unfold fI; fun_prop
  have cB : ContDiffAt ℝ ∞ BB u := (contDiffAt_const.div (contDiffAt_const.add E) h0).add contDiffAt_const
  have c1 : ContDiffAt ℝ ∞ EE1 u := E.mul (((contDiffAt_const.div (contDiffAt_const.mul contDiffAt_id) (show 2 * u ≠ 0 by positivity)).sub (contDiffAt_const.div cn hn)).add (contDiffAt_const.div cf hf))
  exact contDiffAt_const.mul ((((((contDiffAt_const.mul cn).sub (cf.mul contDiffAt_const)).div (cn.pow 2) (pow_ne_zero _ hn)).mul cB)).add ((cf.div cn hn).mul (c1.neg.div ((contDiffAt_const.add E).pow 2) (pow_ne_zero _ h0))))
lemma mc_cd (h1 : u ≠ 1) (h4 : u ≠ 4) : ContDiffAt ℝ ∞ mc u := by
  rcases lt_or_gt_of_ne h1 with h | h
  · exact contDiffAt_const.congr_of_eventuallyEq (by filter_upwards [Iio_mem_nhds h] with y hy; exact mc_in hy)
  · rcases lt_or_gt_of_ne h4 with q | q
    · have k : ContDiffAt ℝ ∞ (fun u => 3 * ph u + 2 * u * ph1 u) u := (contDiffAt_const.mul (ph_cd h.le q.le)).add ((contDiffAt_const.mul contDiffAt_id).mul (ph1_cd h.le q.le))
      refine k.congr_of_eventuallyEq ?_
      filter_upwards [Ioi_mem_nhds h, Iio_mem_nhds q] with y hy hy'; exact mc_mid (le_of_lt hy) hy'
    · exact contDiffAt_const.congr_of_eventuallyEq (by filter_upwards [Ioi_mem_nhds q] with y hy; exact mc_out (le_of_lt hy))
lemma mo_cd (h : u ∉ Zs) (h0 : 0 ≤ u) : ContDiffAt ℝ ∞ mo u := by
  have c := offr h h0
  rcases lt_or_gt_of_ne c with q | q
  · have k : ContDiffAt ℝ ∞ (fun u => ff u * (3 * ga - ff u ^ 5 * cc.W (ll u)) - mc u) u := ((ff_cd c).mul (contDiffAt_const.sub (((ff_cd c).pow 5).mul (Wl_cd (in_Us h h0))))).sub (mc_cd (off1 h h0) (off4 h h0))
    refine k.congr_of_eventuallyEq ?_
    filter_upwards [Iio_mem_nhds q] with y hy; exact mo_in hy
  · exact contDiffAt_const.congr_of_eventuallyEq (by filter_upwards [Ioi_mem_nhds q] with y hy; exact mo_out (le_of_lt hy))

/-! ### it is a galaxy -/
lemma nsq0 (x : Space) : 0 ≤ ‖x‖ ^ 2 := sq_nonneg _
lemma rnd_jump {F : ℝ → ℝ} (h : ∀ u, u ∉ Zs → 0 ≤ u → ContDiffAt ℝ ∞ F u) {B : ℝ} (b : ∀ u, 0 ≤ u → 0 ≤ F u ∧ F u ≤ B) : Jump gz univ fun e => F (‖place e‖ ^ 2) :=
  ⟨fun e _ hz => rnd_cd (h _ hz (nsq0 _)), fun C _ _ => ⟨B, fun e _ => by obtain ⟨p, q⟩ := b _ (nsq0 (place e)); rw [Real.norm_of_nonneg p]; exact q⟩⟩
theorem ball_home : Home cc gk gs gz where
  closed := gz_cl
  thin := gz_null
  low := cc_1
  n0 _ := nn_pos (nsq0 _)
  f0 _ := ff_pos _
  n := rnd_soft (F := nn) (F1 := fun u => psi u / 2) (fun u _ => nn_d u) (fun u _ => (psi_lat u).div (Lat.const 2) two_ne_zero) fun e hz => nn_cd (offr hz (nsq0 _))
  f := rnd_soft (F := ff) (F1 := fun u => -(psi u / 2)) (fun u _ => ff_d u) (fun u _ => ((psi_lat u).div (Lat.const 2) two_ne_zero).neg) fun e hz => ff_cd (offr hz (nsq0 _))
  Y := rnd_soft (F := YY) (F1 := Y1) (fun u _ => YY_d u) (fun u _ => Y1_lat u) fun e hz => YY_cd (in_Us hz (nsq0 _))
  P := by
    refine Kink.jump (.of isOpen_univ (fun e _ hz => ?_) fun e _ => ?_) isOpen_univ
    · exact (rnd_cd (pp_cd (off1 hz (nsq0 _)) (off4 hz (nsq0 _)))).neg.smul place_cd.contDiffAt
    · have a : Lat (fun z => pp (far2 z)) e := rnd_lat (pp_lat _)
      have b : Lat place e := .of (place_cd.contDiffAt.of_le (by simp))
      exact (a.pair b).post (φ := fun p : ℝ × Space => -p.1 • p.2) (by fun_prop)
  M j := by
    fin_cases j
    · exact rnd_jump (fun u h h0 => mo_cd h h0) fun u h => mo_b h
    · exact rnd_jump (fun u h h0 => mc_cd (off1 h h0) (off4 h h0)) fun u _ => mc_b u
  m j := by
    fin_cases j
    · exact rnd_jump (F := fun _ => 0) (fun u _ _ => contDiffAt_const) (B := 0) fun _ _ => ⟨le_rfl, le_rfl⟩
    · exact rnd_jump (fun u h h0 => mc_cd (off1 h h0) (off4 h h0)) fun u _ => mc_b u
  ends := ⟨4, fun j x h => by
    have r : rr ≤ ‖x‖ ^ 2 := by have : (16 : ℝ) ≤ ‖x‖ ^ 2 := by nlinarith
                                unfold rr; linarith
    fin_cases j
    · exact ⟨mo_out r, rfl⟩
    · exact ⟨mc_out (rr4.le.trans r), mc_out (rr4.le.trans r)⟩⟩
  door x hz := by have := load_gs x; unfold load at this; rw [this]; exact offd hz (nsq0 _)
  edge x hz := by have := load_gs x; unfold load at this; rw [this]; exact offe hz (nsq0 _)
end LCC16
