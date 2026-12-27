import LCC16_Halo
/-! S1: a weak galaxy with a working push, and a ripple around it, written out. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC16
open LCC1 LCC2 LCC3 LCC14
open LCC4 (HasD D_near D_comm)
open LCC9 (stiff door carry dir lap grad spread)
open LCC10 (hmul one Shape)
set_option linter.unusedSectionVars false
variable {u : ℝ} {e : Event} {F F1 : ℝ → ℝ}

/-- smooth and nothing beyond the distance 2: it fades as it should -/
lemma ends_far {F : Event → ℝ} (cF : ContDiff ℝ ∞ F) (off : ∀ e, 2 < ‖place e‖ → F e = 0) : Fades univ F ∧ Drops univ F := by
  have key : ∀ {F : Event → ℝ}, ContDiff ℝ ∞ F → (∀ e, 2 < ‖place e‖ → F e = 0) → ∀ t t' : ℝ, ∃ B, 0 ≤ B ∧ ∀ e, e 0 ∈ Icc t t' → |F e| ≤ B / (1 + ‖place e‖) ^ 2 := fun {F} cF off t t' => by
    have cK : IsCompact ((fun q : ℝ × Space => pt q.1 q.2) '' (Icc t t' ×ˢ Metric.closedBall (0 : Space) 2)) := (isCompact_Icc.prod (isCompact_closedBall _ _)).image pt_cd.continuous
    obtain ⟨B, b⟩ := cK.exists_bound_of_continuousOn cF.continuous.continuousOn
    refine ⟨9 * |B|, by positivity, fun e he => ?_⟩
    have r := one_far (place e)
    by_cases q : ‖place e‖ ≤ 2
    · have a := b e ⟨(e 0, place e), ⟨he, by simpa using q⟩, pt_place e⟩
      rw [le_div_iff₀ (by positivity)]
      have p : (1 + ‖place e‖) ^ 2 ≤ 9 := by nlinarith [norm_nonneg (place e)]
      calc |F e| * (1 + ‖place e‖) ^ 2 ≤ |B| * 9 := mul_le_mul (a.trans (le_abs_self B)) p (by positivity) (abs_nonneg _)
        _ = _ := by ring
    · rw [off e (not_le.1 q), abs_zero]; positivity
  have offD : ∀ c e, 2 < ‖place e‖ → D c F e = 0 := fun c e he => by
    have o : ∀ᶠ z in 𝓝 e, F z = 0 := by filter_upwards [(isOpen_lt continuous_const (place_cd.continuous.norm)).mem_nhds he] with z hz; exact off z hz
    rw [D_near (F := fun _ => 0) o c, D00]
  refine ⟨fun t t' _ => ?_, fun t t' _ => ?_⟩
  · obtain ⟨B, B0, b⟩ := key cF off t t'
    choose C C0 c using fun i : Fin 3 => key (D_cd cF i.succ) (offD i.succ) t t'
    have S0 : 0 ≤ ∑ i, C i := Finset.sum_nonneg fun i _ => C0 i
    refine ⟨B + ∑ i, C i, fun e he => ?_⟩
    have r := one_far (place e); have r1 : 1 ≤ 1 + ‖place e‖ := by linarith [norm_nonneg (place e)]
    constructor
    · refine (b e he).trans ?_
      rw [div_le_div_iff₀ (by positivity) r]
      nlinarith [mul_nonneg S0 (by positivity : 0 ≤ (1 + ‖place e‖) ^ 2), mul_le_mul_of_nonneg_left r1 (mul_nonneg B0 r.le)]
    · refine (grad_le_sum F e).trans ((Finset.sum_le_sum fun i _ => c i e he).trans ?_)
      rw [← Finset.sum_div]; exact div_le_div_of_nonneg_right (by linarith) (by positivity)
  · obtain ⟨B, _, b⟩ := key cF off t t'; exact ⟨B, b⟩

/-! ### how fast it changes -/
noncomputable def xr : Fin 2 → Event → Space := ![fun _ => 0, fun e => th (far2 e) • axle (place e)]
lemma xr_1 (l : Fin 3) (z : Event) : xr 1 z l = th (far2 z) * ax l z := by change th (far2 z) * axle (place z) l = _; rw [ax_eq]
lemma gr_rate : rate gr = ⟨fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, xr⟩ := by
  have b : ∀ i, (D 0 fun z => gr.b z i) = fun _ => 0 := fun i => funext fun z => by simp only [gr_b]; exact st_t w0_cd (ax_t i z)
  have x : (fun (j : Fin 2) e => (WithLp.toLp 2 fun i => D 0 (fun z => gr.x j z i) e : Space)) = xr := funext fun j => by
    fin_cases j
    · funext e; ext i; exact D00 0
    · funext e; ext i; change D 0 (fun z => gr.x 1 z i) e = xr 1 e i; simp only [gr_x, xr_1]; exact (x1_t i e).v
  unfold LCC14.rate; rw [x]; simp only [b]; unfold gr; simp only [ebb0, PiLp.zero_apply, Pi.zero_apply, D00, vec0]; rfl
lemma xr_cd (j : Fin 2) : ContDiff ℝ ∞ (xr j) := by
  fin_cases j
  · exact contDiff_const
  · exact sm_vec fun l => by
      change ContDiff ℝ ∞ fun z => xr 1 z l
      simp only [xr_1]; exact (th_cd.comp far2_cd).mul (ax_cd l)
theorem gr_fair' : Fair gz univ (rate gr) := by
  have o := isOpen_univ (X := ℝ)
  rw [gr_rate]
  exact ⟨k00 o, k00 o, Soft.sm o contDiff_const, s00 o, s00 o, k00 o, j00 o, fun j => jsm o (xr_cd j), fun j => jsm o (sm_vec fun i => D_cd (vec_i (xr_cd j) i) 0), fun _ _ _ _ => rfl, fun _ _ => Finset.sum_const_zero⟩
lemma beyond (h : 2 < ‖place e‖) : place e ∉ {x : Space | ‖x‖ ^ 2 ∈ Icc (3 / 2 : ℝ) (7 / 2)} := fun q => by
  have : ‖place e‖ ^ 2 ≤ 7 / 2 := q.2
  nlinarith
theorem gr_Far : Far univ gr where
  a := id0.fades _
  d := id0.fades _
  s _ _ := id0.fades _
  s' _ _ := by rw [show (D 0 fun e => gr.s e _ _) = fun _ => 0 from funext fun e => D00 0]; exact id0.drops _
  b i := (ends_far (vec_i b_cd i) fun e h => by rw [(gr_far (beyond h)).1]; rfl).1
  u := id0.fades _
  p _ := id0.drops _
theorem gr_Far' : Far univ (rate gr) := by
  rw [gr_rate]
  exact { a := id0.fades _, d := id0.fades _, s := fun _ _ => id0.fades _, s' := fun i l => by rw [show (D 0 fun _ : Event => (0 : Shape) i l) = fun _ => 0 from funext fun e => D00 0]; exact id0.drops _, b := fun _ => id0.fades _, u := id0.fades _, p := fun _ => id0.drops _ }

/-! ### the action allows it -/
lemma cc_kpi : kpi cc = 4 := by unfold kpi; linarith [cc_G]
lemma mt_cd : ContDiff ℝ ∞ fun u => mc u * th u := ring_cd (fun u h => (mc_sh h).mul th_cd.contDiffAt) fun u h => by rw [th_off h, mul_zero]
lemma heap_0 (e : Event) : ∑ i : Fin 3, D i.succ (fun z => mc (far2 z) * (z 0 * th (far2 z) * ax i z)) e = 0 := by
  have d := (mt_cd.differentiable (by simp) (far2 e)).hasDerivAt
  have one : ∀ i : Fin 3, D i.succ (fun z => mc (far2 z) * (z 0 * th (far2 z) * ax i z)) e = e 0 * D i.succ (fun z => mc (far2 z) * th (far2 z) * ax i z) e := fun i => by
    have a := turn_x (F := fun u => mc u * th u) (F1 := deriv fun u => mc u * th u) d i i
    have b := hmul (co i.succ 0 e) a
    rw [ite_eq_right (Fin.succ_ne_zero i).symm] at b
    rw [show (fun z : Event => mc (far2 z) * (z 0 * th (far2 z) * ax i z)) = fun z => z 0 * (mc (far2 z) * th (far2 z) * ax i z) from funext fun z => by ring, b.v, a.v]; ring
  rw [Finset.sum_congr rfl fun i _ => one i, ← Finset.mul_sum, turn_div (F := fun u => mc u * th u) (F1 := deriv fun u => mc u * th u) d, mul_zero]
lemma sh_in (h : far2 e ∈ Icc (3 / 2 : ℝ) (7 / 2)) : far2 e ∈ Ioo (1 : ℝ) 4 := ⟨by linarith [h.1], by linarith [h.2]⟩
theorem gr_allowed : Allowed gw gk gs gz univ gr := by
  refine drag_allowed (A := {x : Space | ‖x‖ ^ 2 ∈ Icc (3 / 2 : ℝ) (7 / 2)}) rfl ball_home gr_fair (fun _ => rfl) (fun _ => rfl) (fun _ => rfl) (fun _ => rfl) (fun _ => rfl) (fun _ => rfl) (isClosed_Icc.preimage (by fun_prop)) (fun x hx => shell_off (by linarith [hx.1]) (by linarith [hx.2])) (fun e h => gr_far h) gr_sb (fun e => ?_) (fun g e => ?_) (fun e i l => ?_) (fun j e i => ?_) (fun e hz l => ?_) (fun e hz j => ?_) fun e hz j => ?_
  · have := (rnd_grad (F := ff) (F1 := fun u => -(psi u / 2)) (ff_d (‖place e‖ ^ 2))).gradient
    change ⟪gr.b e, gradient (fun x => ff (‖x‖ ^ 2)) (place e)⟫ = 0
    rw [this, inner_smul_right]
    have o : ⟪gr.b e, place e⟫ = 0 := by
      rw [PiLp.inner_apply]; simp only [gr_b]
      have := ax_out e
      calc ∑ i, ⟪w0 (far2 e) * ax i e, place e i⟫ = w0 (far2 e) * ∑ i, place e i * ax i e := by rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by simp; ring
        _ = 0 := by rw [this, mul_zero]
    rw [o, mul_zero]
  · by_cases h : far2 e ∈ Icc (3 / 2 : ℝ) (7 / 2)
    · fin_cases g
      · exact .inl rfl
      · refine .inr fun v => ?_
        have q := sh_in h
        change mc _ * twice (fun x => NN (‖x‖ ^ 2)) (place e) v + mc _ * 1 * twice (fun x => YY (‖x‖ ^ 2)) (place e) v = 0
        have n : HasDerivAt N1 (deriv N1 (‖place e‖ ^ 2)) (‖place e‖ ^ 2) := ((N1_cd (in_r q)).differentiableAt (by simp)).hasDerivAt
        have y : HasDerivAt Y1 (-deriv N1 (‖place e‖ ^ 2)) (‖place e‖ ^ 2) := n.neg.congr_of_eventuallyEq (by
          filter_upwards [isOpen_Ioo.mem_nhds q] with y hy; have := undo hy.1.le hy.2.le; simp only [Pi.neg_apply]; linarith)
        rw [rnd_twice (F1 := N1) (F2 := deriv N1) (.of_forall fun u => NN_d u) n, rnd_twice (F1 := Y1) (F2 := fun u => -deriv N1 u) (.of_forall fun u => YY_d u) y]
        have := undo q.1.le q.2.le; unfold far2 at this
        linear_combination (mc (‖place e‖ ^ 2) * 2 * ‖v‖ ^ 2) * this
    · exact .inl ((gr_far h).2 g)
  · simp only [gr_tw]
    have q := (hmul (sp_t i e) (ax_t l e)).add (hmul (sp_t l e) (ax_t i e))
    exact st_t (F := fun u => -2 * w1 u) (contDiff_const.mul w1_cd) ⟨q.d, q.v.trans (by ring)⟩
  · fin_cases j
    · change D 0 (fun z => gait gr 0 z i) e = 0; simp only [gr_g0]; exact st_t w0_cd (ax_t i e)
    · change D 0 (fun z => gait gr 1 z i) e = 0; simp only [gr_g1]; exact st_t (F := fun u => th u + w0 u) (th_cd.add w0_cd) (ax_t i e)
  · have f : ∀ i : Fin 3, (fun z => gs.f (place z) ^ 7 / (2 * gs.n (place z)) / kpi (gw.par gs.mu) * twist gr z i l) = fun z => qq (far2 z) * (place z i * ax l z + place z l * ax i z) := fun i => funext fun z => by
      change ff (far2 z) ^ 7 / (2 * nn (far2 z)) / kpi cc * _ = _
      rw [gr_tw, cc_kpi]; unfold qq; ring
    rw [Finset.sum_congr rfl fun i _ => by rw [f i], shear_div (qq_d _), Fin.sum_univ_two, gr_g0, gr_g1]
    change _ + (mo (far2 e) * (ff (far2 e) ^ 5 / nn (far2 e)) * _ + mc (far2 e) * (ff (far2 e) ^ 5 / nn (far2 e)) * _) = 0
    by_cases h : far2 e ∈ Icc (3 / 2 : ℝ) (7 / 2)
    · linear_combination ax l e * th_eq (sh_in h)
    · rw [qq_off h, qq1_off h, th_off h, w0_off h]; ring
  · fin_cases j
    · refine Finset.sum_eq_zero fun i _ => ?_
      change D i.succ (fun z => mo (far2 z) * (0 : ℝ)) e = 0; simp only [mul_zero]; exact D00 _
    · change ∑ i : Fin 3, D i.succ (fun z => mc (far2 z) * gr.x 1 z i) e = 0
      simp only [gr_x]; exact heap_0 e
  · fin_cases j
    · refine Finset.sum_eq_zero fun i _ => ?_
      change D i.succ (fun z => (0 : ℝ) * 0 * (0 : ℝ)) e = 0; simp only [mul_zero]; exact D00 _
    · change ∑ i : Fin 3, D i.succ (fun z => mc (far2 z) * 1 * gr.x 1 z i) e = 0
      simp only [gr_x, mul_one]; exact heap_0 e
theorem gr_around : Around gw gk gs gz univ gr where
  allowed := gr_allowed
  fair := gr_fair
  fair' := gr_fair'
  far := gr_Far
  far' := gr_Far'
  helper t _ := by
    have : (fun x : Space => spread gr.l (Fin.cons t fun i => x i)) = fun _ => 0 := funext fun x => spread00 _
    rw [this]; exact tendsto_const_nhds
  across e _ l := Finset.sum_eq_zero fun i _ => D00 _

/-! ### it moves somewhere -/
/-- a place in the middle of the shell -/
noncomputable def spot : Event := pt 0 (EuclideanSpace.single 0 √(5 / 2))
lemma spot_n : ‖place spot‖ = √(5 / 2) := by unfold spot; rw [place_pt, PiLp.norm_single, Real.norm_of_nonneg (Real.sqrt_nonneg _)]
lemma spot_u : far2 spot = 5 / 2 := by unfold far2; rw [spot_n]; exact Real.sq_sqrt (by norm_num)
lemma spot_ax : ax 1 spot = √(5 / 2) := by change place spot 0 = _; unfold spot; rw [place_pt]; simp
lemma w0_mid : w0 (5 / 2) = 1 := knob2.one_of_mem_closedBall (Metric.mem_closedBall_self knob2.rIn_pos.le)
/-- even around the middle -/
lemma mid_near : ∀ᶠ u in 𝓝 (5 / 2 : ℝ), w0 u = 1 := knob2.eventuallyEq_one
lemma w1_mid : ∀ᶠ u in 𝓝 (5 / 2 : ℝ), w1 u = 0 := by
  filter_upwards [mid_near.eventually_nhds] with u hu
  unfold w1; rw [(show w0 =ᶠ[𝓝 u] fun _ => 1 from hu).deriv_eq]; simp
lemma qq_mid : qq (5 / 2) = 0 ∧ qq1 (5 / 2) = 0 := by
  have k : ∀ᶠ u in 𝓝 (5 / 2 : ℝ), qq u = 0 := by filter_upwards [w1_mid] with u hu; unfold qq; rw [hu]; ring
  refine ⟨k.self_of_nhds, ?_⟩
  unfold qq1; rw [(show qq =ᶠ[𝓝 (5 / 2)] fun _ => 0 from k).deriv_eq]; simp
lemma gait_mid : th (5 / 2) + w0 (5 / 2) = -(mo (5 / 2) / mc (5 / 2)) := by unfold th; rw [qq_mid.1, qq_mid.2, w0_mid]; ring
lemma mid_in : (5 / 2 : ℝ) ∈ Ioo (1 : ℝ) 4 := by constructor <;> norm_num
theorem s1 : S1 := by
  obtain ⟨la, _, W⟩ := ball_weak
  have r0 : 0 < √(5 / 2 : ℝ) := Real.sqrt_pos.2 (by norm_num)
  have r2 : √(5 / 2 : ℝ) ^ 2 = 5 / 2 := Real.sq_sqrt (by norm_num)
  have mp := mc_p mid_in
  have mq : 0 < mo (5 / 2) := lt_of_lt_of_le (by have := ga0; positivity) (mo_shell (by norm_num) (mid_in.2.trans rr4))
  refine ⟨gw, gk, gs, gz, hw, la, gr, rfl, rfl, rfl, rfl, W, ball_own, fun _ => rfl, rfl, rfl, fun x hx => ?_, fun x h1 h2 => ?_, gr_around, s2 2 gw gk gs gz hw _ la univ gr rfl W isOpen_univ ordConnected_univ gr_around, fun e => ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩, fun e => ⟨fun h => ?_, w0 (far2 e), e 0 * th (far2 e), rfl, rfl⟩, spot, ?_, ?_, fun h => ?_, fun h => ?_⟩
  · have r : rr ≤ ‖x‖ ^ 2 := by have : (16 : ℝ) ≤ ‖x‖ ^ 2 := by nlinarith
                                unfold rr; linarith
    exact ⟨mo_out r, mc_out (rr4.le.trans r), by rw [load_gs]; exact sl_far r⟩
  · have u1 : 1 < ‖x‖ ^ 2 := by nlinarith
    have u4 : ‖x‖ ^ 2 < 4 := by nlinarith
    exact ⟨shell_off u1 u4, lt_of_lt_of_le (by have := ga0; positivity) (mo_shell (nsq0 x) (u4.trans rr4)), mc_p ⟨u1, u4⟩, by rw [load_gs]; exact sl_edge u1.le u4.le, gk_carried u1.le u4.le⟩
  · have o : place e ∉ {x : Space | ‖x‖ ^ 2 ∈ Icc (3 / 2 : ℝ) (7 / 2)} := fun q => by
      obtain ⟨a, b⟩ := q; have n := norm_nonneg (place e)
      rcases h with h | h <;> nlinarith
    exact ⟨(gr_far o).1, (gr_far o).2 1⟩
  · rw [spot_n]; nlinarith
  · rw [spot_n]; nlinarith
  · have := congrArg (fun v : Space => v 1) h
    simp only [gr_b, spot_u, spot_ax, w0_mid, one_mul] at this; exact r0.ne' this
  · have := congrArg (fun v : Space => v 1) h
    simp only [gr_g1, spot_u, spot_ax, gait_mid] at this
    have k : 0 < mo (5 / 2) / mc (5 / 2) * √(5 / 2) := by positivity
    have z : -(mo (5 / 2) / mc (5 / 2)) * √(5 / 2) = 0 := this
    linarith
end LCC16
