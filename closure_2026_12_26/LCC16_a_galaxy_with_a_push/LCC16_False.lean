import LCC16_S1
import LCC16_Grow
/-! The altered statements are false: the turning galaxy of S1 refutes both. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC16
open LCC1 LCC2 LCC3 LCC14
open LCC4 (HasD D_near D_comm)
open LCC9 (stiff door carry dir lap grad spread)
open LCC10 (hmul one Shape)
set_option linter.unusedSectionVars false
variable {k : ℕ} {e : Event}

/-- no ripple at all -/
noncomputable def zr : Rip 2 := ⟨fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ _ => 0⟩
lemma zr_rate : LCC14.rate zr = zr := by
  unfold LCC14.rate zr; simp only [ebb0, PiLp.zero_apply, Pi.zero_apply, D00, vec0]; rfl
lemma zr_fair : Fair gz univ zr := by
  have o := isOpen_univ (X := ℝ)
  exact ⟨k00 o, k00 o, Soft.sm o contDiff_const, s00 o, s00 o, k00 o, j00 o, fun _ => j00 o, fun j => jsm o (sm_vec fun i => D_cd contDiff_const 0), fun _ _ _ _ => rfl, fun _ _ => Finset.sum_const_zero⟩
lemma zr_far : Far univ zr where
  a := id0.fades _
  d := id0.fades _
  s _ _ := id0.fades _
  s' _ _ := by rw [show (D 0 fun e => zr.s e _ _) = fun _ => 0 from funext fun e => D00 0]; exact id0.drops _
  b _ := id0.fades _
  u := id0.fades _
  p _ := id0.drops _
lemma zr_two (X : Rip 2) (e : Event) : two cc gk gs zr X e = 0 := by
  have P := drag_pol (c := cc) (S := gs) (K := gk) (x := place e) (jt zr e) (jt X e) rfl rfl (fun _ _ => rfl) (fun _ => rfl) (fun _ => D00 _) (fun _ => D00 _) (fun _ => D00 _) (fun _ _ _ => D00 _) fun g => .inl rfl
  have b0 : ∀ i l, Jdb (jt zr e) i l = 0 := fun i l => D00 _
  have t0 : ∀ i l, jtw (jt zr e) i l = 0 := fun i l => by
    unfold jtw; simp only [b0, Finset.sum_const_zero]; rw [show Jst (jt zr e) i l = 0 from D00 _]; unfold LCC10.one; simp
  have g0 : ∀ g i, jga (jt zr e) g i = 0 := fun g i => by
    unfold jga; rw [show Jv (jt zr e) g i = 0 from D00 _, show Jb (jt zr e) i = 0 from rfl, add_zero]
  have x0 : ∀ g i, Jx (jt zr e) g i = 0 := fun g i => rfl
  have s0 : swell gs zr e = 0 := by
    unfold swell; rw [show D 0 zr.d e = 0 from D00 _, show spread zr.b e = 0 from spread00 _, show spread zr.l e = 0 from spread00 _, show zr.b e = 0 from rfl]; simp
  unfold two; rw [P, s0]; simp only [t0, g0, x0, zero_mul, mul_zero, Finset.sum_const_zero]; simp
theorem zr_around : Around gw gk gs gz univ zr where
  allowed := allowed_of rfl ball_home isOpen_univ zr_fair fun X _ => by
    exact (integral_congr_ae (.of_forall fun e => zr_two X e)).trans (integral_zero _ _)
  fair := zr_fair
  fair' := by rw [zr_rate]; exact zr_fair
  far := zr_far
  far' := by rw [zr_rate]; exact zr_far
  helper t _ := by
    have : (fun x : Space => spread zr.l (Fin.cons t fun i => x i)) = fun _ => 0 := funext fun x => spread00 _
    rw [this]; exact tendsto_const_nhds
  across e _ l := Finset.sum_eq_zero fun i _ => D00 _

lemma r0 : 0 < √(5 / 2 : ℝ) := Real.sqrt_pos.2 (by norm_num)
lemma above : ∃ x, cc.edge < cc.slope (load gs x) := ⟨place spot, by
  rw [load_gs, show ‖place spot‖ ^ 2 = 5 / 2 from spot_u]; exact sl_edge (by norm_num) (by norm_num)⟩
theorem f1 : ¬F1 := fun h => by
  obtain ⟨la, _, W⟩ := ball_weak
  have k0 := s2 2 gw gk gs gz hw _ la univ zr rfl W isOpen_univ ordConnected_univ zr_around
  have k1 := s2 2 gw gk gs gz hw _ la univ gr rfl W isOpen_univ ordConnected_univ gr_around
  have := h 2 gw gk gs gz hw _ la zr gr rfl W above k0 k1 (fun e _ => ⟨rfl, by rw [zr_rate, gr_rate]; rfl⟩) spot rfl
  have := congrArg (fun v : Space => v 1) this
  simp only [gr_b, spot_u, spot_ax, w0_mid, one_mul] at this; exact r0.ne' this

/-- how much of `bulk` comes with matter's way -/
noncomputable def way (la : ℝ) (x : Space) : ℝ := 4 * la ^ 2 * (mc (‖x‖ ^ 2) * th (‖x‖ ^ 2)) * (th (‖x‖ ^ 2) * ‖axle x‖ ^ 2)
lemma gr_bulk (la t : ℝ) (x : Space) : bulk cc gk gs la gr (pt t x) = bulk cc gk gs la gr (pt 0 x) + t ^ 2 * way la x := by
  have pp0 : ∀ e, pull gs gr e = 0 := fun e => by
    unfold pull; rw [show gr.p e = 0 from rfl, show gr.s e = 0 from rfl, show gr.d e = 0 from rfl]; simp
  have vv0 : ∀ e, veer gs gr e = 0 := fun e => by
    unfold veer; rw [show gr.p e = 0 from rfl]; simp
  have u1 : ∀ t : ℝ, far2 (pt t x) = ‖x‖ ^ 2 := fun t => by unfold far2; rw [place_pt]
  have a1 : ∀ (t : ℝ) l, ax l (pt t x) = axle x l := fun t l => by rw [← ax_eq, place_pt]
  have tw : ∀ i l, twist gr (pt t x) i l = twist gr (pt 0 x) i l := fun i l => by rw [gr_tw, gr_tw, u1, u1, a1, a1, a1, a1, place_pt, place_pt]
  have g : ∀ j, gait gr j (pt t x) = gait gr j (pt 0 x) := fun j => by
    fin_cases j
    · ext l; change gait gr 0 _ l = gait gr 0 _ l; rw [gr_g0, gr_g0, u1, u1, a1, a1]
    · ext l; change gait gr 1 _ l = gait gr 1 _ l; rw [gr_g1, gr_g1, u1, u1, a1, a1]
  have ds : ∀ (e : Event) (m i j : Fin 3), D m.succ (fun z => gr.s z i j) e = 0 := fun e m i j => D00 _
  have x1 : ∀ t : ℝ, ‖gr.x 1 (pt t x)‖ ^ 2 = t ^ 2 * (th (‖x‖ ^ 2) ^ 2 * ‖axle x‖ ^ 2) := fun t => by
    change ‖((pt t x) 0 * th (far2 (pt t x))) • axle (place (pt t x))‖ ^ 2 = _
    rw [u1, place_pt, norm_smul, mul_pow, Real.norm_eq_abs, sq_abs]; change (t * _) ^ 2 * _ = _; ring
  have x0 : ∀ e, ‖gr.x 0 e‖ ^ 2 = 0 := fun e => by rw [gr_x0]; simp
  have G4 : 16 * Real.pi * cc.G = 4 := by linarith [cc_G]
  unfold bulk; simp only [pp0, vv0, tw, ds, Fin.sum_univ_two, g, x1, x0, place_pt, G4]
  change _ = _ + t ^ 2 * (4 * la ^ 2 * (mc (‖x‖ ^ 2) * th (‖x‖ ^ 2)) * (th (‖x‖ ^ 2) * ‖axle x‖ ^ 2))
  change _ + 4 * (_ + (_ + mc (‖x‖ ^ 2) * _)) = _ + 4 * (_ + (_ + mc (‖x‖ ^ 2) * _)) + _
  ring
lemma way_cont (la : ℝ) : Continuous (way la) := by
  have a : Continuous fun x : Space => mc (‖x‖ ^ 2) * th (‖x‖ ^ 2) := mt_cd.continuous.comp (by fun_prop : Continuous fun x : Space => ‖x‖ ^ 2)
  have b : Continuous fun x : Space => th (‖x‖ ^ 2) := th_cd.continuous.comp (by fun_prop : Continuous fun x : Space => ‖x‖ ^ 2)
  have c : Continuous fun x : Space => ‖axle x‖ ^ 2 := by
    have : (fun x : Space => ‖axle x‖ ^ 2) = fun x => x 1 ^ 2 + x 0 ^ 2 := funext fun x => by
      rw [nsq, Fin.sum_univ_three]; change -(x 1) * -(x 1) + x 0 * x 0 + 0 * 0 = _; ring
    rw [this]; fun_prop
  exact (continuous_const.mul a).mul (b.mul c)
lemma way_0 (la : ℝ) (x : Space) : 0 ≤ way la x := by
  have := (mc_b (‖x‖ ^ 2)).1
  rw [show way la x = 4 * la ^ 2 * mc (‖x‖ ^ 2) * th (‖x‖ ^ 2) ^ 2 * ‖axle x‖ ^ 2 by unfold way; ring]; positivity
lemma way_spot {la : ℝ} (h : 0 < la) : way la (place spot) ≠ 0 := by
  have mp := mc_p mid_in
  have mq : 0 < mo (5 / 2) := lt_of_lt_of_le (by have := ga0; positivity) (mo_shell (by norm_num) (mid_in.2.trans rr4))
  have t : th (5 / 2) ≠ 0 := by
    have := gait_mid; rw [w0_mid] at this; have k : 0 < mo (5 / 2) / mc (5 / 2) := by positivity
    linarith
  have a : axle (place spot) ≠ 0 := fun h => by
    have := congrArg (fun v : Space => v 1) h; simp only [ax_eq, spot_ax] at this; exact r0.ne' this
  have n : 0 < ‖axle (place spot)‖ := norm_pos_iff.2 a
  unfold way; rw [show ‖place spot‖ ^ 2 = 5 / 2 from spot_u]
  have := h.ne'; have := mp.ne'; have := n.ne'; positivity
theorem f2 : ¬F2 := fun h => by
  obtain ⟨la, l0, W⟩ := ball_weak
  have k1 := s2 2 gw gk gs gz hw _ la univ gr rfl W isOpen_univ ordConnected_univ gr_around
  have I := (s5 2 gw gk gs gz hw _ la univ gr rfl W isOpen_univ ordConnected_univ k1).1
  have i0 : Integrable fun x : Space => bulk cc gk gs la gr (pt 0 x) := (I 0 trivial).1
  have i1 : Integrable fun x : Space => bulk cc gk gs la gr (pt 1 x) := (I 1 trivial).1
  have iw : Integrable (way la) := (i1.sub i0).congr (.of_forall fun x => by
    have := gr_bulk la 1 x; simp only [Pi.sub_apply]; rw [this]; ring)
  have p : 0 < ∫ x, way la x := by
    rw [integral_pos_iff_support_of_nonneg (fun x => way_0 la x) iw]
    exact (way_cont la).isOpen_support.measure_pos volume ⟨place spot, way_spot l0⟩
  set A := ∫ x : Space, bulk cc gk gs la gr (pt 0 x) with hA
  set B := ∫ x, way la x with hB
  have T : ∀ t : ℝ, total (bulk cc gk gs la gr) t = A + t ^ 2 * B := fun t => by
    have : (fun x : Space => bulk cc gk gs la gr (pt t x)) = fun x => bulk cc gk gs la gr (pt 0 x) + t ^ 2 * way la x := funext fun x => gr_bulk la t x
    change ∫ x : Space, bulk cc gk gs la gr (pt t x) = _
    rw [this, integral_add i0 (iw.const_mul _), integral_const_mul]
  have q := h 2 gw gk gs gz hw _ la gr rfl W above k1 0 √((12 * |A| + 1) / B)
  change total (bulk cc gk gs la gr) _ ≤ 12 * total (bulk cc gk gs la gr) 0 at q
  rw [T, T, Real.sq_sqrt (by positivity), div_mul_cancel₀ _ p.ne'] at q
  have := le_abs_self A; have := neg_abs_le A; nlinarith
end LCC16
