import LCC19_ShutDuo
import LCC19_ShutRun
import LCC19_Steep
import LCC19_p18Later
/-! TWO WORLDS NEAR A MOMENT OF Z AT WHICH THEY ARE IN ONE STATE AGAIN AND AGAIN: the differences of their moving data are as small as one likes near it; and the rates of these differences are at most a fixed number times the largest of them. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19
open LCC1 LCC3 LCC13
open LCC2 hiding Still
open LCC15 (pt Rd Rd_congr Rd_sub Tst Bd Lo Od On Tw Lp Bit nearJ Km Kc Kh Within LX LN LY Lk stuff_flat Carried Look)
open LCC15.Rate (d_t d_x)
open LCC15.DuoL (Sm lim on_num)
open LCC15.Later (Mu Th)
open LCC18 (Sheets Lb Lr LB LP Lw LV LQ LZ LU Lz side wave Mov)
open LCC18.Rate (bb)
open LCC18.NearF (rr lb uf pp qq zz)
open LCC18.Later (Ax Ix mv mq mr sg G Gq Gz Stp Cl mv_all dRr dRz dRX dRw dRk dRV dRQ)
open LCC18.Fm (Duo)
open LCC19.DuoL (VJ)
namespace Shut
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J Z : Set ℝ} {A B z : ℝ} {S S' : Story k}
/-- the mean over the height of what closes up at z has a limit there -/
lemma Fine.rd (oJ : IsOpen J) (ap : Apart J Z) (hA : 0 < A) (hz : z ∈ J) {f : Event → ℝ} (h : Fine J Z A f) : ∃ y, Tendsto (fun s => Rd A fun x => f (pt s x)) (𝓝[≠] z) (𝓝 y) := by
  obtain ⟨f0, c0, u⟩ := h.unif oJ ap hA hz
  refine ⟨Rd A f0, Metric.tendsto_nhds.2 fun ε hε => ?_⟩
  filter_upwards [u (ε / (2 * A)) (by positivity), near_off oJ ap hz] with s hs hJ
  have c : Continuous fun x => f (pt s x) := LCC15.NearF.along fun x => h.ca (pt s x) hJ
  rw [Real.dist_eq, ← Rd_sub c c0]
  refine (LCC15.Rd_abs hA.le _).trans_lt ?_
  have := LCC15.Rd_mono hA.le (c.sub c0).abs (continuous_const (y := ε / (2 * A))) hs
  rw [LCC15.Rd_const] at this
  exact this.trans_lt (by rw [show A * (ε / (2 * A)) = ε / 2 by field_simp]; linarith)
/-- two numbers with a limit, the same again and again: as near as one likes -/
lemma lim_same {a b : ℝ → ℝ} {y y' : ℝ} (h : Tendsto a (𝓝[≠] z) (𝓝 y)) (h' : Tendsto b (𝓝[≠] z) (𝓝 y')) (fr : ∃ᶠ s in 𝓝[≠] z, b s = a s) {ε : ℝ} (hε : 0 < ε) : ∀ᶠ s in 𝓝[≠] z, |b s - a s| ≤ ε := by
  have d := h'.sub h
  have q : y' - y = 0 := by
    by_contra n
    obtain ⟨s, h1, h2⟩ := (fr.and_eventually (d.eventually_ne n)).exists
    exact h2 (sub_eq_zero.2 h1)
  rw [q] at d
  have t : Tendsto (fun s => |b s - a s|) (𝓝[≠] z) (𝓝 0) := by simpa using d.abs
  exact (t.eventually (gt_mem_nhds hε)).mono fun s hs => hs.le
namespace Flat
variable (H : Flat w K J Z A S) (H' : Flat w K J Z A S')
include H
/-- how fast lengths along the sheets change is bounded near z -/
theorem k4_bdd (hz : z ∈ J ∩ Z) : ∃ B, 0 ≤ B ∧ ∀ᶠ s in 𝓝[≠] z, ∀ x, |LCC18.Still.k4 S (pt s x)| ≤ B := by
  obtain ⟨B, hB⟩ := H.P.rate z hz
  obtain ⟨c1, p1, h1⟩ := (ch H.j 1 1).low H.hA hz.1 fun e he => hii H.j he 1
  obtain ⟨c2, p2, h2⟩ := (ch H.j 2 2).low H.hA hz.1 fun e he => hii H.j he 2
  refine ⟨(|B| / c1 + |B| / c2) / 2, by positivity, ?_⟩
  filter_upwards [hB, near_off H.oJ H.ap hz.1, nhdsWithin_le_nhds h1, nhdsWithin_le_nhds h2] with s hB hs h1 h2 x
  have he : (pt s x) 0 ∈ J \ Z := hs
  have b := (b_pos H.j (e := pt s x) hs.1).ne'
  have db := d_t (f := bb S) ((NearF.b_c1 H.M he).differentiableAt (by simp))
  have l : D 0 (lb S) (pt s x) = D 0 (bb S) (pt s x) / bb S (pt s x) := (d_t (f := lb S) ((NearF.lb_c1 H.M he).differentiableAt (by simp))).unique (db.log b)
  have u := (d_t (f := fun z => bb S z ^ 2) ((Still.b2_c1 H.M he).differentiableAt (by simp))).unique (db.pow 2)
  have e0 : LCC18.Still.k4 S (pt s x) = 2 * D 0 (lb S) (pt s x) := by
    unfold LCC18.Still.k4; rw [u, l]; norm_num; field_simp
  have g := (log_D H.U H.M he 0).1
  rw [e0, show D 0 (lb S) (pt s x) = _ from g]
  have a1 : |LCC10.sD S.h (pt s x) 0 1 1 / S.h (pt s x) 1 1| ≤ |B| / c1 := by
    rw [abs_div, abs_of_pos (p1.trans_le (h1 x))]
    exact div_le_div₀ (abs_nonneg _) ((hB (pt s x) rfl 1 1).trans (le_abs_self B)) p1 (h1 x)
  have a2 : |LCC10.sD S.h (pt s x) 0 2 2 / S.h (pt s x) 2 2| ≤ |B| / c2 := by
    rw [abs_div, abs_of_pos (p2.trans_le (h2 x))]
    exact div_le_div₀ (abs_nonneg _) ((hB (pt s x) rfl 2 2).trans (le_abs_self B)) p2 (h2 x)
  rw [show ∀ u v : ℝ, 2 * ((u + v) / 4) = (u + v) / 2 from fun u v => by ring, abs_div, abs_two]
  exact div_le_div_of_nonneg_right ((abs_add_le _ _).trans (add_le_add a1 a2)) two_pos.le
include H'
/-- the times near z at which the moving data are the same -/
lemma mov_again (hz : z ∈ J ∩ Z) (hC : Carried K B) (fr : ∃ᶠ s in 𝓝[≠] z, Look K s S S') (pc : ∀ s ∈ J \ Z, Pace A s S S') (W : ∀ s ∈ J \ Z, Within w K A s S) :
    ∃ᶠ s in 𝓝[≠] z, s ∈ J \ Z ∧ Mov K A s S S' ∧ ∀ x, LB S' s x = LB S s x :=
  (fr.and_eventually (near_off H.oJ H.ap hz.1)).mono fun s h => ⟨h.2, mov_of_look H.U H.hA H.hK hC H.M H'.M H.F' H'.F' h.2 (pc s h.2) (W s h.2) h.1⟩
/-- THE DIFFERENCES OF THE MOVING DATA ARE AS SMALL AS ONE LIKES NEAR z -/
theorem mq_small (hz : z ∈ J ∩ Z) (f1 : ∃ᶠ s in 𝓝[≠] z, s ∈ J \ Z ∧ Mov K A s S S' ∧ ∀ x, LB S' s x = LB S s x) (ε : ℝ) (hε : 0 < ε) : ∀ᶠ s in 𝓝[≠] z, ∀ n : Ax K, |mq A S S' n s| ≤ ε := by
  have hA := H.hA
  have sm : ∀ {f f' : Event → ℝ} {R : ℝ → Prop}, Fine J Z A f → Fine J Z A f' → (∀ s, s ∈ J \ Z → Mov K A s S S' → ∀ x, R x → f' (pt s x) = f (pt s x)) → ∀ᶠ s in 𝓝[≠] z, ∀ x, R x → |f' (pt s x) - f (pt s x)| ≤ ε := fun h h' q =>
    (h'.sub h).small H.oJ H.ap hA hz.1 (f1.mono fun s m x hx => sub_eq_zero.2 (q s m.1 m.2.1 x hx)) hε
  have hr := sm (R := fun _ => True) (cr H.j).fine (cr H'.j).fine fun s hs m x _ => m.r x
  have hw := sm (R := fun _ => True) (cwave H.j).fine (cwave H'.j).fine fun s hs m x _ => m.z x
  have hX := eventually_all.2 fun j => sm (R := fun q => Km K j q ≠ 0) (cv H.j j 0).fine (cv H'.j j 0).fine fun s hs m q hq => add_left_cancel (m.X j q hq)
  have hp := eventually_all.2 fun j => sm (R := fun q => Km K j q ≠ 0) (H.cw' j).fine (H'.cw' j).fine fun s hs m q hq => by
    rw [← H.w_eq (w := w) ⟨s, hs⟩ j q, ← H'.w_eq (w := w) ⟨s, hs⟩ j q]; exact m.w j q hq
  have hk := sm (R := fun x => x = 0) H.s_grow.o H'.s_grow.o fun s hs m x hx => by rw [hx]; exact m.k
  have hV : ∀ᶠ s in 𝓝[≠] z, |LV S' A s - LV S A s| ≤ ε := by
    obtain ⟨y, h⟩ := H.c_v.fine.rd H.oJ H.ap hA hz.1
    obtain ⟨y', h'⟩ := H'.c_v.fine.rd H.oJ H.ap hA hz.1
    exact lim_same h h' (f1.mono fun s m => m.2.1.V) hε
  have hQ : ∀ᶠ s in 𝓝[≠] z, |Rd A (LQ S' s) - Rd A (LQ S s)| ≤ ε := by
    obtain ⟨y, h⟩ := H.s_qq.o.rd H.oJ H.ap hA hz.1
    obtain ⟨y', h'⟩ := H'.s_qq.o.rd H.oJ H.ap hA hz.1
    exact lim_same h h' (f1.mono fun s m => m.2.1.Q) hε
  have two : ∀ b : Bool, ∀ᶠ s in 𝓝[≠] z, ∀ x, |(zz S' (pt s x) - zz S (pt s x)) + sg b * (bb S' (pt s x) ^ 2 * (uf S' (pt s x) - uf S (pt s x)))| ≤ ε := fun b => by
    have F := (H'.s_zz.o.sub H.s_zz.o).add (((H'.s_b2.o).mul (H'.s_uf.o.sub H.s_uf.o)).cmul (sg b))
    have := F.small H.oJ H.ap hA hz.1 (R := fun _ => True) (f1.mono fun s m x _ => by
      obtain ⟨z1, z2⟩ := Later.two_zero H.U hA H.hK H.M H'.M H.F' H'.F' m.1 m.2.1 x
      show (zz S' (pt s x) - zz S (pt s x)) + sg b * (bb S' (pt s x) ^ 2 * (uf S' (pt s x) - uf S (pt s x))) = 0
      rw [z1, z2]; ring) hε
    exact this.mono fun s h x => h x trivial
  filter_upwards [hr, hw, hX, hp, hk, hV, hQ, two true, two false, near_off H.oJ H.ap hz.1] with s hr hw hX hp hk hV hQ t1 t2 hs n
  rcases n with n | ⟨c, x⟩
  · refine (mv_all (P := fun y => |y| ≤ ε)).2 ⟨fun x => hr x trivial, fun x => hw x trivial, fun p => ?_, fun p => ?_, hk 0 rfl, hV, hQ⟩ n
    · have := hX p.1.1 p.1.2 p.2
      rwa [show LX S' p.1.1 s p.1.2 - LX S p.1.1 s p.1.2 = S'.F.v p.1.1 (pt s p.1.2) 0 - S.F.v p.1.1 (pt s p.1.2) 0 from add_sub_add_left_eq_sub _ _ _]
    · have := hp p.1.1 p.1.2 p.2
      rw [← H.w_eq (w := w) ⟨s, hs⟩ p.1.1 p.1.2, ← H'.w_eq (w := w) ⟨s, hs⟩ p.1.1 p.1.2] at this; exact this
  · cases c
    · exact t2 x
    · exact t1 x
omit H' in
lemma lvol (hz : z ∈ J ∩ Z) : Lo (nearJ (J \ Z) z) fun (i : ↥(J \ Z)) (_ : ℝ) => LV S A i := by
  obtain ⟨c, c0, h⟩ := H.lv (w := w) hz
  have hA := H.hA
  refine ⟨A * c, by positivity, h.mono fun i hi _ => ?_⟩
  show A * c ≤ LV S A i
  rw [← VJ (w := w) H.U hA H.hK H.M H.F']
  have := LCC15.Rd_mono hA.le (continuous_const (y := c)) ((H.E (w := w)).cv i) hi
  rwa [LCC15.Rd_const] at this
omit H' in
lemma bvol (hz : z ∈ J ∩ Z) : Bd (nearJ (J \ Z) z) fun (i : ↥(J \ Z)) (_ : ℝ) => LV S A i := by
  obtain ⟨y, h⟩ := H.c_v.fine.rd H.oJ H.ap H.hA hz.1
  have b : ∀ᶠ s in 𝓝[≠] z, |LV S A s| < |y| + 1 := h.abs.eventually (gt_mem_nhds (lt_add_one _))
  exact ⟨|y| + 1, by positivity, (ev hz.2 b).mono fun i hi _ => hi.le⟩
/-- the mean charges are the same at z -/
lemma mu_z (hz : z ∈ J ∩ Z) (f1 : ∃ᶠ s in 𝓝[≠] z, s ∈ J \ Z ∧ Mov K A s S S' ∧ ∀ x, LB S' s x = LB S s x) : S'.F.mu (pt z 0) = S.F.mu (pt z 0) := by
  by_contra n
  have a := nhdsWithin_le_nhds (s := {z}ᶜ) (((to_z (cmu H'.j) hz.1 0).sub (to_z (cmu H.j) hz.1 0)).eventually_ne (sub_ne_zero.2 n))
  obtain ⟨s, h, k⟩ := (f1.and_eventually a).exists
  refine k (sub_eq_zero.2 ?_)
  have p : 0 < LV S A s := by rw [← VJ (w := w) H.U H.hA H.hK H.M H.F' ⟨s, h.1⟩]; exact intervalIntegral.intervalIntegral_pos_of_pos (((H.E (w := w)).cv _).intervalIntegrable _ _) ((H.E (w := w)).v0 _) H.hA
  have c := flat_mu H.U H.hA H.hK H.M H.F' h.1; have c' := flat_mu H.U H.hA H.hK H'.M H'.F' h.1
  rw [h.2.1.V] at c'; exact mul_right_cancel₀ p.ne' (c'.trans c.symm)
/-- mean charges, and the threshold's slopes there, are as near as the volumes -/
lemma mu_off (hz : z ∈ J ∩ Z) (f1 : ∃ᶠ s in 𝓝[≠] z, s ∈ J \ Z ∧ Mov K A s S S' ∧ ∀ x, LB S' s x = LB S s x) (hthr : ContDiffAt ℝ 2 w.thr (S.F.mu (pt z 0))) {e : ↥(J \ Z) → ℝ} (e1 : On (nearJ (J \ Z) z) (fun _ => 1) e)
    (hV : On (nearJ (J \ Z) z) e fun i => LV S' A i - LV S A i) :
    (Tw (nearJ (J \ Z) z) e (fun i (_ : ℝ) => Mu (J \ Z) S' i) fun i _ => Mu (J \ Z) S i) ∧ Tw (nearJ (J \ Z) z) e (fun i (_ : ℝ) => Th w (J \ Z) S' i) fun i _ => Th w (J \ Z) S i := by
  have tV : Tw (nearJ (J \ Z) z) e (fun i (_ : ℝ) => LV S' A i) fun i _ => LV S A i := .of (H.bvol hz) hV.fn e1
  have pos : ∀ {T : Story k}, Flat w K J Z A T → ∀ i : ↥(J \ Z), 0 < LV T A i := fun {T} h i => by
    rw [← VJ (w := w) h.U h.hA h.hK h.M h.F' i]; exact intervalIntegral.intervalIntegral_pos_of_pos (((h.E (w := w)).cv _).intervalIntegrable _ _) ((h.E (w := w)).v0 _) h.hA
  have tm : Tw (nearJ (J \ Z) z) e (fun i (_ : ℝ) => Mu (J \ Z) S' i) fun i _ => Mu (J \ Z) S i := by
    have q := (Tw.const (l := nearJ (J \ Z) z) (e := e) (α := ℝ) (∑ j, Rd A (Kc K j))).div tV (H'.lvol hz) (H.lvol hz)
    have x : ∀ i, Mu (J \ Z) S i = (∑ j, Rd A (Kc K j)) / LV S A i := fun i => (eq_div_iff (pos H i).ne').2 (flat_mu H.U H.hA H.hK H.M H.F' i.2)
    have x' : ∀ i, Mu (J \ Z) S' i = (∑ j, Rd A (Kc K j)) / LV S' A i := fun i => (eq_div_iff (pos H' i).ne').2 (flat_mu H.U H.hA H.hK H'.M H'.F' i.2)
    simp only [x, x']; exact q
  refine ⟨tm, ?_⟩
  have mt := H.mu_z H' hz f1
  have d : ContDiffAt ℝ 1 (deriv w.thr) (S.F.mu (pt z 0)) := (hthr.fderiv_right (m := 1) (by norm_num)).clm_apply contDiffAt_const
  obtain ⟨L, U, hU, lip⟩ := d.exists_lipschitzOnWith
  have c1 := to_z (cmu H.j) hz.1 0
  have c2 := to_z (cmu H'.j) hz.1 0
  have in1 : ∀ᶠ i : ↥(J \ Z) in nearJ (J \ Z) z, Mu (J \ Z) S i ∈ U := (lim c1).eventually hU
  have in2 : ∀ᶠ i : ↥(J \ Z) in nearJ (J \ Z) z, Mu (J \ Z) S' i ∈ U := (lim c2).eventually (by rw [mt]; exact hU)
  have bT : Bd (nearJ (J \ Z) z) fun (i : ↥(J \ Z)) (_ : ℝ) => Th w (J \ Z) S i := (on_num (lim (ContinuousAt.comp (f := fun s => S.F.mu (pt s 0)) (g := deriv w.thr) d.continuousAt c1))).fn.bd1
  refine .of bT ?_ e1
  obtain ⟨C, C0, h⟩ := tm.d
  refine ⟨L * C, by positivity, ?_⟩
  filter_upwards [h, in1, in2] with i h a b x
  have l := lip.dist_le_mul _ b _ a
  rw [Real.dist_eq, Real.dist_eq] at l
  exact l.trans ((mul_le_mul_of_nonneg_left (h x) L.coe_nonneg).trans_eq (by ring))
omit H' in
/-- what is nowhere steep near z -/
lemma stp_off (hz : z ∈ J ∩ Z) {e o : ↥(J \ Z) → ℝ} {F2 : LCC18.Fm ↥(J \ Z) k} (D : Duo A w.c (Km K) (Kh K) (nearJ (J \ Z) z) e o (LCC18.ofJ w (J \ Z) S) F2) : Stp (nearJ (J \ Z) z) (LCC18.ofJ w (J \ Z) S) (Gq (J \ Z) S) := by
  have g : ∀ {f : Event → ℝ}, S1 J Z A f → Lp (nearJ (J \ Z) z) fun (i : ↥(J \ Z)) x => f (pt i x) := fun h => by
    obtain ⟨L, L0, h⟩ := h.steep H.oJ H.ap H.hA hz.1; exact ⟨L, L0, ev hz.2 h⟩
  refine ⟨g H.s_r, g H.s_qq, ?_, LCC19.Later.lpN' D (g H.s_r)⟩
  obtain ⟨L, L0, h⟩ := g H.s_dlb
  refine ⟨L, L0, h.mono fun i hi x y => ?_⟩
  show |deriv (LB S i) x - deriv (LB S i) y| ≤ _
  rw [NearF.dB H.M i.2 x, NearF.dB H.M i.2 y]; exact hi x y
/-- THE RATES ARE AT MOST A FIXED NUMBER TIMES THE LARGEST DIFFERENCE, near z -/
theorem mr_off (hz : z ∈ J ∩ Z) (f1 : ∃ᶠ s in 𝓝[≠] z, s ∈ J \ Z ∧ Mov K A s S S' ∧ ∀ x, LB S' s x = LB S s x) (hthr : ContDiffAt ℝ 2 w.thr (S.F.mu (pt z 0))) {e o : ↥(J \ Z) → ℝ}
    (D : Duo A w.c (Km K) (Kh K) (nearJ (J \ Z) z) e o (LCC18.ofJ w (J \ Z) S) (LCC18.ofJ w (J \ Z) S')) (Hc : Cl w.c (nearJ (J \ Z) z) e (LCC18.ofJ w (J \ Z) S) (LCC18.ofJ w (J \ Z) S'))
    (hk : On (nearJ (J \ Z) z) e fun i => Lk S' i - Lk S i) (hV : On (nearJ (J \ Z) z) e fun i => LV S' A i - LV S A i)
    (tq : Tw (nearJ (J \ Z) z) e (Gq (J \ Z) S') (Gq (J \ Z) S)) (tz : Tw (nearJ (J \ Z) z) e (Gz (J \ Z) S') (Gz (J \ Z) S)) :
    Od (nearJ (J \ Z) z) e fun i (n : Ix K) => mr w (J \ Z) A S S' n i := by
  have P := H.stp_off hz D
  obtain ⟨tm, tT⟩ := H.mu_off H' hz f1 hthr D.e1 hV
  have tk : Tw (nearJ (J \ Z) z) e (fun i (_ : ℝ) => Lk S' i) fun i _ => Lk S i := .of (H.bk hz) hk.fn D.e1
  obtain ⟨C1, p1, h1⟩ := dRr D Hc tq
  obtain ⟨C0, p0, h0⟩ := dRz D Hc tz
  obtain ⟨C2, p2, h2⟩ := dRX D Hc P
  obtain ⟨C3, p3, h3⟩ := dRw D Hc tq P
  obtain ⟨C4, p4, h4⟩ := dRk D Hc tT tm
  obtain ⟨C5, p5, h5⟩ := dRV D Hc tk
  have sl := fun i : ↥(J \ Z) => slc H.U H.hA H.hK H.M H.F' i.2
  have sl' := fun i : ↥(J \ Z) => slc H.U H.hA H.hK H'.M H'.F' i.2
  obtain ⟨C6, p6, h6⟩ := dRQ D Hc tq tz P (fun i => (sl i).Q.1) (fun i => (sl' i).Q.1) (fun i => (sl i).Z.1) (fun i => (sl' i).Z.1)
  refine ⟨C0 + C1 + C2 + C3 + C4 + C5 + C6, by positivity, ?_⟩
  filter_upwards [h0, h1, h2, h3, h4, h5, h6] with i h0 h1 h2 h3 h4 h5 h6 n
  have up : ∀ {C y : ℝ}, C ≤ C0 + C1 + C2 + C3 + C4 + C5 + C6 → |y| ≤ C * |e i| → |y| ≤ (C0 + C1 + C2 + C3 + C4 + C5 + C6) * |e i| := fun a b => b.trans (mul_le_mul_of_nonneg_right a (abs_nonneg _))
  rcases n with x | x | p | p | n
  · exact up (by linarith) (h1 x)
  · exact up (by linarith) (h0 x)
  · exact up (by linarith) (h2 p)
  · exact up (by linarith) (h3 p)
  · fin_cases n
    · exact up (by linarith) h4
    · exact up (by linarith) h5
    · exact up (by linarith) h6
end Flat
end Shut
end LCC19
