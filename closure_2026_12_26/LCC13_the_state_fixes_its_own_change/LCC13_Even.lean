import LCC13_KindB
import LCC13_KindC
/-! How smooth and how glued the names of a slice are. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (Glued cube slab door)
open LCC10 hiding Same Bump

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k} {t : ℝ}
section smooth
variable (M : Motion w K J A S) {e : Event} (he : e 0 ∈ J)
include M he
lemma root_pos : 0 < S.root e := root0 M he
lemma root_c2 : ContDiffAt ℝ 2 S.root e := cd_root (M.h2 he) (M.det he)
lemma q_c2 (i j : Fin 3) : ContDiffAt ℝ 2 (fun z => S.q z i j) e := cd_qi (M.h2 he) (M.det he) i j
lemma sD_c1 (c : Fin 4) (i j : Fin 3) : ContDiffAt ℝ 1 (fun z => sD S.h z c i j) e := D_c1 (M.h2 he i j) c
lemma sig_c1 : ContDiffAt ℝ 1 S.sig e := by
  have a : ContDiffAt ℝ 1 (fun z => LCC9.spread S.l z) e := by
    unfold LCC9.spread; exact ContDiffAt.sum fun i _ => D_c1 (M.l2 he i) i.succ
  exact a.div ((root_c2 M he).of_le (by norm_num)) (root_pos M he).ne'
omit M in
/-- near an event of the times J all events are of the times J -/
lemma around (oJ : IsOpen J) : ∀ᶠ z in 𝓝 e, z 0 ∈ J := (oJ.preimage (continuous_apply (0 : Fin 4))).mem_nhds he
end smooth
section smooth
variable (M : Motion w K J A S) {e : Event} (he : e 0 ∈ J)
include M he
omit M he in
lemma bend_told (z : Event) (i j : Fin 3) : S.bend z i j = sD S.h z 0 i j / (2 * S.N z) - S.h z i j * (LCC9.spread S.l z / S.root z / S.N z) := by
  unfold Story.bend LCC11.bowk LCC11.bow
  simp only [PiLp.zero_apply, D_none, zero_mul, mul_zero, add_zero, Finset.sum_const_zero, sub_zero]; rfl
lemma spread_c1 : ContDiffAt ℝ 1 (fun z => LCC9.spread S.l z) e := by
  unfold LCC9.spread; exact ContDiffAt.sum fun i _ => D_c1 (M.l2 he i) i.succ
lemma bend_c1 (i j : Fin 3) : ContDiffAt ℝ 1 (fun z => S.bend z i j) e := by
  have n := (M.N.2 e he).ne'
  simp only [bend_told]
  exact ((sD_c1 M he 0 i j).div (contDiffAt_const.mul (n1 M he)) (mul_ne_zero two_ne_zero n)).sub
    (((M.h2 he i j).of_le (by norm_num)).mul (((spread_c1 M he).div ((root_c2 M he).of_le (by norm_num)) (root_pos M he).ne').div (n1 M he) n))
lemma L3_c1 : ContDiffAt ℝ 1 (fun z => L3 (S.q z) (sD S.h z)) e := by
  have a := cd_L3 (n := 1) (x := e) (q := S.q) (s := fun z m => sD S.h z m.succ) (fun i j => (q_c2 M he i j).of_le (by norm_num)) (fun m i j => sD_c1 M he m.succ i j)
  have b : (fun z => L3 (S.q z) (Fin.cons 0 fun m : Fin 3 => sD S.h z m.succ)) = fun z => L3 (S.q z) (sD S.h z) := funext fun z => LCC11.L3_tail _ _
  rwa [b] at a
lemma Fl_c1 (i : Fin 3) : ContDiffAt ℝ 1 (fun z => Fl (S.q z) (sD S.h z) i) e := by
  have a := cd_Fl (n := 1) (x := e) (q := S.q) (s := fun z m => sD S.h z m.succ) (fun i j => (q_c2 M he i j).of_le (by norm_num)) (fun m i j => sD_c1 M he m.succ i j) i
  have b : (fun z => Fl (S.q z) (Fin.cons 0 fun m : Fin 3 => sD S.h z m.succ) i) = fun z => Fl (S.q z) (sD S.h z) i := funext fun z => LCC11.Fl_tail _ _ _
  rwa [b] at a
lemma mb_c1 (i j : Fin 3) : ContDiffAt ℝ 1 (fun z => S.mb z i j) e := by
  unfold Story.mb up; exact ContDiffAt.sum fun l _ => ((q_c2 M he i l).of_le (by norm_num)).mul (bend_c1 M he l j)
lemma grow_c1 : ContDiffAt ℝ 1 S.grow e := by
  have : S.grow = fun z => ∑ i, S.mb z i i := funext fun z => grow_sum
  rw [this]; exact ContDiffAt.sum fun i _ => mb_c1 M he i i
lemma kk_c1 : ContDiffAt ℝ 1 S.kk e := by
  unfold Story.kk; exact ContDiffAt.sum fun i _ => ContDiffAt.sum fun j _ => (mb_c1 M he i j).mul (mb_c1 M he j i)
lemma Y_c1 : ContDiffAt ℝ 1 S.Y e := (n1 M he).mul (M.y e he)
lemma kp_c1 : ContDiffAt ℝ 1 S.kp e := (n1 M he).mul (M.even.2.1 e he)
lemma p_ca : ContinuousAt S.p e := by
  have a : ∀ i, ContinuousAt (fun z => S.F.P z i) e := fun i => (PiLp.continuous_apply 2 _ i).continuousAt.comp (M.P e he)
  have b : ∀ i j, ContinuousAt (fun z => S.h z i j) e := fun i j => (M.h2 he i j).continuousAt
  unfold Story.p sq
  exact (tendsto_finsetSum _ fun i _ => tendsto_finsetSum _ fun j _ => ((b i j).mul (a i)).mul (a j)).sqrt
lemma W_ca : ContinuousAt (S.W w) e := by
  have a : ContinuousAt (fun z => (w.thr (S.F.mu z), S.p z)) e := (ContinuousAt.comp (g := w.thr) (f := S.F.mu) (M.thr e he).continuousAt (M.even.2.2 e he).continuousAt).prodMk (p_ca M he)
  exact ContinuousAt.comp (g := fun z : ℝ × ℝ => Wr w.c z.1 z.2) (f := fun z => (w.thr (S.F.mu z), S.p z)) (Wr_c1 w.c (w.pos _) (S.p e)).continuousAt a
lemma pull_ca : ContinuousAt (S.pull w) e := by
  have a : Tendsto (fun z => (w.par (S.F.mu z)).slope (S.p z) - (w.par (S.F.mu e)).slope (S.p z)) (𝓝 e) (𝓝 0) := by
    refine squeeze_zero_norm (a := fun z => w.c.a0 / w.c.eps * |w.thr (S.F.mu z) - w.thr (S.F.mu e)|) (fun z => slope_thr w _ _ _) ?_
    have c : ContinuousAt (fun z => w.thr (S.F.mu z)) e := ContinuousAt.comp (g := w.thr) (f := S.F.mu) (M.thr e he).continuousAt (M.even.2.2 e he).continuousAt
    have d : ContinuousAt (fun z => w.c.a0 / w.c.eps * |w.thr (S.F.mu z) - w.thr (S.F.mu e)|) e := continuousAt_const.mul (c.sub continuousAt_const).abs
    have := d.tendsto; rwa [sub_self, abs_zero, mul_zero] at this
  have b : ContinuousAt (fun z => (w.par (S.F.mu e)).slope (S.p z)) e := (w.par (S.F.mu e)).slope_cont.continuousAt.comp (p_ca M he)
  have := a.add b.tendsto
  rw [zero_add] at this
  refine this.congr fun z => ?_
  show _ - _ + _ = _; rw [sub_add_cancel]; rfl
lemma own_pos (j : Fin k) : 0 < S.own j e := by
  refine Real.sqrt_pos.2 (sub_pos.2 ?_)
  have := M.slow j e he
  refine lt_of_eq_of_lt ?_ this
  unfold sq dash; rfl
lemma spot_c1 (j : Fin k) : ContDiffAt ℝ 1 (spot (S.F.v j)) e := by
  have : spot (S.F.v j) = fun e => e + emb (S.F.v j e) := funext fun e => spot_emb _ _
  rw [this]; exact contDiffAt_id.add (emb.contDiff.contDiffAt.comp e ((M.v j).1 e he))
lemma dash_c1 (j : Fin k) (i : Fin 3) : ContDiffAt ℝ 1 (fun z => dash (S.F.v j) z i) e := M.vd he j i
/-- what a bit of matter meets where it stands -/
lemma at_spot {f : Event → ℝ} (j : Fin k) {n : WithTop ℕ∞} (hn : n ≤ 1) (hf : ∀ e, e 0 ∈ J → ContDiffAt ℝ n f e) : ContDiffAt ℝ n (fun z => f (spot (S.F.v j) z)) e :=
  ContDiffAt.comp (g := f) (f := spot (S.F.v j)) e (hf _ he) ((spot_c1 M he j).of_le hn)
lemma own_c1 (j : Fin k) : ContDiffAt ℝ 1 (S.own j) e := by
  have a : ContDiffAt ℝ 1 (fun z => S.N (spot (S.F.v j) z)) e := at_spot M he j le_rfl fun _ h => n1 M h
  have b : ∀ i l, ContDiffAt ℝ 1 (fun z => S.h (spot (S.F.v j) z) i l) e := fun i l => at_spot M he j le_rfl (f := fun z => S.h z i l) fun _ h => (M.h2 h i l).of_le (by norm_num)
  have c : ContDiffAt ℝ 1 (fun z => S.N (spot (S.F.v j) z) ^ 2 - sq (S.h (spot (S.F.v j) z)) (dash (S.F.v j) z)) e := by
    unfold sq; exact (a.pow 2).sub (ContDiffAt.sum fun i _ => ContDiffAt.sum fun l _ => ((b i l).mul (dash_c1 M he j i)).mul (dash_c1 M he j l))
  exact c.sqrt (Real.sqrt_pos.1 (own_pos M he j)).ne'
lemma gam_c1 (j : Fin k) : ContDiffAt ℝ 1 (S.gam j) e := (at_spot M he j le_rfl fun _ h => n1 M h).div (own_c1 M he j) (own_pos M he j).ne'
lemma mom_c1 (j : Fin k) (i : Fin 3) : ContDiffAt ℝ 1 (fun z => S.mom j z i) e := by
  have b : ∀ i l, ContDiffAt ℝ 1 (fun z => S.h (spot (S.F.v j) z) i l) e := fun i l => at_spot M he j le_rfl (f := fun z => S.h z i l) fun _ h => (M.h2 h i l).of_le (by norm_num)
  exact (ContDiffAt.sum fun l _ => (b i l).mul (dash_c1 M he j l)).div (own_c1 M he j) (own_pos M he j).ne'
lemma Gd_ca : ContinuousAt (Gd w S) e := by
  have a : ContinuousAt (fderiv ℝ (Act w)) (Jt S e) := by
    have := (Act_cd (M.nice he)); rw [M.hat_raw he] at this
    exact (this.fderiv_right (m := 0) (by simp)).continuousAt
  refine a.comp (f := Jt S) ?_
  have h := fun i j => (M.h2 he i j).continuousAt
  have dh := fun c i j => (sD_c1 M he c i j).continuousAt
  have dn := fun i : Fin 3 => (D_c1 (M.n2 he) i.succ).continuousAt
  have sp := (spread_c1 M he).continuousAt
  have n0 := (n1 M he).continuousAt
  have y0 := (M.y e he).continuousAt; have nu0 := (M.even.1 e he).continuousAt; have kap0 := (M.even.2.1 e he).continuousAt; have mu0 := (M.even.2.2 e he).continuousAt
  have dy := fun i : Fin 3 => D_ca (M.y e he) i.succ
  have dnu := fun i : Fin 3 => D_ca (M.even.1 e he) i.succ
  have dkap := fun i : Fin 3 => D_ca (M.even.2.1 e he) i.succ
  have dmu := fun i : Fin 3 => D_ca (M.even.2.2 e he) i.succ
  have a1 := n0.prodMk (continuousAt_pi.2 dn)
  have a2 : ContinuousAt (fun z => (S.h z, sD S.h z)) e := (continuousAt_pi.2 fun i => continuousAt_pi.2 fun j => h i j).prodMk (continuousAt_pi.2 fun c => continuousAt_pi.2 fun i => continuousAt_pi.2 fun j => dh c i j)
  have b1 : ContinuousAt (fun z => (S.N z * S.F.y z, fun i : Fin 3 => S.N z * D i.succ S.F.y z + S.F.y z * D i.succ S.N z)) e := (n0.mul y0).prodMk (continuousAt_pi.2 fun i => (n0.mul (dy i)).add (y0.mul (dn i)))
  have b3 : ContinuousAt (fun z => (S.N z * S.F.kap z, fun i : Fin 3 => S.N z * D i.succ S.F.kap z + S.F.kap z * D i.succ S.N z)) e := (n0.mul kap0).prodMk (continuousAt_pi.2 fun i => (n0.mul (dkap i)).add (kap0.mul (dn i)))
  have b2 := nu0.prodMk (continuousAt_pi.2 dnu)
  have b4 := mu0.prodMk (continuousAt_pi.2 dmu)
  have b := b1.prodMk (b2.prodMk (b3.prodMk b4))
  have c := (M.P e he).prodMk ((M.keep.1 e he).continuousAt.prodMk ((M.keep.2.1 e he).continuousAt.prodMk (M.keep.2.2 e he).continuousAt))
  exact a1.prodMk (a2.prodMk (sp.prodMk (b.prodMk c)))
end smooth

section glue
variable (M : Motion w K J A S)
include M
lemma glue_h : Glued A S.h := M.glued.2.1
lemma glue_root : Glued A S.root := (glue_h M).map fun h => √(Matrix.of h).det
lemma glue_q : Glued A S.q := (glue_h M).map qi
lemma glue_sD : Glued A (sD S.h) := fun e m => by funext c i j; exact ((glue_h M).map fun h => h i j).D c e m
lemma glue_spread : Glued A (LCC9.spread S.l) := fun e m => Finset.sum_congr rfl fun i _ => (M.glued.2.2.1.map fun u => u i).D i.succ e m
lemma glue_sig : Glued A S.sig := (glue_spread M).pair (glue_root M) fun a b => a / b
lemma glue_bend : Glued A S.bend := fun e m => by
  funext i j; simp only [bend_told]
  rw [glue_sD M e m, M.glued.1 e m, glue_h M e m, glue_spread M e m, glue_root M e m]
lemma glue_mb : Glued A S.mb := (glue_q M).pair (glue_bend M) fun a b => up a b
lemma glue_grow : Glued A S.grow := (glue_h M).pair (glue_bend M) fun a b => ∑ i, ((Matrix.of a)⁻¹ * Matrix.of b) i i
lemma glue_kk : Glued A S.kk := (glue_mb M).map fun a => ∑ i, ∑ j, a i j * a j i
lemma glue_Y : Glued A S.Y := M.glued.1.pair M.glued.2.2.2.1 fun a b => a * b
lemma glue_kp : Glued A S.kp := M.glued.1.pair M.glued.2.2.2.2.2.2.1 fun a b => a * b
lemma glue_nu : Glued A S.F.nu := M.glued.2.2.2.2.2.1
lemma glue_mu : Glued A S.F.mu := M.glued.2.2.2.2.2.2.2.1
lemma glue_p : Glued A S.p := (glue_h M).pair M.glued.2.2.2.2.1 fun a b => √(sq a b)
lemma glue_W : Glued A (S.W w) := (glue_mu M).pair (glue_p M) fun a b => Wr w.c (w.thr a) b
lemma glue_pull : Glued A (S.pull w) := (glue_mu M).pair (glue_p M) fun a b => (w.par a).slope b
lemma glue_own (j : Fin k) : Glued A (S.own j) := fun e m => by
  unfold Story.own
  have a := Glued_spot (M.glue_v j) M.glued.1 e m; have b := Glued_spot (M.glue_v j) (glue_h M) e m; have c := glue_dash (M.glue_v j) e m
  simp only at a b
  rw [a, b, c]
lemma glue_gam (j : Fin k) : Glued A (S.gam j) := (Glued_spot (M.glue_v j) M.glued.1).pair (glue_own M j) fun a b => a / b
lemma glue_mom (j : Fin k) : Glued A (S.mom j) := fun e m => by
  funext i; unfold Story.mom
  have b := Glued_spot (M.glue_v j) (glue_h M) e m; have c := glue_dash (M.glue_v j) e m; have d := glue_own M j e m
  simp only at b
  rw [b, c, d]
lemma glue_L3 : Glued A fun e => L3 (S.q e) (sD S.h e) := (glue_q M).pair (glue_sD M) fun a b => L3 a b
lemma glue_Fl (i : Fin 3) : Glued A fun e => Fl (S.q e) (sD S.h e) i := (glue_q M).pair (glue_sD M) fun a b => Fl a b i
lemma glue_Gd : Glued A (Gd w S) := fun e m => by
  have : Jt S (e + A • Pi.single m.succ 1) = Jt S e := by
    obtain ⟨gn, gh, gl, gy, gP, gnu, gk, gmu, gQ, gZ, gX, -⟩ := M.glued
    unfold Jt jets
    have d1 := fun i : Fin 3 => gn.D i.succ e m; have d2 := fun i : Fin 3 => gy.D i.succ e m; have d3 := fun i : Fin 3 => gnu.D i.succ e m; have d4 := fun i : Fin 3 => gk.D i.succ e m; have d5 := fun i : Fin 3 => gmu.D i.succ e m
    rw [gn e m, gh e m, glue_sD M e m, glue_spread M e m, gy e m, gP e m, gnu e m, gk e m, gmu e m, gQ e m, gZ e m, gX e m]
    simp only [d1, d2, d3, d4, d5]
  unfold Gd; rw [this]
end glue
end LCC13
