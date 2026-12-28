import LCC20_Ice4
import LCC20_LeafC
import LCC20_R2a
/-! WHAT A WORLD COMES TO FROM ONE SIDE OF A MOMENT IS A SLICE in the sense of `Leaf`: all equations of the slice hold for it. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC20
open LCC1 LCC2 LCC3 LCC13
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (Glued cube door)
open LCC10 (Shape Real3 mix qi up sD hof hmul L3 Fl)

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J O : Set ℝ} {A z : ℝ} {S : Story k}

section half
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : LCC19.Motion w K J A S) (H : Half w J O z S)
include H
/-- two sums that are equal on every slice near the moment have equal values there -/
lemma Half.same {f g : ℝ → ℝ} {a b : ℝ} (hf : Tendsto f (𝓝[O] z) (𝓝 a)) (hg : Tendsto g (𝓝[O] z) (𝓝 b)) (q : ∀ s ∈ J, f s = g s) : a = b := by
  have nb := H.ne
  exact tendsto_nhds_unique hf (hg.congr' (H.near.mono fun s hs => (q s hs).symm))
omit H in
lemma stuffM (hK : Stuff K A) (j : Fin k) (e : Event) : Tendsto (fun u => (K j).M (place u)) (At O e) (𝓝 ((K j).M (place e))) := (((hK.smooth j).1.comp place_cont).tendsto e).mono_left At_le
omit H in
lemma stuffm (hK : Stuff K A) (j : Fin k) (e : Event) : Tendsto (fun u => (K j).m (place u)) (At O e) (𝓝 ((K j).m (place e))) := (((hK.smooth j).2.comp place_cont).tendsto e).mono_left At_le
omit H in
lemma stuffFM (hK : Stuff K A) (j : Fin k) (s : ℝ) : Fn A s fun e => (K j).M (place e) := ⟨fun _ _ => ((hK.smooth j).1.comp place_cont).continuousAt, (hK.glued j).1⟩
omit H in
lemma stuffFm (hK : Stuff K A) (j : Fin k) (s : ℝ) : Fn A s fun e => (K j).m (place e) := ⟨fun _ _ => ((hK.smooth j).2.comp place_cont).continuousAt, (hK.glued j).2⟩
include M
include oJ hA hK in
/-- the push -/
lemma Half.push_eq {e : Event} (he : e 0 = z) (i : Fin 3) : D i.succ (ice O z S).Y e = (ice O z S).N e * ((ice O z S).pull w e / (ice O z S).p e * ∑ l, (ice O z S).h e i l * (ice O z S).F.P e l) := by
  have nb : (At O e).NeBot := At_ne (by rw [he]; exact H.ne)
  have r : Tendsto (fun u => S.pull w u / S.p u) (At O e) (𝓝 ((ice O z S).pull w e / (ice O z S).p e)) := by
    by_cases p0 : (ice O z S).p e = 0
    · rw [p0, div_zero]
      have T := H.lthr he
      have c : Tendsto (fun u => door (w.par (S.F.mu u))) (At O e) (𝓝 (door (w.par ((ice O z S).F.mu e)))) := by
        have a := ((T.continuousAt.tendsto.comp (H.lmu he)).const_mul w.c.a0).div_const (4 * Real.pi * w.c.G); exact a
      have l := (H.lp he).eventually_lt c (by rw [p0]; exact LCC9.door_pos _)
      refine tendsto_const_nhds.congr' (l.mono fun u hu => ?_)
      show 0 = (w.par (S.F.mu u)).slope (S.p u) / S.p u
      rw [LCC9.slope_under _ hu.le, zero_div]
    · exact (H.lpull he).div (H.lp he) p0
  have R := (H.lN he).mul (r.mul (tendsto_finsetSum Finset.univ fun l _ => (H.lh i l he).mul (H.lP l he)))
  have nr := At_ev (e := e) (p := fun s => ∀ u : Event, u 0 = s → u 0 ∈ J) (by rw [he]; exact H.near.mono fun s hs u hu => by rw [hu]; exact hs)
  exact tendsto_nhds_unique (H.ldY M i he) (R.congr' (nr.mono fun u hu => (LCC19.push_eq oJ hA hK M (hu u rfl) i).symm))
include oJ hA hK in
/-- the calm charge -/
lemma Half.charge_eq {φ : Event → ℝ} (hφ : Test A z φ) :
    Sum A z (fun e => (ice O z S).root e * (∑ i, (ice O z S).F.P e i * D i.succ φ e + (ice O z S).F.nu e * φ e)) = ∑ j, Sum A z fun e => (K j).m (place e) * (K j).f * φ (spot ((ice O z S).F.v j) e) := by
  refine H.same (f := fun s => Sum A s fun e => S.root e * (∑ i, S.F.P e i * D i.succ (still z φ) e + S.F.nu e * still z φ e)) (g := fun s => ∑ j, Sum A s fun e => (K j).m (place e) * (K j).f * still z φ (spot (S.F.v j) e))
    ?_ (tendsto_finsetSum _ fun j _ => ?_) fun s hs => LCC19.charge_eq oJ hA hK M hs (still_test hφ s)
  · refine H.sum (fun s hs => ?_) fun e he => (H.lroot he).mul ((tendsto_finsetSum _ fun i _ => (H.lP i he).mul (still_dat hφ i he)).add ((H.lnu he).mul (still_at hφ he)))
    have r := (LCC19.troot M hs).fn; have P := LCC19.fP M hs; have nu := (LCC19.tnu M hs).fn; have f := (still_test hφ s).fn; have d := fun i : Fin 3 => (still_test hφ s).dfn i.succ
    exact r.mul ((Fn.fin fun i => (P i).mul (d i)).add (nu.mul f))
  · refine H.sum (fun s hs => ?_) fun e he => ((stuffm hK j e).mul tendsto_const_nhds).mul (H.meet j (fun _ he => still_at hφ he) he)
    exact ((stuffFm hK j s).mul (Fn.const _)).mul (LCC19.fspot M hs j (still_test hφ s).fn)
include oJ hA hK in
/-- the energy -/
lemma Half.energy_eq {φ : Event → ℝ} (hφ : Test A z φ) :
    Sum A z (fun e => (ice O z S).root e * (φ e * L3 ((ice O z S).q e) (sD (ice O z S).h e) - ∑ i : Fin 3, D i.succ φ e * Fl ((ice O z S).q e) (sD (ice O z S).h e) i))
      = Sum A z (fun e => (ice O z S).root e * φ e * ((ice O z S).kk e - (ice O z S).grow e ^ 2 + 2 * w.Lam + 16 * Real.pi * w.c.G * (ice O z S).W w e))
        + 16 * Real.pi * w.c.G * ∑ j, Sum A z fun e => (K j).M (place e) * (ice O z S).gam j e * φ (spot ((ice O z S).F.v j) e) := by
  refine H.same (f := fun s => Sum A s fun e => S.root e * (still z φ e * L3 (S.q e) (sD S.h e) - ∑ i : Fin 3, D i.succ (still z φ) e * Fl (S.q e) (sD S.h e) i))
    (g := fun s => Sum A s (fun e => S.root e * still z φ e * (S.kk e - S.grow e ^ 2 + 2 * w.Lam + 16 * Real.pi * w.c.G * S.W w e)) + 16 * Real.pi * w.c.G * ∑ j, Sum A s fun e => (K j).M (place e) * S.gam j e * still z φ (spot (S.F.v j) e))
    ?_ (Tendsto.add ?_ (Tendsto.const_mul _ (tendsto_finsetSum _ fun j _ => ?_))) fun s hs => LCC19.energy_eq oJ hA hK M hs (still_test hφ s)
  · refine H.sum (fun s hs => ?_) fun e he => (H.lroot he).mul (((still_at hφ he).mul (H.lL3 oJ hA hK M he)).sub (tendsto_finsetSum _ fun i _ => (still_dat hφ i he).mul (H.lFl oJ hA hK M i he)))
    have r := (LCC19.troot M hs).fn; have f := (still_test hφ s).fn; have d := fun i : Fin 3 => (still_test hφ s).dfn i.succ
    have l : Fn A s fun e => L3 (S.q e) (sD S.h e) := ⟨fun e he => (LCC19.L3_c1 M (by rw [he]; exact hs)).continuousAt, LCC19.glue_L3 M⟩
    have fl : ∀ i, Fn A s fun e => Fl (S.q e) (sD S.h e) i := fun i => ⟨fun e he => (LCC19.Fl_c1 M (by rw [he]; exact hs) i).continuousAt, LCC19.glue_Fl M i⟩
    exact r.mul ((f.mul l).sub (Fn.fin fun i => (d i).mul (fl i)))
  · refine H.sum (fun s hs => ?_) fun e he => ((H.lroot he).mul (still_at hφ he)).mul ((((H.lkk oJ hA hK M he).sub ((H.lgrow oJ hA hK M he).pow 2)).add tendsto_const_nhds).add ((H.lW he).const_mul _))
    have r := (LCC19.troot M hs).fn; have f := (still_test hφ s).fn; have q := (LCC19.tkk M hs oJ hA hK).fn; have g := (LCC19.tgrow M hs oJ hA hK).fn; have W := LCC19.fW M hs
    exact (r.mul f).mul (((q.sub (g.pow 2)).add (Fn.const _)).add ((Fn.const _).mul W))
  · refine H.sum (fun s hs => ?_) fun e he => ((stuffM hK j e).mul (H.lgam M j he)).mul (H.meet j (fun _ he => still_at hφ he) he)
    exact ((stuffFM hK j s).mul (LCC19.fgam M hs j)).mul (LCC19.fspot M hs j (still_test hφ s).fn)
include oJ hA hK in
lemma Half.mean_eq : Sum A z (fun e => (ice O z S).root e * (ice O z S).Y e) = 0 :=
  H.same (f := fun s => Sum A s fun e => S.root e * S.Y e) (g := fun _ => 0) (H.sum (fun _ hs => (LCC19.troot M hs).fn.mul (LCC19.tY M hs).fn) fun _ he => (H.lroot he).mul (H.lY he)) tendsto_const_nhds fun _ hs => LCC19.Y_mean oJ hA hK M hs
include oJ hA hK in
/-- the even number that heeds the threshold -/
lemma Half.heed_eq : (ice O z S).kp (Fin.cons z 0) * bulk A z (ice O z S) = Sum A z fun e => (ice O z S).root e * (ice O z S).N e * deriv (fun m => Wr w.c (w.thr m) ((ice O z S).p e)) ((ice O z S).F.mu e) := by
  refine H.same (f := fun s => S.kp (Fin.cons s 0) * bulk A s S) (g := fun s => Sum A s fun e => S.root e * S.N e * deriv (fun m => Wr w.c (w.thr m) (S.p e)) (S.F.mu e))
    (((H.lkp (e := Fin.cons z 0) rfl).comp (cons_at O z 0)).mul (H.lbulk M)) ?_ fun s hs => LCC19.kp_is oJ hA hK M hs
  refine H.sum (fun s hs => ?_) fun e he => ((H.lroot he).mul (H.lN he)).mul (dWr_lim (H.lmu he) (H.lp he) (H.lthr he))
  have r := (LCC19.troot M hs).fn; have n := (LCC19.tN M hs).fn; have p := LCC19.fp M hs; have m := (LCC19.tmu M hs).fn
  have d : Fn A s fun e => deriv (fun m => Wr w.c (w.thr m) (S.p e)) (S.F.mu e) := ⟨fun e he => dWr_lim (m.c e he) (p.c e he) (M.thr e (by rw [he]; exact hs)), m.g.pair p.g fun a b => deriv (fun m => Wr w.c (w.thr m) b) a⟩
  exact (r.mul n).mul d
include oJ hA hK in
/-- the clock's rate -/
lemma Half.clock_eq : ∃ c : ℝ, ∀ ψ : Event → ℝ, Test A z ψ →
    c * Sum A z (fun e => (ice O z S).root e * ψ e) - 2 * Sum A z (fun e => (ice O z S).root e * ∑ i : Fin 3, ∑ j : Fin 3, (ice O z S).q e i j * D i.succ (ice O z S).N e * D j.succ ψ e)
      - 2 * Sum A z (fun e => (ice O z S).root e * (ice O z S).N e * ψ e * ((ice O z S).kk e - w.Lam))
      - 8 * Real.pi * w.c.G * ∑ j, Sum A z (fun e => (K j).M (place e) * (2 * (ice O z S).gam j e - 1 / (ice O z S).gam j e) * ((ice O z S).N (spot ((ice O z S).F.v j) e) * ψ (spot ((ice O z S).F.v j) e)))
      - 24 * Real.pi * w.c.G * Sum A z (fun e => (ice O z S).root e * (ice O z S).F.nu e * (ice O z S).Y e * ψ e)
      = 16 * Real.pi * w.c.G * Sum A z fun e => (ice O z S).root e * (ice O z S).N e * (ice O z S).H w e * ψ e := by
  -- each term but the first comes to a value
  have T1 : ∀ ψ : Event → ℝ, Test A z ψ → Tendsto (fun s => Sum A s fun e => S.root e * still z ψ e) (𝓝[O] z) (𝓝 (Sum A z fun e => (ice O z S).root e * ψ e)) := fun ψ hψ =>
    H.sum (fun s hs => (LCC19.troot M hs).fn.mul (still_test hψ s).fn) fun e he => (H.lroot he).mul (still_at hψ he)
  have T2 : ∀ ψ : Event → ℝ, Test A z ψ → Tendsto (fun s => Sum A s fun e => S.root e * ∑ i : Fin 3, ∑ j : Fin 3, S.q e i j * D i.succ S.N e * D j.succ (still z ψ) e) (𝓝[O] z) (𝓝 (Sum A z fun e => (ice O z S).root e * ∑ i : Fin 3, ∑ j : Fin 3, (ice O z S).q e i j * D i.succ (ice O z S).N e * D j.succ ψ e)) := fun ψ hψ =>
    H.sum (fun s hs => (LCC19.troot M hs).fn.mul (Fn.fin fun i => Fn.fin fun j => ((LCC19.tq M hs i j).fn.mul ((LCC19.tN M hs).dfn i.succ)).mul ((still_test hψ s).dfn j.succ)))
      fun e he => (H.lroot he).mul (tendsto_finsetSum _ fun i _ => tendsto_finsetSum _ fun j _ => ((H.lq i j he).mul (H.ldN M i he)).mul (still_dat hψ j he))
  have T3 : ∀ ψ : Event → ℝ, Test A z ψ → Tendsto (fun s => Sum A s fun e => S.root e * S.N e * still z ψ e * (S.kk e - w.Lam)) (𝓝[O] z) (𝓝 (Sum A z fun e => (ice O z S).root e * (ice O z S).N e * ψ e * ((ice O z S).kk e - w.Lam))) := fun ψ hψ =>
    H.sum (fun s hs => (((LCC19.troot M hs).fn.mul (LCC19.tN M hs).fn).mul (still_test hψ s).fn).mul ((LCC19.tkk M hs oJ hA hK).fn.sub (Fn.const _)))
      fun e he => (((H.lroot he).mul (H.lN he)).mul (still_at hψ he)).mul ((H.lkk oJ hA hK M he).sub tendsto_const_nhds)
  have T4 : ∀ ψ : Event → ℝ, Test A z ψ → ∀ j, Tendsto (fun s => Sum A s fun e => (K j).M (place e) * (2 * S.gam j e - 1 / S.gam j e) * (S.N (spot (S.F.v j) e) * still z ψ (spot (S.F.v j) e))) (𝓝[O] z)
      (𝓝 (Sum A z fun e => (K j).M (place e) * (2 * (ice O z S).gam j e - 1 / (ice O z S).gam j e) * ((ice O z S).N (spot ((ice O z S).F.v j) e) * ψ (spot ((ice O z S).F.v j) e)))) := fun ψ hψ j => by
    refine H.sum (fun s hs => ?_) fun e he => ((stuffM hK j e).mul (((H.lgam M j he).const_mul 2).sub (tendsto_const_nhds.div (H.lgam M j he) (H.pgam M j he).ne'))).mul ((H.meet j (fun _ he => H.lN he) he).mul (H.meet j (fun _ he => still_at hψ he) he))
    have g := LCC19.fgam M hs j
    have gi : Fn A s fun e => 1 / S.gam j e := (Fn.const 1).div g fun e he => by have := LCC19.gam_one M (e := e) (by rw [he]; exact hs) j; linarith
    exact ((stuffFM hK j s).mul (((Fn.const _).mul g).sub gi)).mul ((LCC19.fspot M hs j (LCC19.tN M hs).fn).mul (LCC19.fspot M hs j (still_test hψ s).fn))
  have T5 : ∀ ψ : Event → ℝ, Test A z ψ → Tendsto (fun s => Sum A s fun e => S.root e * S.F.nu e * S.Y e * still z ψ e) (𝓝[O] z) (𝓝 (Sum A z fun e => (ice O z S).root e * (ice O z S).F.nu e * (ice O z S).Y e * ψ e)) := fun ψ hψ =>
    H.sum (fun s hs => (((LCC19.troot M hs).fn.mul (LCC19.tnu M hs).fn).mul (LCC19.tY M hs).fn).mul (still_test hψ s).fn) fun e he => (((H.lroot he).mul (H.lnu he)).mul (H.lY he)).mul (still_at hψ he)
  have T6 : ∀ ψ : Event → ℝ, Test A z ψ → Tendsto (fun s => Sum A s fun e => S.root e * S.N e * S.H w e * still z ψ e) (𝓝[O] z) (𝓝 (Sum A z fun e => (ice O z S).root e * (ice O z S).N e * (ice O z S).H w e * ψ e)) := fun ψ hψ =>
    H.sum (fun s hs => (((LCC19.troot M hs).fn.mul (LCC19.tN M hs).fn).mul (LCC19.fH M hs)).mul (still_test hψ s).fn) fun e he => (((H.lroot he).mul (H.lN he)).mul (H.lH he)).mul (still_at hψ he)
  -- so all but the first, taken together
  let R : (Event → ℝ) → ℝ → ℝ := fun ψ s => 16 * Real.pi * w.c.G * Sum A s (fun e => S.root e * S.N e * S.H w e * still z ψ e)
      + 2 * Sum A s (fun e => S.root e * ∑ i : Fin 3, ∑ j : Fin 3, S.q e i j * D i.succ S.N e * D j.succ (still z ψ) e)
      + 2 * Sum A s (fun e => S.root e * S.N e * still z ψ e * (S.kk e - w.Lam))
      + 8 * Real.pi * w.c.G * ∑ j, Sum A s (fun e => (K j).M (place e) * (2 * S.gam j e - 1 / S.gam j e) * (S.N (spot (S.F.v j) e) * still z ψ (spot (S.F.v j) e)))
      + 24 * Real.pi * w.c.G * Sum A s (fun e => S.root e * S.F.nu e * S.Y e * still z ψ e)
  have eq : ∀ ψ : Event → ℝ, Test A z ψ → ∀ s ∈ J, S.c1 w s * Sum A s (fun e => S.root e * still z ψ e) = R ψ s := fun ψ hψ s hs => by
    have := LCC19.clock_eq oJ hA hK M hs (still_test hψ s); simp only [R]; linarith
  have TR : ∀ ψ : Event → ℝ, Test A z ψ → Tendsto (R ψ) (𝓝[O] z) (𝓝 (16 * Real.pi * w.c.G * Sum A z (fun e => (ice O z S).root e * (ice O z S).N e * (ice O z S).H w e * ψ e)
      + 2 * Sum A z (fun e => (ice O z S).root e * ∑ i : Fin 3, ∑ j : Fin 3, (ice O z S).q e i j * D i.succ (ice O z S).N e * D j.succ ψ e)
      + 2 * Sum A z (fun e => (ice O z S).root e * (ice O z S).N e * ψ e * ((ice O z S).kk e - w.Lam))
      + 8 * Real.pi * w.c.G * ∑ j, Sum A z (fun e => (K j).M (place e) * (2 * (ice O z S).gam j e - 1 / (ice O z S).gam j e) * ((ice O z S).N (spot ((ice O z S).F.v j) e) * ψ (spot ((ice O z S).F.v j) e)))
      + 24 * Real.pi * w.c.G * Sum A z (fun e => (ice O z S).root e * (ice O z S).F.nu e * (ice O z S).Y e * ψ e))) := fun ψ hψ =>
    ((((T6 ψ hψ).const_mul _).add ((T2 ψ hψ).const_mul _)).add ((T3 ψ hψ).const_mul _)).add ((tendsto_finsetSum _ fun j _ => T4 ψ hψ j).const_mul _) |>.add ((T5 ψ hψ).const_mul _)
  -- the number that stands before the first: told by the test 1
  have one := TR (fun _ => 1) (Test.const 1)
  have b1 : Tendsto (fun s => Sum A s fun e => S.root e * still z (fun _ => 1) e) (𝓝[O] z) (𝓝 (bulk A z (ice O z S))) := by
    have := T1 (fun _ => 1) (Test.const 1); simp only [mul_one] at this; exact this
  have b0 := H.pbulk oJ hA hK M
  have cl := (one.div b1 b0.ne').congr' (f₂ := fun s => S.c1 w s) (by
    filter_upwards [H.near, b1.eventually (lt_mem_nhds b0)] with s hs hb
    show R (fun _ => 1) s / _ = _
    rw [← eq _ (Test.const 1) s hs, mul_div_cancel_right₀ _ hb.ne'])
  obtain ⟨c, hc⟩ : ∃ c, Tendsto (fun s => S.c1 w s) (𝓝[O] z) (𝓝 c) := ⟨_, cl⟩
  refine ⟨c, fun ψ hψ => ?_⟩
  have := H.same (hc.mul (T1 ψ hψ)) (TR ψ hψ) (eq ψ hψ)
  linarith
include oJ hA hK in
/-- WHAT A WORLD COMES TO FROM ONE SIDE IS A SLICE -/
theorem Half.leaf : L.Leaf w K A z (ice O z S) where
  N1 := H.tN M
  N0 := fun e he => H.pN he
  h1 := H.th oJ hA hK M
  h0 := fun e he => H.r3 he
  gss := fun e i j => LCC10.mixss _ _ _ i j
  Y1 := H.tY M
  nuF := H.fnu M
  PF := H.fP M
  pF := H.fp oJ hA hK M
  WF := H.fW oJ hA hK M
  pullF := H.fpull oJ hA hK M
  mbF := H.fmb oJ hA hK M
  gamF := H.sgam M
  spotF := fun j f hf => hf.spot (fun e _ => H.cv j e) (H.gv M j)
  own0 := fun j e he => H.pown M j he
  bs := fun e he i j => by rw [H.ibend oJ hA hK M, H.ibend oJ hA hK M]; exact H.bend_symm oJ M (e := tl z e) rfl i j
  thr := fun e he => H.lthr he
  nu := fun e he => H.inu oJ hA hK M he
  mu := fun e he => H.imu oJ hA hK M he
  grow := fun e he => H.igrow oJ hA hK M he
  kp := fun e he => H.ikp oJ hA hK M he
  push := fun e he i => H.push_eq oJ hA hK M he i
  charge := fun φ hφ => H.charge_eq oJ hA hK M hφ
  energy := fun φ hφ => H.energy_eq oJ hA hK M hφ
  mean := H.mean_eq oJ hA hK M
  heed := H.heed_eq oJ hA hK M
  clock := H.clock_eq oJ hA hK M
end half
end LCC20
