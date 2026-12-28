import LCC20_Ice3
import LCC19_p13A2
/-! THE EQUATIONS OF THE SLICE HOLD FOR WHAT A WORLD COMES TO FROM ONE SIDE. They hold on every slice near the moment, all terms come to values, so they hold for these values. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC20
open LCC1 LCC2 LCC3 LCC13
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (Glued cube door)
open LCC10 (Shape Real3 mix qi up sD hof hmul L3 Fl)

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J O : Set ℝ} {A z : ℝ} {S : Story k}

/-- the slope of the push's energy in the charge that the threshold reads, where charge and flux come to values -/
lemma dWr_lim {l : Filter Event} {m p : Event → ℝ} {m0 p0 : ℝ} (hm : Tendsto m l (𝓝 m0)) (hp : Tendsto p l (𝓝 p0)) (T : ContDiffAt ℝ 1 w.thr m0) :
    Tendsto (fun u => deriv (fun x => Wr w.c (w.thr x) (p u)) (m u)) l (𝓝 (deriv (fun x => Wr w.c (w.thr x) p0) m0)) := by
  let G : ℝ × ℝ → ℝ := fun q => Wr w.c (w.thr q.1) q.2
  have cG : ContDiffAt ℝ 1 G (m0, p0) := ContDiffAt.comp (g := fun q : ℝ × ℝ => Wr w.c q.1 q.2) (f := fun q : ℝ × ℝ => (w.thr q.1, q.2)) (m0, p0) (Wr_c1 w.c (w.pos m0) p0)
    ((ContDiffAt.comp (g := w.thr) (f := Prod.fst) (m0, p0) T contDiffAt_fst).prodMk contDiffAt_snd)
  have key : ∀ q : ℝ × ℝ, DifferentiableAt ℝ G q → deriv (fun x => Wr w.c (w.thr x) q.2) q.1 = fderiv ℝ G q (1, 0) := fun q d => by
    have a : HasDerivAt (fun x : ℝ => (x, q.2)) ((1 : ℝ), (0 : ℝ)) q.1 := (hasDerivAt_id q.1).prodMk (hasDerivAt_const _ _)
    exact (d.hasFDerivAt.comp_hasDerivAt q.1 a).deriv
  have nr : ∀ᶠ q in 𝓝 (m0, p0), DifferentiableAt ℝ G q := (cG.eventually (by simp)).mono fun q h => h.differentiableAt (by simp)
  have cf : ContinuousAt (fun q => fderiv ℝ G q (1, 0)) (m0, p0) := (cG.fderiv_right (m := 0) (by simp)).continuousAt.clm_apply continuousAt_const
  have t : Tendsto (fun u => (m u, p u)) l (𝓝 (m0, p0)) := hm.prodMk_nhds hp
  rw [key (m0, p0) nr.self_of_nhds]
  refine (cf.tendsto.comp t).congr' ?_
  filter_upwards [t.eventually nr] with u hu using (key (m u, p u) hu).symm

section half
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : LCC19.Motion w K J A S) (H : Half w J O z S)
include M H
/-! ### gluing and smoothness -/
lemma Half.gN : Glued A (ice O z S).N := fz_glue H.ne M.glued.1 H.Nh
lemma Half.gb (i j : Fin 3) : Glued A (fz O z fun u => S.bend u i j) := fz_glue H.ne (fun e m => congrFun (congrFun (LCC19.glue_bend M e m) i) j) (H.bend i j)
lemma Half.gh (i j : Fin 3) : Glued A fun e => (ice O z S).h e i j := fun e m => by
  have a := fz_glue H.ne (M.glued.2.1.map fun h => h i j) (H.hij i j) e m
  have b := H.gN M e m; have c := H.gb M i j e m
  show fz O z (fun u => S.h u i j) _ + ((e + A • (Pi.single m.succ 1 : Event)) 0 - z) * (2 * (ice O z S).N _ * fz O z (fun u => S.bend u i j) _) = fz O z (fun u => S.h u i j) e + (e 0 - z) * (2 * (ice O z S).N e * fz O z (fun u => S.bend u i j) e)
  rw [a, b, c]; simp
lemma Half.gv (j : Fin k) : Glued A ((ice O z S).F.v j) := fun e m => by
  ext i
  have a := fz_glue H.ne ((M.glue_v j).map fun u => u i) (.of fun e he => (PiLp.continuous_apply 2 _ i).continuousAt.comp (H.v j e he)) e m
  have b := fz_glue H.ne (((M.glue_v j).map fun u => u i).D 0) (H.dv j i 0) e m
  show fz O z (fun u => S.F.v j u i) _ + ((e + A • (Pi.single m.succ 1 : Event)) 0 - z) * fz O z (D 0 fun u => S.F.v j u i) _ = fz O z (fun u => S.F.v j u i) e + (e 0 - z) * fz O z (D 0 fun u => S.F.v j u i) e
  rw [a, b]; simp
include oJ hA hK in
lemma Half.th (i j : Fin 3) : Test A z fun e => (ice O z S).h e i j := ⟨fun _ _ => (H.ih1 oJ hA hK M i j).contDiffAt, H.gh M i j⟩
lemma Half.tN : Test A z (ice O z S).N := ⟨fun _ _ => (H.fzN M).1.contDiffAt, H.gN M⟩
lemma Half.tY : Test A z (ice O z S).Y := ⟨fun _ _ => ((H.fzN M).1.mul (H.fzy M).1).contDiffAt, (H.gN M).pair (fz_glue H.ne M.glued.2.2.2.1 H.y.1) fun a b => a * b⟩
lemma Half.fP (i : Fin 3) : Fn A z fun e => (ice O z S).F.P e i := ⟨fun _ _ => (fz_cont H.ne (H.hP i)).continuousAt, fz_glue H.ne (M.glued.2.2.2.2.1.map fun P => P i) (H.hP i)⟩
lemma Half.fnu : Fn A z (ice O z S).F.nu := ⟨fun _ _ => (fz_cont H.ne H.nu).continuousAt, fz_glue H.ne M.glued.2.2.2.2.2.1 H.nu⟩
lemma Half.fmu : Fn A z (ice O z S).F.mu := ⟨fun _ _ => (fz_cont H.ne H.mu).continuousAt, fz_glue H.ne M.glued.2.2.2.2.2.2.2.1 H.mu⟩
include oJ hA hK in
lemma Half.fp : Fn A z (ice O z S).p := Fn.sqrt (Fn.fin fun i => Fn.fin fun j => ((H.th oJ hA hK M i j).fn.mul (H.fP M i)).mul (H.fP M j))
include oJ hA hK in
lemma Half.fW : Fn A z ((ice O z S).W w) := ⟨fun e he => (law_lim ((H.fmu M).c e he) ((H.fp oJ hA hK M).c e he) (H.lthr he)).1, (H.fmu M).g.pair (H.fp oJ hA hK M).g fun a b => Wr w.c (w.thr a) b⟩
include oJ hA hK in
lemma Half.fpull : Fn A z ((ice O z S).pull w) := ⟨fun e he => (law_lim ((H.fmu M).c e he) ((H.fp oJ hA hK M).c e he) (H.lthr he)).2, (H.fmu M).g.pair (H.fp oJ hA hK M).g fun a b => (w.par a).slope b⟩
include oJ hA hK in
lemma Half.fmb (i j : Fin 3) : Fn A z fun e => (ice O z S).mb e i j := by
  have q : ∀ i l, Fn A z fun e => (ice O z S).q e i l := fun i l => ⟨fun e he => (LCC10.cd_qi (fun i j => (H.th oJ hA hK M i j).c1 e he) (LCC10.real_det (H.r3 he)) i l).continuousAt,
    Glued.map (f := (ice O z S).h) (fun e m => by funext a b; exact H.gh M a b e m) fun h => qi h i l⟩
  have b : ∀ l, Fn A z fun e => (ice O z S).bend e l j := fun l => by
    have : (fun e => (ice O z S).bend e l j) = fz O z fun u => S.bend u l j := funext fun e => H.ibend oJ hA hK M e l j
    rw [this]; exact ⟨fun _ _ => (fz_cont H.ne (H.bend l j)).continuousAt, H.gb M l j⟩
  show Fn A z fun e => ∑ l, (ice O z S).q e i l * (ice O z S).bend e l j
  exact Fn.fin fun l => (q i l).mul (b l)
lemma Half.sgam (j : Fin k) : Continuous fun x : Fin 3 → ℝ => (ice O z S).gam j (Fin.cons z x) := by
  have a := (H.gam j).val_slice H.ne
  refine a.congr fun x => ?_
  exact val_eq H.ne (e := Fin.cons z x) rfl (H.lgam M j rfl)
omit M in
lemma Half.cv (j : Fin k) (e : Event) : ContinuousAt (spot ((ice O z S).F.v j)) e := by
  have a : ∀ i, Has O z fun u => S.F.v j u i := fun i => .of fun e he => (PiLp.continuous_apply 2 _ i).continuousAt.comp (H.v j e he)
  have c : Continuous ((ice O z S).F.v j) := (PiLp.continuous_toLp 2 fun _ : Fin 3 => ℝ).comp (continuous_pi fun i => (fz_cont H.ne (a i)).add (((continuous_apply (0 : Fin 4)).sub continuous_const).mul (fz_cont H.ne (H.dv j i 0))))
  have : spot ((ice O z S).F.v j) = fun e => e + emb ((ice O z S).F.v j e) := funext fun e => spot_emb _ _
  rw [this]; exact (continuous_id.add (emb.continuous.comp c)).continuousAt
/-! ### sums over the slices near the moment -/
omit M H in
/-- a sum over the slices goes to that of the values -/
lemma Half.sum (H : Half w J O z S) {G G0 : Event → ℝ} (f : ∀ s ∈ J, Fn A s G) (l : ∀ e : Event, e 0 = z → Tendsto G (At O e) (𝓝 (G0 e))) : Tendsto (fun s => Sum A s G) (𝓝[O] z) (𝓝 (Sum A z G0)) :=
  sum_lim (H.ev fun s hs => (f s hs).c) l
lemma Half.lbulk : Tendsto (fun s => bulk A s S) (𝓝[O] z) (𝓝 (bulk A z (ice O z S))) := H.sum (fun _ hs => (LCC19.troot M hs).fn) fun _ he => H.lroot he
include oJ hA hK in
lemma Half.pbulk : 0 < bulk A z (ice O z S) := by
  have g : Glued A (ice O z S).h := fun e m => by funext a b; exact H.gh M a b e m
  exact Sum_pos hA (fun e he => (LCC10.cd_root (fun i j => (H.th oJ hA hK M i j).c1 e he) (LCC10.real_det (H.r3 he))).continuousAt) (g.map fun h => √(Matrix.of h).det) fun e he => Real.sqrt_pos.2 (LCC10.real_det (H.r3 he))
omit M in
/-- a number of the slices, read at any event of them -/
lemma Half.read {c : ℝ → ℝ} {c0 : ℝ} {f : Event → ℝ} {y : ℝ} {e : Event} (he : e 0 = z) (hf : Tendsto f (At O e) (𝓝 y)) (hc : Tendsto c (𝓝[O] z) (𝓝 c0)) (q : ∀ u : Event, u 0 ∈ J → f u = c (u 0)) : y = c0 := by
  have nb : (At O e).NeBot := At_ne (by rw [he]; exact H.ne)
  have t : Tendsto (fun u : Event => c (u 0)) (At O e) (𝓝 c0) := hc.comp (by have := At_time (O := O) (e := e); rwa [he] at this)
  have nr := At_ev (e := e) (p := fun s => s ∈ J) (by rw [he]; exact H.near)
  exact tendsto_nhds_unique hf (t.congr' (nr.mono fun u hu => (q u hu).symm))
include oJ hA hK in
lemma Half.inu {e : Event} (he : e 0 = z) : (ice O z S).F.nu e = calm K A z (ice O z S) := by
  refine H.read he (H.lnu he) (c := fun s => calm K A s S) ?_ fun u hu => LCC19.nu_num oJ hA hK M hu rfl
  exact tendsto_const_nhds.div (H.lbulk M) (H.pbulk oJ hA hK M).ne'
include oJ hA hK in
lemma Half.imu {e : Event} (he : e 0 = z) : (ice O z S).F.mu e = charge K A z (ice O z S) := by
  refine H.read he (H.lmu he) (c := fun s => charge K A s S) ?_ fun u hu => LCC19.mu_num oJ hA hK M hu rfl
  exact tendsto_const_nhds.div (H.lbulk M) (H.pbulk oJ hA hK M).ne'
include oJ hA hK in
lemma Half.igrow {e : Event} (he : e 0 = z) : (ice O z S).grow e = (ice O z S).grow (Fin.cons z 0) :=
  H.read he (H.lgrow oJ hA hK M he) (c := fun s => S.grow (Fin.cons s 0)) ((H.lgrow oJ hA hK M (e := Fin.cons z 0) rfl).comp (cons_at O z 0)) fun _ hu => LCC19.grow_num oJ hA hK M hu rfl
include oJ hA hK in
lemma Half.ikp {e : Event} (he : e 0 = z) : (ice O z S).kp e = (ice O z S).kp (Fin.cons z 0) :=
  H.read he (H.lkp he) (c := fun s => S.kp (Fin.cons s 0)) ((H.lkp (e := Fin.cons z 0) rfl).comp (cons_at O z 0)) fun _ hu => LCC19.kp_num oJ hA hK M hu rfl
end half
end LCC20
