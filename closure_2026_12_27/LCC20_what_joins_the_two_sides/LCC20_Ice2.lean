import LCC20_Ice1
import LCC20_Matter
import LCC20_LeafA
/-! THE STORY OF ONE SIDE, HELD FAST. From the values that a world comes to at the moment z along the times O a story is made: clock's rate, push and even numbers stay as they are there, the lengths go on with the rate that k_ij asks for, the places with the speeds. On its slice z stands what the world comes to. It is no motion; it is a way to speak of these values. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC20
open LCC1 LCC2 LCC3 LCC13
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (Glued cube)
open LCC10 (Shape Real3 mix qi up sD hof hmul)

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J O : Set ℝ} {A z : ℝ} {S : Story k}

/-- the story of one side, held fast -/
noncomputable def ice (O : Set ℝ) (z : ℝ) (S : Story k) : Story k where
  N := fz O z S.N
  h := fun e i j => fz O z (fun u => S.h u i j) e + (e 0 - z) * (2 * fz O z S.N e * fz O z (fun u => S.bend u i j) e)
  l := fun _ => 0
  F := { g := fun e => mix (fz O z S.N e) 0 fun i j => fz O z (fun u => S.h u i j) e + (e 0 - z) * (2 * fz O z S.N e * fz O z (fun u => S.bend u i j) e)
         y := fz O z S.F.y
         nu := fz O z S.F.nu
         kap := fz O z S.F.kap
         mu := fz O z S.F.mu
         P := fun e => WithLp.toLp 2 fun i => fz O z (fun u => S.F.P u i) e
         Q := fun _ => 0
         Z := fun _ => 0
         Xi := fun _ => 0
         v := fun j e => WithLp.toLp 2 fun i => fz O z (fun u => S.F.v j u i) e + (e 0 - z) * fz O z (D 0 fun u => S.F.v j u i) e }

section half
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : LCC19.Motion w K J A S) (H : Half w J O z S)

lemma line0 {a b : ℝ} {e : Event} (he : e 0 = z) : a + (e 0 - z) * b = a := by rw [he]; ring
/-! ### on the slice stands what the world comes to -/
section vals
include H
lemma Half.lN {e : Event} (he : e 0 = z) : Tendsto S.N (At O e) (𝓝 ((ice O z S).N e)) := fz_at H.ne H.Nh he
lemma Half.lh (i j : Fin 3) {e : Event} (he : e 0 = z) : Tendsto (fun u => S.h u i j) (At O e) (𝓝 ((ice O z S).h e i j)) := by
  show Tendsto _ _ (𝓝 (_ + (e 0 - z) * _)); rw [line0 he]; exact fz_at H.ne (H.hij i j) he
lemma Half.lh' {e : Event} (he : e 0 = z) : Tendsto S.h (At O e) (𝓝 ((ice O z S).h e)) := tendsto_pi_nhds.2 fun i => tendsto_pi_nhds.2 fun j => H.lh i j he
lemma Half.pN {e : Event} (he : e 0 = z) : 0 < (ice O z S).N e := by
  have nb : (At O e).NeBot := At_ne (by rw [he]; exact H.ne)
  obtain ⟨a, a0, ha⟩ := H.N e he; rw [tendsto_nhds_unique (H.lN he) ha]; exact a0
/-- above zero on all slices: it is carried on -/
lemma Half.pN' (e : Event) : 0 < (ice O z S).N e := H.pN (e := tl z e) rfl
lemma Half.r3 {e : Event} (he : e 0 = z) : Real3 ((ice O z S).h e) := by
  have nb : (At O e).NeBot := At_ne (by rw [he]; exact H.ne)
  obtain ⟨a, a0, ha⟩ := H.h e he; rw [tendsto_nhds_unique (H.lh' he) ha]; exact a0
lemma Half.lroot {e : Event} (he : e 0 = z) : Tendsto S.root (At O e) (𝓝 ((ice O z S).root e)) := by
  have c : Continuous fun h : Shape => √(Matrix.of h).det := by
    refine Real.continuous_sqrt.comp ?_
    have : Continuous fun h : Shape => (Matrix.of h : Matrix (Fin 3) (Fin 3) ℝ) := continuous_id
    exact this.matrix_det
  exact (c.tendsto _).comp (H.lh' he)
lemma Half.lq (i j : Fin 3) {e : Event} (he : e 0 = z) : Tendsto (fun u => S.q u i j) (At O e) (𝓝 ((ice O z S).q e i j)) := by
  have c : ContinuousAt (fun h : Shape => qi h i j) ((ice O z S).h e) := (LCC10.cd_qi (n := 1) (h := fun h : Shape => h) (fun i j => by fun_prop) (LCC10.real_det (H.r3 he)) i j).continuousAt
  exact c.tendsto.comp (H.lh' he)
lemma Half.lnu {e : Event} (he : e 0 = z) : Tendsto S.F.nu (At O e) (𝓝 ((ice O z S).F.nu e)) := fz_at H.ne H.nu he
lemma Half.lkap {e : Event} (he : e 0 = z) : Tendsto S.F.kap (At O e) (𝓝 ((ice O z S).F.kap e)) := fz_at H.ne H.kap he
lemma Half.lmu {e : Event} (he : e 0 = z) : Tendsto S.F.mu (At O e) (𝓝 ((ice O z S).F.mu e)) := fz_at H.ne H.mu he
lemma Half.ly {e : Event} (he : e 0 = z) : Tendsto S.F.y (At O e) (𝓝 ((ice O z S).F.y e)) := fz_at H.ne H.y.1 he
lemma Half.lkp {e : Event} (he : e 0 = z) : Tendsto S.kp (At O e) (𝓝 ((ice O z S).kp e)) := (H.lN he).mul (H.lkap he)
lemma Half.lY {e : Event} (he : e 0 = z) : Tendsto S.Y (At O e) (𝓝 ((ice O z S).Y e)) := (H.lN he).mul (H.ly he)
lemma Half.hP (i : Fin 3) : Has O z fun u => S.F.P u i := H.P.map (PiLp.continuous_apply 2 _ i)
lemma Half.lP (i : Fin 3) {e : Event} (he : e 0 = z) : Tendsto (fun u => S.F.P u i) (At O e) (𝓝 ((ice O z S).F.P e i)) := fz_at H.ne (H.hP i) he
lemma Half.lbend' (i j : Fin 3) {e : Event} (he : e 0 = z) : Tendsto (fun u => S.bend u i j) (At O e) (𝓝 (fz O z (fun u => S.bend u i j) e)) := fz_at H.ne (H.bend i j) he
lemma Half.lp {e : Event} (he : e 0 = z) : Tendsto S.p (At O e) (𝓝 ((ice O z S).p e)) := by
  have c : Tendsto (fun u => LCC13.sq (S.h u) (S.F.P u)) (At O e) (𝓝 (LCC13.sq ((ice O z S).h e) ((ice O z S).F.P e))) := by
    unfold LCC13.sq
    exact tendsto_finsetSum _ fun i _ => tendsto_finsetSum _ fun j _ => ((H.lh i j he).mul (H.lP i he)).mul (H.lP j he)
  exact Tendsto.sqrt c
lemma Half.lthr {e : Event} (he : e 0 = z) : ContDiffAt ℝ 1 w.thr ((ice O z S).F.mu e) := H.thr e he _ (H.lmu he)
omit H in
/-- the push's law, where threshold and flux come to values -/
lemma law_lim {l : Filter Event} {m p : Event → ℝ} {m0 p0 : ℝ} (hm : Tendsto m l (𝓝 m0)) (hp : Tendsto p l (𝓝 p0)) (T : ContDiffAt ℝ 1 w.thr m0) :
    Tendsto (fun u => Wr w.c (w.thr (m u)) (p u)) l (𝓝 (Wr w.c (w.thr m0) p0)) ∧ Tendsto (fun u => (w.par (m u)).slope (p u)) l (𝓝 ((w.par m0).slope p0)) := by
  have tm := T.continuousAt.tendsto.comp hm
  refine ⟨?_, ?_⟩
  · have c := (Wr_c1 w.c (w.pos m0) p0).continuousAt.tendsto.comp (tm.prodMk_nhds hp); exact c
  · have a : Tendsto (fun u => (w.par (m u)).slope (p u) - (w.par m0).slope (p u)) l (𝓝 0) := by
      refine squeeze_zero_norm (a := fun u => w.c.a0 / w.c.eps * |w.thr (m u) - w.thr m0|) (fun u => slope_thr w _ _ _) ?_
      have d := ((tm.sub_const (w.thr m0)).abs).const_mul (w.c.a0 / w.c.eps)
      rw [sub_self, abs_zero, mul_zero] at d; exact d
    have b := ((w.par m0).slope_cont.tendsto p0).comp hp
    have c := a.add b
    rw [zero_add] at c
    refine c.congr fun u => ?_
    exact sub_add_cancel _ _
lemma Half.lW {e : Event} (he : e 0 = z) : Tendsto (S.W w) (At O e) (𝓝 ((ice O z S).W w e)) := (law_lim (H.lmu he) (H.lp he) (H.lthr he)).1
lemma Half.lpull {e : Event} (he : e 0 = z) : Tendsto (S.pull w) (At O e) (𝓝 ((ice O z S).pull w e)) := (law_lim (H.lmu he) (H.lp he) (H.lthr he)).2
lemma Half.lH {e : Event} (he : e 0 = z) : Tendsto (S.H w) (At O e) (𝓝 ((ice O z S).H w e)) := ((H.lpull he).mul (H.lp he)).sub (H.lW he)
/-- places and speeds -/
lemma Half.iv (j : Fin k) {e : Event} (he : e 0 = z) : (ice O z S).F.v j e = S.F.v j e := by
  have nb : (At O e).NeBot := At_ne (by rw [he]; exact H.ne)
  ext i
  show fz O z (fun u => S.F.v j u i) e + (e 0 - z) * _ = _
  rw [line0 he]
  have c : ContinuousAt (fun u => S.F.v j u i) e := (PiLp.continuous_apply 2 _ i).continuousAt.comp (H.v j e he)
  have h : Has O z fun u => S.F.v j u i := .of fun e he => (PiLp.continuous_apply 2 _ i).continuousAt.comp (H.v j e he)
  exact tendsto_nhds_unique (fz_at H.ne h he) (c.tendsto.mono_left At_le)
lemma Half.ispot (j : Fin k) {e : Event} (he : e 0 = z) : spot ((ice O z S).F.v j) e = spot (S.F.v j) e := by unfold spot; rw [H.iv j he]
/-- what a bit of matter meets where it stands -/
lemma Half.meet (j : Fin k) {f f' : Event → ℝ} (l : ∀ e : Event, e 0 = z → Tendsto f (At O e) (𝓝 (f' e))) {e : Event} (he : e 0 = z) : Tendsto (fun u => f (spot (S.F.v j) u)) (At O e) (𝓝 (f' (spot ((ice O z S).F.v j) e))) := by
  rw [H.ispot j he]; exact (l _ ((spot_time _ e).trans he)).comp (spot_at (H.v j e he))
end vals
end half
end LCC20
