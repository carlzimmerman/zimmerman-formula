import LCC19_ShutF
/-! WHICH FIELDS OF A WORLD OF FLAT SHEETS THAT PASSES THE MOMENTS Z CLOSE UP THERE TOGETHER WITH THEIR SLOPES ALONG THE HEIGHT: lengths, the clock's rate, the wave and its beat, the uneven growth; and what of the rate of the shape is bounded. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19
open LCC1 LCC2 LCC3 LCC13
open LCC9 (Glued)
open LCC10 (Real3 sD)
open LCC15 (pt go_round Rd carry)
open LCC15.Rate (aa)
open LCC18 (Sheets wave side)
open LCC18.Rate (bb)
open LCC18.NearF (rr lb qq zz uf pp ww bend1 pull1)
namespace Shut
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J Z : Set ℝ} {A z : ℝ} {S : Story k}
/-- a world of flat sheets that passes the moments Z, its box, and the times -/
structure Flat (w : Law) (K : Fin k → Kind) (J Z : Set ℝ) (A : ℝ) (S : Story k) : Prop where
  oJ : IsOpen J
  ap : Apart J Z
  hA : 0 < A
  hK : Stuff K A
  P : Passes w K J Z A S
  F : Sheets K J S
namespace Flat
variable (H : Flat w K J Z A S)
include H
lemma U : IsOpen (J \ Z) := open_off H.oJ H.ap
lemma M : Motion w K (J \ Z) A S := H.P.between
lemma F' : Sheets K (J \ Z) S := sheets_mono sdiff_subset H.F
lemma j : Joined w K J Z A S := H.P.toJoined
lemma s_h (i j : Fin 3) : S1 J Z A fun e => S.h e i j where
  o := (ch H.j i j).fine
  d e he := (H.M.h2 he i j).differentiableAt (by norm_num)
  s := ⟨fun e he => (D_c1 (H.M.h2 he i j) 1).continuousAt, (H.P.bent i j 0).1, (ch H.j i j).gl.D 1⟩
lemma s_dh (i j : Fin 3) : S1 J Z A (D 1 fun e => S.h e i j) where
  o := (H.s_h i j).s
  d e he := (D_c1 (H.M.h2 he i j) 1).differentiableAt (by simp)
  s := ⟨fun e he => D_ca (D_c1 (H.M.h2 he i j) 1) 1, (H.P.bent i j 0).2 0, ((ch H.j i j).gl.D 1).D 1⟩
lemma s_N : S1 J Z A S.N where
  o := (cN H.j).fine
  d e he := (H.M.N.1 e he).differentiableAt (by simp)
  s := ⟨fun e he => D_ca (H.M.N.1 e he) 1, H.P.slope 0, (cN H.j).gl.D 1⟩
lemma s_bend (i j : Fin 3) : S1 J Z A fun e => S.bend e i j where
  o := ⟨fun e he => (bend_c1 H.M he H.U H.hA H.hK i j).continuousAt, (H.P.bend i j).1, (glue_bend H.M).map fun b => b i j⟩
  d e he := (bend_c1 H.M he H.U H.hA H.hK i j).differentiableAt (by simp)
  s := ⟨fun e he => D_ca (bend_c1 H.M he H.U H.hA H.hK i j) 1, (H.P.bend i j).2 0, ((glue_bend H.M).map fun b => b i j).D 1⟩
lemma h0 (i : Fin 3) (e : Event) (he : e 0 ∈ J) : S.h e i i ≠ 0 := (hii H.j he i).ne'
lemma s_a : S1 J Z A (aa S) := (H.s_h 0 0).sqrt H.oJ H.ap (ch H.j 0 0) fun _ he => hii H.j he 0
lemma s_b : S1 J Z A (bb S) := by
  have p : ∀ e : Event, e 0 ∈ J → 0 < S.h e 1 1 * S.h e 2 2 := fun e he => mul_pos (hii H.j he 1) (hii H.j he 2)
  have a := ((H.s_h 1 1).mul H.oJ H.ap (H.s_h 2 2)).sqrt H.oJ H.ap ((ch H.j 1 1).mul (ch H.j 2 2)) p
  exact a.sqrt H.oJ H.ap (((ch H.j 1 1).mul (ch H.j 2 2)).sqrt) fun e he => Real.sqrt_pos.2 (p e he)
lemma b0 (e : Event) (he : e 0 ∈ J) : bb S e ≠ 0 := (b_pos H.j he).ne'
lemma r0 (e : Event) (he : e 0 ∈ J) : rr S e ≠ 0 := (r_pos' H.j he).ne'
lemma s_r : S1 J Z A (rr S) := H.s_a.div H.oJ H.ap H.s_b (cb H.j) H.b0
lemma s_lb : S1 J Z A (lb S) := H.s_b.log H.oJ H.ap (cb H.j) H.b0
/-- slopes of the logarithms of the lengths -/
lemma s_dl (i : Fin 3) : S1 J Z A fun e => sD S.h e 1 i i / S.h e i i := (H.s_dh i i).div H.oJ H.ap (H.s_h i i) (ch H.j i i) (H.h0 i)
lemma s_dlb : S1 J Z A (D 1 (lb S)) :=
  (((H.s_dl 1).add H.oJ H.ap (H.s_dl 2)).cmul H.oJ H.ap (1 / 4)).congr H.oJ H.ap (fun e he => ((log_D H.U H.M he 1).1).trans (by ring)) ((clb H.j).gl.D 1)
lemma s_wave : S1 J Z A (wave S) where
  o := (cwave H.j).fine
  d e he := ((log_c2 H.U H.M he).2).differentiableAt (by norm_num)
  s := ((((H.s_dl 1).sub H.oJ H.ap (H.s_dl 2)).cmul H.oJ H.ap (1 / 4)).o).congr H.oJ H.ap (fun e he => ((log_D H.U H.M he 1).2).trans (by ring)) ((cwave H.j).gl.D 1)
lemma s_dwave : S1 J Z A (D 1 (wave S)) :=
  (((H.s_dl 1).sub H.oJ H.ap (H.s_dl 2)).cmul H.oJ H.ap (1 / 4)).congr H.oJ H.ap (fun e he => ((log_D H.U H.M he 1).2).trans (by ring)) ((cwave H.j).gl.D 1)
lemma s_uf : S1 J Z A (uf S) := H.s_dwave.div H.oJ H.ap H.s_r (cr H.j) H.r0
/-- the rates at which lengths grow -/
lemma mb_is {e : Event} (he : e 0 ∈ J \ Z) (i : Fin 3) : S.mb e i i = S.bend e i i / S.h e i i := by
  show ∑ l, S.q e i l * S.bend e l i = _
  rw [q_diag H.M H.F' he, Finset.sum_eq_single i (fun b _ hb => by simp [hb.symm]) (by simp)]
  fin_cases i <;> simp <;> ring
lemma s_mb (i : Fin 3) : S1 J Z A fun e => S.mb e i i :=
  ((H.s_bend i i).div H.oJ H.ap (H.s_h i i) (ch H.j i i) (H.h0 i)).congr H.oJ H.ap (fun e he => H.mb_is he i) ((glue_mb H.M).map fun b => b i i)
lemma s_grow : S1 J Z A S.grow :=
  (((H.s_mb 0).add H.oJ H.ap (H.s_mb 1)).add H.oJ H.ap (H.s_mb 2)).congr H.oJ H.ap (fun e he => Rate.grow_flat H.U H.M H.F' he) (glue_grow H.M)
lemma s_b3 : S1 J Z A fun e => bb S e ^ 3 := H.s_b.pow3 H.oJ H.ap
lemma s_qq : S1 J Z A (qq S) :=
  ((((H.s_mb 0).sub H.oJ H.ap (((H.s_mb 1).add H.oJ H.ap (H.s_mb 2)).cmul H.oJ H.ap (1 / 2))).cmul H.oJ H.ap (1 / 3)).mul H.oJ H.ap H.s_b3).congr H.oJ H.ap (fun e _ => by unfold qq; ring) (NearF.g_q H.M)
lemma s_zz : S1 J Z A (zz S) :=
  ((((H.s_mb 1).sub H.oJ H.ap (H.s_mb 2)).cmul H.oJ H.ap (1 / 2)).mul H.oJ H.ap H.s_b3).congr H.oJ H.ap (fun e _ => by unfold zz; ring) (NearF.g_z H.M)
lemma s_bend1 : S1 J Z A (bend1 S) := (H.s_b.div H.oJ H.ap H.s_r (cr H.j) H.r0).mul H.oJ H.ap H.s_dlb
lemma f_pull1 : Fine J Z A (pull1 w S) := (H.s_r.o.mul H.s_b3.o).mul (((H.s_grow.o.pow 2).div (Cont.const 3) fun _ _ => by norm_num).sub (Cont.const w.Lam).fine)
lemma s_b2 : S1 J Z A fun e => bb S e ^ 2 := H.s_b.pow2 H.oJ H.ap
lemma f_k5 : Fine J Z A (LCC18.Still.k5 S) :=
  ((H.s_N.o.div ((cr H.j).mul (cb H.j)) fun e he => mul_ne_zero (H.r0 e he) (H.b0 e he)).mul H.s_b2.s).div ((cb H.j).pow 2) fun e he => pow_ne_zero 2 (H.b0 e he)
/-- the pull is told without jumps -/
lemma c_pp : Cont J A (pp S) := ((ca H.j).mul ((cb H.j).pow 2)).mul (cP0 H.j)
end Flat
end Shut
end LCC19
