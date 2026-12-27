import LCC13_Calm
import LCC19_Statement
import LCC19_Grow
import LCC19_p13A2
import LCC19_p13A5
import LCC19_p13Two6
/-! For the wider class of motions: what LCC13_Calm proves of a motion, changed in 4 places where the wider class asks for it. Matter's momentum and energy, and how they change with shape and speed; and that two motions in one state change alike, IF their growth (`sig`, the helper's part of the bending) is the same too. LCC13's G2, which has no such condition, is not proved here. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC19
open LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near)
open LCC9 (Glued cube slab door)
open LCC10 hiding Same Bump th
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S S' : Story k} {t : ℝ}
section one
variable (oJ : IsOpen J) (M : Motion w K J A S) {e : Event} (he : e 0 ∈ J)
include M he
/-- the bending, lowered -/
lemma bend_mb (i j : Fin 3) : S.bend e i j = ∑ l, S.h e i l * S.mb e l j := (low_up (M.h.2 e he) (fun m => S.bend e m j) i).symm
/-- 1/gamma is own time over the clock's -/
lemma inv_gam (j : Fin k) : 0 < 1 / S.gam j e ∧ (1 / S.gam j e) * (1 / S.gam j e) = 1 - bil (S.h (spot (S.F.v j) e)) (S.speed j e) (S.speed j e) := by
  have g := gam_one M he j
  refine ⟨by positivity, ?_⟩
  rw [gam_is M he j, one_div_one_div]; exact Real.mul_self_sqrt (slow_is M he j).le
/-- momentum over gamma is speed, lowered -/
lemma mom_low (j : Fin k) (i : Fin 3) : S.mom j e i * (1 / S.gam j e) = ∑ l, S.h (spot (S.F.v j) e) i l * S.speed j e l := by
  have n : 0 < S.N (spot (S.F.v j) e) := M.N.2 _ he
  have o := own_pos M he j
  unfold Story.mom Story.gam
  simp only [dash_speed n.ne']
  rw [show ∑ l, S.h (spot (S.F.v j) e) i l * (S.N (spot (S.F.v j) e) * S.speed j e l) = S.N (spot (S.F.v j) e) * ∑ l, S.h (spot (S.F.v j) e) i l * S.speed j e l by rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun l _ => by ring]
  field_simp
lemma speed_c1 (j : Fin k) (i : Fin 3) : ContDiffAt ℝ 1 (fun z => S.speed j z i) e := by
  have n : 0 < S.N (spot (S.F.v j) e) := M.N.2 _ he
  exact (M.vd he j i).div (ContDiffAt.comp (g := S.N) (f := spot (S.F.v j)) e (M.n1 (e := spot (S.F.v j) e) he) (spot_c1 M he j)) n.ne'
lemma hspot (j : Fin k) (a b : Fin 3) : HasD 0 (fun z => S.h (spot (S.F.v j) z) a b) (∑ c : Fin 4, D 0 (fun z => spot (S.F.v j) z c) e * D c (fun z => S.h z a b) (spot (S.F.v j) e)) e :=
  D_spot ((spot_c1 M he j).differentiableAt (by simp)) ((M.h2 (e := spot (S.F.v j) e) he a b).differentiableAt (by simp)) 0
lemma dspot (j : Fin k) (i : Fin 3) : D 0 (fun z => spot (S.F.v j) z i.succ) e = D 0 (fun z : Event => z i.succ) e + D 0 (fun z => S.F.v j z i) e :=
  (HasD.add ⟨differentiableAt_apply _ _, rfl⟩ (HasD.of1 (M.v1 he j i))).v
lemma gi_d (j : Fin k) : HasD 0 (fun z => 1 / S.gam j z) (D 0 (fun z => 1 / S.gam j z) e) e := by
  have g := gam_one M he j
  have c : ContDiffAt ℝ 1 (fun z => 1 / S.gam j z) e := contDiffAt_const.div (gam_c1 M he j) (by linarith)
  exact HasD.of1 c
include oJ
/-- how momentum and gamma change with shape and speed -/
lemma mom_rate (j : Fin k) (i : Fin 3) : D 0 (fun z => S.mom j z i) e * (1 / S.gam j e) + S.mom j e i * D 0 (fun z => 1 / S.gam j z) e
    = ∑ l, (D 0 (fun z => S.h (spot (S.F.v j) z) i l) e * S.speed j e l + S.h (spot (S.F.v j) e) i l * D 0 (fun z => S.speed j z l) e) := by
  have g := gam_one M he j
  have a := HasD.mul' (HasD.of1 (c := 0) (mom_c1 M he j i)) (gi_d M he j)
  have b := HasD.sum (Finset.univ : Finset (Fin 3)) fun l => HasD.mul' (hspot M he j i l) (HasD.of1 (c := 0) (speed_c1 M he j l))
  rw [← a.v, D_near (F := fun z => ∑ l, S.h (spot (S.F.v j) z) i l * S.speed j z l) (by
    filter_upwards [(oJ.preimage (continuous_apply (0 : Fin 4))).mem_nhds he] with z hz using mom_low M hz j i), b.v]
  exact Finset.sum_congr rfl fun l _ => by rw [(hspot M he j i l).v]
lemma inv_gam_rate (j : Fin k) : 2 * (1 / S.gam j e) * D 0 (fun z => 1 / S.gam j z) e
    = -(bil (fun a b => D 0 (fun z => S.h (spot (S.F.v j) z) a b) e) (S.speed j e) (S.speed j e) + 2 * bil (S.h (spot (S.F.v j) e)) (S.speed j e) fun i => D 0 (fun z => S.speed j z i) e) := by
  have g := gam_one M he j
  have x := gi_d M he j
  have a := HasD.mul' x x
  have b := (HasD.const (c := 0) (e := e) 1).sub (HasD.sum (Finset.univ : Finset (Fin 3)) fun i => HasD.sum (Finset.univ : Finset (Fin 3)) fun l =>
    HasD.mul' (HasD.mul' (hspot M he j i l) (HasD.of1 (c := 0) (speed_c1 M he j i))) (HasD.of1 (c := 0) (speed_c1 M he j l)))
  have n := D_near (F := fun z => 1 - ∑ i, ∑ l, S.h (spot (S.F.v j) z) i l * S.speed j z i * S.speed j z l) (F' := fun z => 1 / S.gam j z * (1 / S.gam j z)) (e := e) (by
    filter_upwards [(oJ.preimage (continuous_apply (0 : Fin 4))).mem_nhds he] with z hz using (inv_gam M hz j).2) 0
  rw [a.v, b.v] at n
  have c := bil_comm (M.symm (e := spot (S.F.v j) e) he) (S.speed j e) fun i => D 0 (fun z => S.speed j z i) e
  simp only [← fun a b => (hspot M he j a b).v] at n
  have n' : D 0 (fun z => 1 / S.gam j z) e * (1 / S.gam j e) + 1 / S.gam j e * D 0 (fun z => 1 / S.gam j z) e = -(bil (fun a b => D 0 (fun z => S.h (spot (S.F.v j) z) a b) e) (S.speed j e) (S.speed j e)
      + bil (S.h (spot (S.F.v j) e)) (fun i => D 0 (fun z => S.speed j z i) e) (S.speed j e) + bil (S.h (spot (S.F.v j) e)) (S.speed j e) fun i => D 0 (fun z => S.speed j z i) e) := by
    rw [n]; simp only [bil, Fin.sum_univ_three]; ring
  rw [← c] at n'; linarith
end one
section two
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (M' : Motion w K J A S') (ht : t ∈ J) (s : Same t S S') (T : Told w t S S')
include oJ hA hK M M' ht s T
theorem moves (z : ∀ e, e 0 = t → S'.sig e = S.sig e) : Moves K t S S' := by
  have inJ : ∀ {e : Event}, e 0 = t → e 0 ∈ J := fun h => by rwa [h]
  have shape : ∀ e, e 0 = t → ∀ i j, D 0 (fun z => S'.h z i j) e = D 0 (fun z => S.h z i j) e := fun e he i j => by
    have := shape_change M M' ht s T he i j
    rw [z e he, sub_self, mul_zero, zero_mul] at this; exact sub_eq_zero.1 this
  have spots : ∀ j e, e 0 = t → ∀ i, D 0 (fun z => S'.F.v j z i) e = D 0 (fun z => S.F.v j z i) e := fun j e he i => by
    have a := dash_speed (S := S) (j := j) (e := e) (M.N.2 (spot (S.F.v j) e) (inJ he)).ne' i
    have a' := dash_speed (S := S') (j := j) (e := e) (M'.N.2 (spot (S'.F.v j) e) (inJ he)).ne' i
    rw [s_spot s j he, T.clock (spot (S.F.v j) e) he, s.speed j e he, ← a] at a'
    exact a'
  refine ⟨fun e he => ?_, shape, fun e he i j => ?_, spots, fun j e he m0 i => ?_⟩
  · have a := z e he
    unfold Story.sig at a; rw [s_root s he] at a
    exact (div_left_inj' (root_pos M (inJ he)).ne').1 a
  · have mb : ∀ l, D 0 (fun z => S'.mb z l j) e = D 0 (fun z => S.mb z l j) e := fun l => by
      have := bend_change oJ hA hK M M' ht s T he l j
      rw [z e he, sub_self, zero_mul] at this; exact sub_eq_zero.1 this
    have r : ∀ {S : Story k}, Motion w K J A S → D 0 (fun z => S.bend z i j) e = ∑ l, (D 0 (fun z => S.h z i l) e * S.mb e l j + S.h e i l * D 0 (fun z => S.mb z l j) e) := fun {S} M => by
      rw [← (HasD.sum (Finset.univ : Finset (Fin 3)) fun l => HasD.mul' (HasD.of1 (c := 0) ((M.h2 (inJ he) i l).of_le (by norm_num))) (HasD.of1 (c := 0) (mb_c1 M (inJ he) oJ hA hK l j))).v]
      refine D_near ?_ 0
      filter_upwards [(oJ.preimage (continuous_apply (0 : Fin 4))).mem_nhds (inJ he)] with z hz using bend_mb M hz i j
    rw [r M, r M']; exact Finset.sum_congr rfl fun l _ => by rw [shape e he, mb, s.shape e he, s_mb s he]
  · have hJ := inJ he
    have H1 : ∀ a b, D 0 (fun z => S'.h (spot (S'.F.v j) z) a b) e = D 0 (fun z => S.h (spot (S.F.v j) z) a b) e := fun a b => by
      rw [(hspot M hJ j a b).v, (hspot M' hJ j a b).v, s_spot s j he]
      refine Finset.sum_congr rfl fun c _ => ?_
      refine Fin.cases ?_ (fun l => ?_) c
      · rw [shape (spot (S.F.v j) e) he]; rfl
      · rw [dspot M hJ, dspot M' hJ, spots j e he, D_slice (fun e he => (th M' ht a b).d he) (fun e he => (th M ht a b).d he) (fun e he => by rw [s.shape e he]) l (show spot (S.F.v j) e 0 = t from he)]
    have g := s_gam s M M' ht j he
    have x := inv_gam M hJ j
    have hm : ∀ i, S'.mom j e i = S.mom j e i := fun i => by
      have a := mom_low M hJ j i; have a' := mom_low M' hJ j i
      rw [g, s_spot s j he, s.shape (spot (S.F.v j) e) he, s.speed j e he, ← a] at a'
      exact mul_right_cancel₀ x.1.ne' a'
    have m1 : ∀ i, D 0 (fun z => S'.mom j z i) e = D 0 (fun z => S.mom j z i) e := fun i =>
      sub_eq_zero.1 ((mul_eq_zero.1 (mom_change oJ hA hK M M' ht s T he j i)).resolve_left m0)
    have d := mom_rate oJ M hJ j; have d' := mom_rate oJ M' hJ j
    have q := inv_gam_rate oJ M hJ j; have q' := inv_gam_rate oJ M' hJ j
    simp only [H1, g, hm, m1, s_spot s j he, s.shape (spot (S.F.v j) e) he, s.speed j e he] at d' q'
    exact congrFun (speed_alg (M.h.2 (spot (S.F.v j) e) hJ) x.1 (mom_low M hJ j) d d' q q') i
end two
end LCC19
