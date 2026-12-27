import LCC13_B7
/-! The limits of E1, E2, C2 and C3 at one event. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13.Lim
set_option linter.unusedVariables false
open LCC1 LCC2 LCC3
open LCC4 (D_near emb along_emb spot_emb emb_norm)
open LCC9 (Glued cube cube_compact door)
open LCC10 hiding Same Bump
open LCC11 (hold hold_self hold_cd hold_s hold_0)
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S S' : Story k} {t : ℝ} {e : Event}
namespace Pr
variable (P : Pr w K J A t S S') (he : e 0 = t)
include P he
lemma o1 : Ord 2 e (fun e => S'.root e * (du S S' (lam S S' t) e / lam S S' t e * L3 (S'.q e) (sD S'.h e) - ∑ i : Fin 3, D i.succ (fun z => du S S' (lam S S' t) z / lam S S' t z) e * Fl (S'.q e) (sD S'.h e) i)
    - S.root e * (du S S' (lam S S' t) e * L3 (S.q e) (sD S.h e) - ∑ i : Fin 3, D i.succ (du S S' (lam S S' t)) e * Fl (S.q e) (sD S.h e) i)) (e1v S S' t e) := by
  have a := (P.odu he).mul (((P.tr he).mul (P.tL3 he)).div (P.tlam he) one_ne_zero).r
  have b := Ord.sum (s := Finset.univ) fun i _ => (P.oddu he i).mul (((P.tr he).mul (P.tFl he i)).div (P.tlam he) one_ne_zero).r
  have c := (P.odu he).mul (Ord.sum (s := Finset.univ) fun i _ => (P.tdlam he i).r.mul (((P.tr he).mul (P.tFl he i)).div ((P.tlam he).mul (P.tlam he)) (by norm_num)).l')
  refine (((a.sub b).add c).congr ?_).val ?_
  · filter_upwards [P.good he] with z hz
    have l0 := hz.2
    have q := fun i : Fin 3 => D_div ((P.du_c1 hz.1).differentiableAt (by simp)) (P.dl z) l0 i.succ
    simp only [q, Fin.sum_univ_three]; field_simp; ring
  · unfold e1v; simp only [Fin.sum_univ_three]; ring
lemma o2 : Ord 2 e (fun e => du S S' (lam S S' t) e * (S'.root e / lam S S' t e * (S'.kk e - S'.grow e ^ 2 + 2 * w.Lam) - S.root e * (S.kk e - S.grow e ^ 2 + 2 * w.Lam))) (e2v w S S' t e) := by
  have g := P.tgrow he
  have a := (P.odu he).mul (((P.tr he).div (P.tlam he) one_ne_zero).mul (((P.tkk he).sub (g.mul g)).add (tw_const (2 * w.Lam) e))).r
  refine (a.eq fun z => ?_).val ?_
  · simp only [div_one, pow_two]
  · unfold e2v; ring
lemma o3 : Ord 2 e (fun e => S'.root e * S'.N e * dh S S' (lam S S' t) e * (S'.kk e - w.Lam) - S.root e * S.N e * dg S S' (lam S S' t) e * (S.kk e - w.Lam)) (c3v w S S' t e) := by
  have x := ((P.tr he).mul (P.tN he)).mul ((P.tkk he).sub (tw_const w.Lam e))
  have a := x.r.mul (P.odh he)
  have b := x.l.mul ((P.odg he).mul (P.odh he) (l := 2))
  refine ((a.sub b).congr ?_).val ?_
  · filter_upwards [P.good he] with z hz; rw [← P.gh hz.1 hz.2]; ring
  · unfold c3v phi al; ring
lemma o4 : Ord 2 e (fun e => S'.root e * (∑ i : Fin 3, ∑ j : Fin 3, S'.q e i j * D i.succ S'.N e * D j.succ (dh S S' (lam S S' t)) e) - S.root e * ∑ i : Fin 3, ∑ j : Fin 3, S.q e i j * D i.succ S.N e * D j.succ (dg S S' (lam S S' t)) e) (c2v S S' t e) := by
  have x := fun i j => ((P.tr he).mul (P.tq he i j)).mul (P.tdN he i)
  have a := fun i j => (x i j).r.mul (P.oddh he j)
  have b := fun i j => (x i j).l.mul (((P.oddg he j).mul (P.odh he) (l := 2)).add ((P.odg he).mul (P.oddh he j) (l := 2)))
  refine ((Ord.sum (s := Finset.univ) fun i _ => Ord.sum (s := Finset.univ) fun j _ => (a i j).sub (b i j)).congr ?_).val ?_
  · filter_upwards [P.good he] with z hz; simp only [← P.dgh hz.1 hz.2, Finset.mul_sum, ← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring
  · unfold c2v V all; simp only [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring
end Pr
end LCC13.Lim
