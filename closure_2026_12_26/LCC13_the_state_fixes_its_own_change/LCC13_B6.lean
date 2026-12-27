import LCC13_B5
/-! How fast the slice's own curvature by first slopes, and what the clock's slope meets, part: the twins. -/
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
/-- the slopes of tau, index up -/
noncomputable def V (S S' : Story k) (t : ℝ) (e : Event) (k : Fin 3) : ℝ := ∑ l, S.q e k l * D l.succ (tau S S' t) e
include P he
lemma tga (k i j : Fin 3) : Tw e (fun z => ga (S'.q z) (sD S'.h z) k i j) (fun z => ga (S.q z) (sD S.h z) k i j) (ga (S.q e) (sD S.h e) k i j) (cg (S.h e) (fun i => D i.succ (tau S S' t) e) (V S S' t e) k i j) := by
  have s := (Tw.sum (s := Finset.univ) fun l _ => (P.tq he k l).mul (((P.tsD he i l j).add (P.tsD he j l i)).sub (P.tsD he l i j))).con (1 / 2)
  unfold ga
  refine s.val rfl ?_
  exact (alg_ga (T := fun i => D i.succ (tau S S' t) e) (V := V S S' t e) (P.qh (P.mem he)) (P.M.symm (P.mem he)) (fun k => rfl) (sD S.h e) (tau S S' t e) k i j)
lemma hV (k : Fin 3) : ∑ l, S.h e k l * V S S' t e l = D k.succ (tau S S' t) e := by
  have hq : ∀ l m, ∑ j, S.h e l j * S.q e j m = if l = m then 1 else 0 := fun l m => by
    have := congrFun (congrFun (qi_inv (P.M.det (P.mem he))) l) m; rwa [Matrix.mul_apply, Matrix.one_apply] at this
  unfold V; simp only [Finset.mul_sum]; rw [Finset.sum_comm]
  simp only [← mul_assoc, ← Finset.sum_mul, hq]; simp
lemma tFl (k : Fin 3) : Tw e (fun z => Fl (S'.q z) (sD S'.h z) k) (fun z => Fl (S.q z) (sD S.h z) k) (Fl (S.q e) (sD S.h e) k) (-2 * tau S S' t e * Fl (S.q e) (sD S.h e) k - 4 * V S S' t e k) := by
  have g := P.tga he
  have s := (Tw.sum (s := Finset.univ) fun i _ => Tw.sum (s := Finset.univ) fun j _ => (P.tq he i j).mul (g k i j)).sub (Tw.sum (s := Finset.univ) fun j _ => (P.tq he k j).mul (Tw.sum (s := Finset.univ) fun l _ => g l j l))
  refine (s.congr (.of_forall fun z => rfl) (.of_forall fun z => rfl)).val rfl ?_
  exact (alg_Fl (T := fun i => D i.succ (tau S S' t) e) (V := V S S' t e) (P.qh (P.mem he)) (P.qs (P.mem he)) (P.M.symm (P.mem he)) (fun k => rfl) (P.hV he) (tau S S' t e) k)
omit he in
lemma sDs {z : Event} (hz : z 0 ∈ J) (m : Fin 4) (i j : Fin 3) : sD S.h z m i j = sD S.h z m j i :=
  D_near (by filter_upwards [(LCC3.slab P.oJ).mem_nhds hz] with x hx using P.M.symm hx i j) m
omit he in
lemma gas {z : Event} (hz : z 0 ∈ J) (k i j : Fin 3) : ga (S.q z) (sD S.h z) k i j = ga (S.q z) (sD S.h z) k j i := by
  unfold ga; congr 1; refine Finset.sum_congr rfl fun l _ => ?_; rw [P.sDs hz l.succ i j]; ring
lemma tL3 : Tw e (fun z => L3 (S'.q z) (sD S'.h z)) (fun z => L3 (S.q z) (sD S.h z)) (L3 (S.q e) (sD S.h e)) (-2 * tau S S' t e * L3 (S.q e) (sD S.h e) - ∑ k : Fin 3, D k.succ (tau S S' t) e * Fl (S.q e) (sD S.h e) k) := by
  have g := P.tga he
  have s := Tw.sum (s := Finset.univ) fun i _ => Tw.sum (s := Finset.univ) fun j _ => Tw.sum (s := Finset.univ) fun k _ => Tw.sum (s := Finset.univ) fun l _ => (P.tq he i j).mul (((g k i l).mul (g l j k)).sub ((g k i j).mul (g l k l)))
  refine (s.congr (.of_forall fun z => rfl) (.of_forall fun z => rfl)).val rfl ?_
  exact (alg_L3 (T := fun i => D i.succ (tau S S' t) e) (V := V S S' t e) (P.qh (P.mem he)) (P.qs (P.mem he)) (P.M.symm (P.mem he)) (P.gas (P.mem he)) (fun k => rfl) (P.hV he) (tau S S' t e))
end Pr
end LCC13.Lim
