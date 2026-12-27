import LCC13_B3
/-! How fast two motions in one state part: clock, shape, volume, bending. -/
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
lemma up1 {f : Event → ℝ} (h : ContDiffAt ℝ 2 f e) : ContDiffAt ℝ 1 f e := h.of_le (by norm_num)

namespace Pr
variable (P : Pr w K J A t S S') (he : e 0 = t)
include P he
lemma tlam : Tw e (lam S S' t) (fun _ => 1) 1 (tau S S' t e) := by
  refine ⟨(ord0 (P.lam_c1 e).continuousAt).val (lam_at he), ord_const 1 e, ?_⟩
  have := (ord_s e).mul (ord0 (P.tau_c1 e).continuousAt)
  exact (this.eq fun z => by unfold lam; rw [he]; ring).val (one_mul _)
lemma tdlam (i : Fin 3) : Tw e (D i.succ (lam S S' t)) (fun _ => 0) 0 (D i.succ (tau S S' t) e) := by
  have := (ord_s e).mul (ord0 (D_ca (P.tau_c1 e) i.succ))
  have k : Ord 1 e (D i.succ (lam S S' t)) (D i.succ (tau S S' t) e) := (this.eq fun z => by rw [P.dlam z i, he]).val (one_mul _)
  exact ⟨k.down, ord_const 0 e, k.eq fun z => (sub_zero _).symm⟩
lemma tN : Tw e S'.N S.N (S.N e) (D 0 S'.N e - D 0 S.N e) := tw_c1 (up1 (P.M'.n2 (P.mem he))) (up1 (P.M.n2 (P.mem he))) fun z hz => P.eN (hz.trans he)
lemma tdN (i : Fin 3) : Tw e (D i.succ S'.N) (D i.succ S.N) (D i.succ S.N e) (D 0 (D i.succ S'.N) e - D 0 (D i.succ S.N) e) :=
  tw_c1 (D_c1 (P.M'.n2 (P.mem he)) _) (D_c1 (P.M.n2 (P.mem he)) _) fun z hz => P.edN (hz.trans he) i
lemma th (i j : Fin 3) : Tw e (fun z => S'.h z i j) (fun z => S.h z i j) (S.h e i j) (2 * tau S S' t e * S.h e i j) :=
  (tw_c1 (up1 (P.M'.h2 (P.mem he) i j)) (up1 (P.M.h2 (P.mem he) i j)) fun z hz => by rw [P.eh (hz.trans he)]).val rfl
    (by rw [tau_at he]; exact shape_change P.M P.M' P.ht P.s P.T he i j)
lemma tr0 : D 0 S'.root e - D 0 S.root e = 3 * tau S S' t e * S.root e := by
  have r := tw_c1 (up1 (root_c2 P.M' (P.mem he))) (up1 (root_c2 P.M (P.mem he))) fun z hz => P.er (hz.trans he)
  have h := P.th he
  have d := ((((((h 0 0).mul (h 1 1)).mul (h 2 2)).sub (((h 0 0).mul (h 1 2)).mul (h 2 1))).sub (((h 0 1).mul (h 1 0)).mul (h 2 2))).add (((h 0 1).mul (h 1 2)).mul (h 2 0))).add (((h 0 2).mul (h 1 0)).mul (h 2 1)) |>.sub (((h 0 2).mul (h 1 1)).mul (h 2 0))
  have q : ∀ {S : Story k}, Motion w K J A S → ∀ z, z 0 ∈ J → S.root z * S.root z = S.h z 0 0 * S.h z 1 1 * S.h z 2 2 - S.h z 0 0 * S.h z 1 2 * S.h z 2 1 - S.h z 0 1 * S.h z 1 0 * S.h z 2 2 + S.h z 0 1 * S.h z 1 2 * S.h z 2 0 + S.h z 0 2 * S.h z 1 0 * S.h z 2 1 - S.h z 0 2 * S.h z 1 1 * S.h z 2 0 := fun M z hz => by
    unfold Story.root; rw [Real.mul_self_sqrt (M.det hz).le, Matrix.det_fin_three]; rfl
  have d' := d.congr ((P.near' he).mono fun z hz => (q P.M' z hz).symm) ((P.near' he).mono fun z hz => (q P.M z hz).symm)
  have u := (r.mul r).r.uniq d'.r
  have q0 := q P.M e (P.mem he)
  have p := root_pos P.M (P.mem he)
  refine mul_left_cancel₀ p.ne' ?_
  linear_combination (1 / 2) * u - 3 * tau S S' t e * q0
lemma tr : Tw e S'.root S.root (S.root e) (3 * tau S S' t e * S.root e) :=
  (tw_c1 (up1 (root_c2 P.M' (P.mem he))) (up1 (root_c2 P.M (P.mem he))) fun z hz => P.er (hz.trans he)).val rfl (P.tr0 he)
lemma tdr (i : Fin 3) : Tw e (D i.succ S'.root) (D i.succ S.root) (D i.succ S.root e) (3 * (D i.succ (tau S S' t) e * S.root e + tau S S' t e * D i.succ S.root e)) := by
  have dt := fun z => (P.tau_c1 z).differentiableAt (by simp : (1 : WithTop ℕ∞) ≠ 0)
  have dr := fun (z : Event) (hz : z 0 = t) => (root_c2 P.M (P.mem hz)).differentiableAt (by simp : (2 : WithTop ℕ∞) ≠ 0)
  have c := slope_change (G := fun z => 3 * tau S S' t z * S.root z) (fun z hz => root_c2 P.M' (P.mem hz)) (fun z hz => root_c2 P.M (P.mem hz)) (fun z hz => ((dt z).const_mul 3).fun_mul (dr z hz)) (fun z hz => P.tr0 hz) he i
  refine (tw_c1 (D_c1 (root_c2 P.M' (P.mem he)) _) (D_c1 (root_c2 P.M (P.mem he)) _) fun z hz => ?_).val rfl (c.trans ?_)
  · have hz := hz.trans he
    exact D_slice (fun z hz => (root_c2 P.M' (P.mem hz)).differentiableAt (by simp)) dr (fun z hz => P.er hz) i hz
  · rw [LCC3.D_mul ((dt e).const_mul 3) (dr e he), ((⟨dt e, rfl⟩ : LCC4.HasD i.succ _ _ e).cmul 3).v]; ring
lemma tsD (m i j : Fin 3) : Tw e (fun z => sD S'.h z m.succ i j) (fun z => sD S.h z m.succ i j) (sD S.h e m.succ i j) (2 * (D m.succ (tau S S' t) e * S.h e i j + tau S S' t e * sD S.h e m.succ i j)) := by
  have dt := fun z => (P.tau_c1 z).differentiableAt (by simp : (1 : WithTop ℕ∞) ≠ 0)
  have dr := fun (z : Event) (hz : z 0 = t) => (P.M.h2 (P.mem hz) i j).differentiableAt (by simp : (2 : WithTop ℕ∞) ≠ 0)
  have c := slope_change (G := fun z => 2 * tau S S' t z * S.h z i j) (fun z hz => P.M'.h2 (P.mem hz) i j) (fun z hz => P.M.h2 (P.mem hz) i j) (fun z hz => ((dt z).const_mul 2).fun_mul (dr z hz))
    (fun z hz => by rw [tau_at hz]; exact shape_change P.M P.M' P.ht P.s P.T hz i j) he m
  refine (tw_c1 (D_c1 (P.M'.h2 (P.mem he) i j) m.succ) (D_c1 (P.M.h2 (P.mem he) i j) m.succ) fun z hz => P.esD (hz.trans he) m i j).val rfl (c.trans ?_)
  rw [LCC3.D_mul ((dt e).const_mul 2) (dr e he), ((⟨dt e, rfl⟩ : LCC4.HasD m.succ _ _ e).cmul 2).v]; unfold sD; ring
omit he in
lemma qh {z : Event} (hz : z 0 ∈ J) (i j : Fin 3) : ∑ l, S.q z i l * S.h z l j = if i = j then 1 else 0 := by
  have : Matrix.of (qi (S.h z)) * Matrix.of (S.h z) = 1 := Matrix.nonsing_inv_mul _ (isUnit_iff_ne_zero.2 (P.M.det hz).ne')
  have := congrFun (congrFun this i) j; rwa [Matrix.mul_apply, Matrix.one_apply] at this
omit he in
lemma qs {z : Event} (hz : z 0 ∈ J) (i j : Fin 3) : S.q z i j = S.q z j i := qi_symm (P.M.symm hz) i j
lemma tq (i j : Fin 3) : Tw e (fun z => S'.q z i j) (fun z => S.q z i j) (S.q e i j) (-2 * tau S S' t e * S.q e i j) := by
  have r := fun i j => tw_c1 (up1 (q_c2 P.M' (P.mem he) i j)) (up1 (q_c2 P.M (P.mem he) i j)) fun z hz => by rw [P.eq (hz.trans he)]
  refine (r i j).val rfl ?_
  have h := P.th he
  have one : ∀ j, _ := fun j => ((Tw.sum (s := Finset.univ) fun l _ => (r i l).mul (h l j)).r).uniq
    (Ord.congr (f := fun _ => 0) (ord_zero 1 e) ((P.near' he).mono fun z hz => by
      have a := P.qh hz i j
      have b : ∑ l, S'.q z i l * S'.h z l j = if i = j then 1 else 0 := by
        have : Matrix.of (qi (S'.h z)) * Matrix.of (S'.h z) = 1 := Matrix.nonsing_inv_mul _ (isUnit_iff_ne_zero.2 (P.M'.det hz).ne')
        have := congrFun (congrFun this i) j; rwa [Matrix.mul_apply, Matrix.one_apply] at this
      rw [a, b, sub_self]))
  have hq : ∀ l m, ∑ j, S.h e l j * S.q e j m = if l = m then 1 else 0 := fun l m => by
    have := congrFun (congrFun (qi_inv (P.M.det (P.mem he))) l) m; rwa [Matrix.mul_apply, Matrix.one_apply] at this
  have q1 := P.qh (P.mem he) i
  generalize tau S S' t e = T at *
  have o := fun j => one j
  generalize hx : (fun j => D 0 (fun z => S'.q z i j) e - D 0 (fun z => S.q z i j) e) = x at *
  have hx' : ∀ j, D 0 (fun z => S'.q z i j) e - D 0 (fun z => S.q z i j) e = x j := fun j => congrFun hx j
  simp only [hx'] at o ⊢
  generalize S.q e = q at *; generalize S.h e = h at *
  have s := congrArg₂ (· + ·) (congrArg₂ (· + ·) (congrArg (· * q 0 j) (o 0)) (congrArg (· * q 1 j) (o 1))) (congrArg (· * q 2 j) (o 2))
  have a0 := hq 0 j; have a1 := hq 1 j; have a2 := hq 2 j
  have b0 := q1 0; have b1 := q1 1; have b2 := q1 2
  simp only [Fin.sum_univ_three] at s a0 a1 a2 b0 b1 b2
  have e1 : (if (0 : Fin 3) = j then (1 : ℝ) else 0) * x 0 + (if (1 : Fin 3) = j then (1 : ℝ) else 0) * x 1 + (if (2 : Fin 3) = j then (1 : ℝ) else 0) * x 2 = x j := by fin_cases j <;> simp
  have e2 : (if (0 : Fin 3) = j then (1 : ℝ) else 0) * q i 0 + (if (1 : Fin 3) = j then (1 : ℝ) else 0) * q i 1 + (if (2 : Fin 3) = j then (1 : ℝ) else 0) * q i 2 = q i j := by fin_cases j <;> simp
  rw [← a0, ← a1, ← a2] at e1 e2
  linear_combination s - e1 - 2 * T * e2

lemma tmb (i j : Fin 3) : Tw e (fun z => S'.mb z i j) (fun z => S.mb z i j) (S.mb e i j) (tau S S' t e * ((if i = j then S.grow e else 0) - 3 * S.mb e i j)) :=
  (tw_c1 (mb_c1 P.M' (P.mem he) i j) (mb_c1 P.M (P.mem he) i j) fun z hz => by rw [P.emb (hz.trans he)]).val rfl
    (by rw [tau_at he]; exact bend_change P.oJ P.hA P.hK P.M P.M' P.ht P.s P.T he i j)
lemma tgrow : Tw e S'.grow S.grow (S.grow e) 0 := by
  have g : ∀ (S : Story k) z, S.grow z = ∑ i, S.mb z i i := fun S z => Finset.sum_congr rfl fun i _ => Matrix.mul_apply
  have s := Tw.sum (s := Finset.univ) fun i _ => P.tmb he i i
  refine (s.congr (.of_forall fun z => (g S' z).symm) (.of_forall fun z => (g S z).symm)).val (g S e).symm ?_
  have := g S e
  simp only [Fin.sum_univ_three, ite_true] at this ⊢
  linear_combination 3 * tau S S' t e * this
lemma tkk : Tw e S'.kk S.kk (S.kk e) (2 * tau S S' t e * (S.grow e ^ 2 - 3 * S.kk e)) := by
  have g : S.grow e = ∑ i, S.mb e i i := Finset.sum_congr rfl fun i _ => Matrix.mul_apply
  have s := Tw.sum (s := Finset.univ) fun i _ => Tw.sum (s := Finset.univ) fun j _ => (P.tmb he i j).mul (P.tmb he j i)
  refine Tw.val (a := S.kk e) s rfl ?_
  unfold Story.kk
  simp only [Fin.sum_univ_three, Fin.isValue, Fin.reduceEq, ite_true, ite_false] at g ⊢
  linear_combination (-2 * tau S S' t e * S.grow e) * g
lemma tY : Tw e S'.Y S.Y (S.Y e) (D 0 S'.Y e - D 0 S.Y e) := tw_c1 (Y_c1 P.M' (P.mem he)) (Y_c1 P.M (P.mem he)) fun z hz => P.eY (hz.trans he)
end Pr
end LCC13.Lim
