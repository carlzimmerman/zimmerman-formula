import LCC13_KindB
import LCC19_Statement
import LCC19_p13KindA
/-! For the wider class of motions: what LCC13_KindB proves of a motion, word for word. The first change of the action for changes of N y, nu, N kap, mu and of the four vectors: straight lines, but for the flux and the threshold. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC19
open LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (Glued cube slab door)
open LCC10 hiding Same Bump Gd cP cX first
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k} {t : ℝ}
section one
variable (M : Motion w K J A S) {φ : Event → ℝ} {V : Event → Space} {e : Event} (he : e 0 ∈ J)
include M he
macro "straight" h:term : tactic => `(tactic| (rw [$h:term]; refine Gd_line M he _ (by_line fun r => ?_); rw [Act_line M he, Act_line M he]; simp only [mul_zero, zero_mul, add_zero, zero_smul, smul_zero, smul_nil, Fin.sum_univ_three, PiLp.zero_apply, PiLp.smul_apply]; unfold Story.root; ring))
lemma Gd_Y (h : DifferentiableAt ℝ φ e) : Gd w S e (look (cY φ e, slop (cY φ) e)) = S.root e * (∑ i : Fin 3, S.F.P e i * D i.succ φ e + S.F.nu e * φ e) := by straight (look_cY h)
lemma Gd_n (h : DifferentiableAt ℝ φ e) : Gd w S e (look (cn φ e, slop (cn φ) e)) = S.root e * (S.Y e * φ e + S.N e * ∑ i : Fin 3, S.F.Z e i * D i.succ φ e) := by straight (look_cn h)
lemma Gd_k (h : DifferentiableAt ℝ φ e) : Gd w S e (look (ck φ e, slop (ck φ) e)) = S.root e * (S.F.mu e * φ e + ∑ i : Fin 3, S.F.Q e i * D i.succ φ e) := by straight (look_ck h)
lemma Gd_Q (h : DifferentiableAt ℝ V e) : Gd w S e (look (cQ V e, slop (cQ V) e)) = S.root e * ∑ i : Fin 3, V e i * D i.succ S.kp e := by straight (look_cQ h)
lemma Gd_Z (h : DifferentiableAt ℝ V e) : Gd w S e (look (cZ V e, slop (cZ V) e)) = S.root e * (S.N e * ∑ i : Fin 3, V e i * D i.succ S.F.nu e) := by straight (look_cZ h)
lemma Gd_X (h : DifferentiableAt ℝ V e) : Gd w S e (look (cX V e, slop (cX V) e)) = S.root e * (S.N e * ∑ i : Fin 3, V e i * D i.succ S.F.mu e) := by straight (look_cX h)
lemma Gd_P (h : DifferentiableAt ℝ V e) : Gd w S e (look (cP V e, slop (cP V) e)) = S.root e * (∑ i : Fin 3, V e i * D i.succ S.Y e - S.N e * (S.pull w e / S.p e * ∑ i, ∑ j, S.h e i j * S.F.P e i * V e j)) := by
  rw [look_cP h]; refine Gd_line M he _ ?_
  simp only [fun r : ℝ => Act_line M he ((0, fun _ => 0), (0, fun _ => 0), 0, ((0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0)), (V e, 0, 0, 0)) r]
  have W := Wq_line w (S.F.mu e) (M.h.2 e he) 0 (S.F.P e) (V e)
  simp only [smul_zero, add_zero, Wr_eq] at W
  have L := by_line (F := fun r : ℝ => ∑ i : Fin 3, (S.F.P e i + r * V e i) * D i.succ S.Y e) (v := ∑ i : Fin 3, V e i * D i.succ S.Y e) fun r => by simp only [Fin.sum_univ_three]; ring
  simp only [mul_zero, add_zero, smul_zero, smul_nil, PiLp.zero_apply]
  have z : sq 0 (S.F.P e) = 0 := by unfold sq; simp
  refine ((((((((L.sub (W.const_mul (S.N e))).add_const (S.Y e * S.F.nu e)).add_const (S.kp e * S.F.mu e)).add_const _).add_const _).add_const _).const_mul (√(Matrix.of (S.h e)).det)).const_add _).congr_deriv ?_
  rw [z]; unfold Story.root Story.pull Story.p; ring
/-- the threshold's part -/
lemma Gd_m (h : DifferentiableAt ℝ φ e) : Gd w S e (look (cm φ e, slop (cm φ) e)) = S.root e * (S.kp e * φ e - S.N e * (deriv (fun m => Wr w.c (w.thr m) (S.p e)) (S.F.mu e) * φ e) + S.N e * ∑ i : Fin 3, S.F.Xi e i * D i.succ φ e) := by
  rw [look_cm h]; refine Gd_line M he _ ?_
  simp only [fun r : ℝ => Act_line M he ((0, fun _ => 0), (0, fun _ => 0), 0, ((0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0), (φ e, fun i : Fin 3 => D i.succ φ e)), (0, 0, 0, 0)) r]
  have d : DifferentiableAt ℝ (fun m => Wr w.c (w.thr m) (S.p e)) (S.F.mu e) := by
    have a : ContDiffAt ℝ 1 (fun m => (w.thr m, S.p e)) (S.F.mu e) := (M.thr e he).prodMk contDiffAt_const
    exact (ContDiffAt.comp (g := fun z : ℝ × ℝ => Wr w.c z.1 z.2) (f := fun m => (w.thr m, S.p e)) (S.F.mu e) (Wr_c1 w.c (w.pos _) (S.p e)) a).differentiableAt (by simp)
  have ln : HasDerivAt (fun r : ℝ => S.F.mu e + r * φ e) (φ e) 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).mul_const (φ e)).const_add (S.F.mu e)
  have d' : HasDerivAt (fun m => Wr w.c (w.thr m) (S.p e)) (deriv (fun m => Wr w.c (w.thr m) (S.p e)) (S.F.mu e)) (S.F.mu e + 0 * φ e) := by rw [zero_mul, add_zero]; exact d.hasDerivAt
  have W := d'.comp (0 : ℝ) ln
  have L := by_line (F := fun r : ℝ => S.N e * ∑ i : Fin 3, S.F.Xi e i * (D i.succ S.F.mu e + r * D i.succ φ e)) (v := S.N e * ∑ i : Fin 3, S.F.Xi e i * D i.succ φ e) fun r => by simp only [Fin.sum_univ_three]; ring
  simp only [mul_zero, add_zero, smul_zero, smul_nil, PiLp.zero_apply]
  have L2 := ln.const_mul (S.kp e)
  refine ((((((((W.const_mul (S.N e)).const_sub (∑ i : Fin 3, S.F.P e i * D i.succ S.Y e)).add_const (S.Y e * S.F.nu e)).add L2).add_const _).add_const _).add L).const_mul (√(Matrix.of (S.h e)).det)).const_add _ |>.congr_deriv ?_
  unfold Story.root; ring
end one
end LCC19
