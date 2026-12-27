import LCC13_B8
import LCC13_B9
import LCC13_B12
/-! From one event to the slice: the limits of all parts of the exact inequality, over (u - t)^2. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13.Lim
set_option linter.unusedVariables false
open LCC1 LCC2 LCC3
open LCC4 (D_near emb along_emb spot_emb emb_norm)
open LCC9 (Glued cube cube_compact door)
open LCC10 hiding Same Bump
open LCC11 (hold hold_self hold_cd hold_s hold_0)
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S S' : Story k} {t : ℝ}
lemma ca_sum {ι : Type*} {s : Finset ι} {f : ι → Event → ℝ} {z : Event} (h : ∀ i ∈ s, ContinuousAt (f i) z) : ContinuousAt (fun z => ∑ i ∈ s, f i z) z := tendsto_finsetSum s h

section one
variable {z : Event} (M : Motion w K J A S) (hz : z 0 ∈ J)
include M hz
lemma kN : ContinuousAt S.N z := (M.n2 hz).continuousAt
lemma kdN (i : Fin 3) : ContinuousAt (D i.succ S.N) z := (D_c1 (M.n2 hz) _).continuousAt
lemma kr : ContinuousAt S.root z := (root_c2 M hz).continuousAt
lemma kq (i j : Fin 3) : ContinuousAt (fun z => S.q z i j) z := (q_c2 M hz i j).continuousAt
lemma kL : ContinuousAt (fun z => L3 (S.q z) (sD S.h z)) z := (L3_c1 M hz).continuousAt
lemma kF (i : Fin 3) : ContinuousAt (fun z => Fl (S.q z) (sD S.h z) i) z := (Fl_c1 M hz i).continuousAt
lemma kk' : ContinuousAt S.kk z := (kk_c1 M hz).continuousAt
lemma kg : ContinuousAt S.grow z := (grow_c1 M hz).continuousAt
lemma ks (j : Fin k) : ContinuousAt (spot (S.F.v j)) z := M.spot_ca hz j
lemma kgam (j : Fin k) : ContinuousAt (S.gam j) z := (gam_c1 M hz j).continuousAt
lemma kgi (j : Fin k) : ContinuousAt (fun z => 2 * S.gam j z - 1 / S.gam j z) z :=
  (continuousAt_const.mul (kgam M hz j)).sub (continuousAt_const.div (kgam M hz j) (show 0 < S.gam j z from div_pos (M.N.2 (spot (S.F.v j) z) hz) (own_pos M hz j)).ne')
lemma kW {p : Event → ℝ} (hp : ContinuousAt p z) : ContinuousAt (fun z => Wr w.c (w.thr (S.F.mu z)) (p z)) z :=
  ContinuousAt.comp (g := fun q : ℝ × ℝ => Wr w.c q.1 q.2) (f := fun z => (w.thr (S.F.mu z), p z)) (Wr_c1 w.c (w.pos _) _).continuousAt
    ((ContinuousAt.comp (g := w.thr) (f := S.F.mu) (M.thr z hz).continuousAt (M.even.2.2 z hz).continuousAt).prodMk hp)
end one

namespace Pr
variable (P : Pr w K J A t S S')
include P
lemma kl (z : Event) : ContinuousAt (lam S S' t) z := (P.lam_c1 z).continuousAt
section at_u
variable {z : Event} (hz : z 0 ∈ J) (l0 : lam S S' t z ≠ 0)
include hz
lemma kdu : ContinuousAt (du S S' (lam S S' t)) z := (P.du_c1 hz).continuousAt
lemma kddu (i : Fin 3) : ContinuousAt (D i.succ (du S S' (lam S S' t))) z := D_ca (P.du_c1 hz) _
lemma kdh : ContinuousAt (dh S S' (lam S S' t)) z := (P.dh_c1 hz).continuousAt
lemma kddh (i : Fin 3) : ContinuousAt (D i.succ (dh S S' (lam S S' t))) z := D_ca (P.dh_c1 hz) _
lemma kdY : ContinuousAt (dY S S') z := (Y_c1 P.M' hz).continuousAt.sub (Y_c1 P.M hz).continuousAt
include l0
lemma kdg : ContinuousAt (dg S S' (lam S S' t)) z := (P.dg_c1 hz l0).continuousAt
lemma kddg (i : Fin 3) : ContinuousAt (D i.succ (dg S S' (lam S S' t))) z := D_ca (P.dg_c1 hz l0) _
end at_u
/-- a sum over the slices near t -/
lemma go_sum {f f0 : Event → ℝ} (h : ∀ e, e 0 = t → Ord 2 e f (f0 e)) (c : ∀ z, z 0 ∈ J → (∀ x, x 0 = z 0 → lam S S' t x ≠ 0) → ContinuousAt f z) :
    Tendsto (fun u => Sum A u f / (u - t) ^ 2) (𝓝[≠] t) (𝓝 (Sum A t f0)) :=
  sum_lim h (by filter_upwards [P.nice'] with u hu e he; exact c e (he ▸ hu.1) fun x hx => (hu.2 x (hx.trans he)).ne')

lemma l1 : Tendsto (fun u => E1 S S' (lam S S' t) A u / (u - t) ^ 2) (𝓝[≠] t) (𝓝 (Sum A t (e1v S S' t))) := P.go_sum (fun e he => P.o1 he) fun z hz l0 => by
  have l := P.kl z; have l0 := l0 z rfl
  have q := fun i : Fin 3 => D_ca ((P.du_c1 hz).div (P.lam_c1 z) l0) i.succ
  exact ((kr P.M' hz).mul ((((P.kdu hz).div l l0).mul (kL P.M' hz)).sub (ca_sum fun i _ => (q i).mul (kF P.M' hz i)))).sub
    ((kr P.M hz).mul (((P.kdu hz).mul (kL P.M hz)).sub (ca_sum fun i _ => (P.kddu hz i).mul (kF P.M hz i))))
lemma l2 : Tendsto (fun u => E2 w S S' (lam S S' t) A u / (u - t) ^ 2) (𝓝[≠] t) (𝓝 (Sum A t (e2v w S S' t))) := P.go_sum (fun e he => P.o2 he) fun z hz l0 =>
  (P.kdu hz).mul ((((kr P.M' hz).div (P.kl z) (l0 z rfl)).mul (((kk' P.M' hz).sub ((kg P.M' hz).pow 2)).add continuousAt_const)).sub ((kr P.M hz).mul (((kk' P.M hz).sub ((kg P.M hz).pow 2)).add continuousAt_const)))
lemma l3 : Tendsto (fun u => C3 w S S' (lam S S' t) A u / (u - t) ^ 2) (𝓝[≠] t) (𝓝 (Sum A t (c3v w S S' t))) := P.go_sum (fun e he => P.o3 he) fun z hz l0 =>
  ((((kr P.M' hz).mul (kN P.M' hz)).mul (P.kdh hz)).mul ((kk' P.M' hz).sub continuousAt_const)).sub ((((kr P.M hz).mul (kN P.M hz)).mul (P.kdg hz (l0 z rfl))).mul ((kk' P.M hz).sub continuousAt_const))
lemma l4 : Tendsto (fun u => C2 S S' (lam S S' t) A u / (u - t) ^ 2) (𝓝[≠] t) (𝓝 (Sum A t (c2v S S' t))) := P.go_sum (fun e he => P.o4 he) fun z hz l0 =>
  ((kr P.M' hz).mul (ca_sum fun i _ => ca_sum fun j _ => ((kq P.M' hz i j).mul (kdN P.M' hz i)).mul (P.kddh hz j))).sub ((kr P.M hz).mul (ca_sum fun i _ => ca_sum fun j _ => ((kq P.M hz i j).mul (kdN P.M hz i)).mul (P.kddg hz (l0 z rfl) j)))
lemma l5 : Tendsto (fun u => E3 K S S' (lam S S' t) A u / (u - t) ^ 2) (𝓝[≠] t) (𝓝 (∑ j, Sum A t (e3v K S S' t j))) := by
  unfold E3; simp only [Finset.sum_div]
  refine tendsto_finsetSum _ fun j _ => P.go_sum (fun e he => P.o5 he j) fun z hz l0 => ?_
  have s := ks P.M hz j; have s' := ks P.M' hz j
  have d := ContinuousAt.comp (g := du S S' (lam S S' t)) (f := spot (S.F.v j)) (P.kdu (z := spot (S.F.v j) z) hz) s
  have d' := ContinuousAt.comp (g := du S S' (lam S S' t)) (f := spot (S'.F.v j)) (P.kdu (z := spot (S'.F.v j) z) hz) s'
  have m := ContinuousAt.comp (g := lam S S' t) (f := spot (S'.F.v j)) (P.kl _) s'
  exact (P.mc j).mul (((kgam P.M' hz j).mul (d'.div m (l0 _ rfl))).sub ((kgam P.M hz j).mul d))
lemma l6 : Tendsto (fun u => C4 K S S' (lam S S' t) A u / (u - t) ^ 2) (𝓝[≠] t) (𝓝 (∑ j, Sum A t (c4v K S S' t j))) := by
  unfold C4; simp only [Finset.sum_div]
  refine tendsto_finsetSum _ fun j _ => P.go_sum (fun e he => P.o6 he j) fun z hz l0 => ?_
  have s := ks P.M hz j; have s' := ks P.M' hz j
  have d := ContinuousAt.comp (g := dg S S' (lam S S' t)) (f := spot (S.F.v j)) (P.kdg (z := spot (S.F.v j) z) hz (l0 _ rfl)) s
  have d' := ContinuousAt.comp (g := dh S S' (lam S S' t)) (f := spot (S'.F.v j)) (P.kdh (z := spot (S'.F.v j) z) hz) s'
  have n := ContinuousAt.comp (g := S.N) (f := spot (S.F.v j)) (kN (z := spot (S.F.v j) z) P.M hz) s
  have n' := ContinuousAt.comp (g := S'.N) (f := spot (S'.F.v j)) (kN (z := spot (S'.F.v j) z) P.M' hz) s'
  exact (P.mc j).mul (((kgi P.M' hz j).mul (n'.mul d')).sub ((kgi P.M hz j).mul (n.mul d)))
lemma l7 : Tendsto (fun u => Q2 K S S' A u / (u - t) ^ 2) (𝓝[≠] t) (𝓝 0) := by
  have : Tendsto (fun u => Q2 K S S' A u / (u - t) ^ 2) (𝓝[≠] t) (𝓝 (∑ j : Fin k, Sum A t fun _ => 0)) := by
    unfold Q2; simp only [Finset.sum_div]
    refine tendsto_finsetSum _ fun j _ => P.go_sum (fun e he => P.o7 he j) fun z hz l0 => ?_
    have d := ContinuousAt.comp (g := dY S S') (f := spot (S.F.v j)) (P.kdY (z := spot (S.F.v j) z) hz) (ks P.M hz j)
    have d' := ContinuousAt.comp (g := dY S S') (f := spot (S'.F.v j)) (P.kdY (z := spot (S'.F.v j) z) hz) (ks P.M' hz j)
    exact ((P.mc' j).mul continuousAt_const).mul (d'.sub d)
  simpa [Sum] using this
lemma l8 : Tendsto (fun u => C5 S S' (lam S S' t) A u / (u - t) ^ 2) (𝓝[≠] t) (𝓝 (Sum A t (c5v S S' t))) := P.go_sum (fun e he => P.o8 he) fun z hz l0 => by
  have y := (Y_c1 P.M hz).continuousAt; have y' := (Y_c1 P.M' hz).continuousAt
  have n := (P.M.even.1 z hz).continuousAt; have n' := (P.M'.even.1 z hz).continuousAt
  have r := kr P.M hz; have r' := kr P.M' hz
  exact (continuousAt_const.mul ((((r'.mul n').mul y').mul (P.kdh hz)).sub (((r.mul n).mul y).mul (P.kdg hz (l0 z rfl))))).add (continuousAt_const.mul (((r'.mul n').sub (r.mul n)).mul (P.kdY hz)))
lemma l9 : Tendsto (fun u => Er w S S' (lam S S' t) A u / (u - t) ^ 2) (𝓝[≠] t) (𝓝 0) := by
  have : Tendsto (fun u => Er w S S' (lam S S' t) A u / (u - t) ^ 2) (𝓝[≠] t) (𝓝 (Sum A t fun _ => 0)) := P.go_sum (fun e he => P.o9 he) fun z hz l0 => by
    have l := P.kl z; have l0 := l0 z rfl
    have r := kr P.M hz; have r' := kr P.M' hz; have n := kN P.M hz; have n' := kN P.M' hz
    have p := p_ca P.M hz; have p' := p_ca P.M' hz
    have x := (sq_ca (fun i j => (P.M'.h2 hz i j).continuousAt) (P.M.P z hz)).sqrt
    have x' := (sq_ca (fun i j => (P.M.h2 hz i j).continuousAt) (P.M'.P z hz)).sqrt
    exact (((((r.mul n').mul (pull_ca P.M' hz)).mul (x.sub (l.mul p))).add (((r'.mul n).mul (pull_ca P.M hz)).mul (x'.sub (p'.div l l0)))).add
      (((n'.mul l).mul r).mul ((kW P.M' hz p).sub (kW P.M hz p)))).add ((n.mul (r'.div l l0)).mul ((kW P.M hz p').sub (kW P.M' hz p')))
  simpa [Sum] using this
/-- THE EXACT INEQUALITY, a moment later, in the limit -/
theorem limit : Sum A t (e1v S S' t) - Sum A t (e2v w S S' t) - 16 * Real.pi * w.c.G * ∑ j, Sum A t (e3v K S S' t j) + 2 * S.c1 w t * Sum A t (fun e => S.root e * tau S S' t e ^ 2) - 2 * Sum A t (c2v S S' t) - 2 * Sum A t (c3v w S S' t)
    - 8 * Real.pi * w.c.G * ∑ j, Sum A t (c4v K S S' t j) + Real.pi * w.c.G * Sum A t (c5v S S' t) ≤ 0 := by
  have h := ((((((((P.l1.sub P.l2).sub (P.l5.const_mul (16 * Real.pi * w.c.G))).add P.lC1).sub (P.l4.const_mul 2)).sub (P.l3.const_mul 2)).sub (P.l6.const_mul (8 * Real.pi * w.c.G))).add (P.l8.const_mul (Real.pi * w.c.G))).sub
    (P.l7.const_mul (16 * Real.pi * w.c.G))).sub (P.l9.const_mul (16 * Real.pi * w.c.G))
  rw [mul_zero, sub_zero, sub_zero] at h
  refine le_of_tendsto h ?_
  filter_upwards [P.nice'] with u hu
  have x := exact_duo P.oJ P.hA P.hK P.M P.M' hu.1 (lam := lam S S' t) hu.2 ⟨fun e _ => P.lam_c1 e, P.lam_glue⟩
  have y := div_nonpos_of_nonpos_of_nonneg x (sq_nonneg (u - t))
  refine le_trans (le_of_eq ?_) y
  ring
end Pr
end LCC13.Lim
