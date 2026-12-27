import LCC13_Eqs2
import LCC19_Statement
import LCC19_Grow
import LCC19_p13Eqs
/-! For the wider class of motions: what LCC13_Eqs2 proves of a motion, changed in 2 places where the wider class asks for it. Charge, energy, and what the even numbers are. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC19
open LCC13
open LCC2 hiding still
open LCC1 LCC3
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (Glued cube slab door)
open LCC10 hiding Same Bump Gd still
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k} {t : ℝ}
section eqs
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (ht : t ∈ J)
include oJ hA hK M ht
/-- the flux flows out of calm charge -/
theorem charge_eq {φ : Event → ℝ} (hφ : Test A t φ) :
    Sum A t (fun e => S.root e * (∑ i, S.F.P e i * D i.succ φ e + S.F.nu e * φ e)) = ∑ j, Sum A t fun e => (K j).m (place e) * (K j).f * φ (spot (S.F.v j) e) := by
  have c := still_c1 hφ
  have a := law_still oJ hA hK M ht (g := cY (still t φ)) (fun z _ => contDiffAt_const.prodMk (((c z).prodMk (contDiffAt_const.prodMk (contDiffAt_const.prodMk contDiffAt_const))).prodMk (contDiffAt_const.prodMk contDiffAt_const))) ((still_glue hφ.glue).map fun x => (0, (x, 0, 0, 0), 0, 0)) fun _ => rfl
  have l : Sum A t (fun e => S.root e * (∑ i, S.F.P e i * D i.succ φ e + S.F.nu e * φ e)) = Sum A t (fun e => Gd w S e (look (cY (still t φ) e, slop (cY (still t φ)) e))) := Sum_congr fun e he => by
    rw [Gd_Y M (by rwa [he]) ((c e).differentiableAt (by simp))]; simp only [still_D hφ he, still_on he]
  rw [l, a]
  refine Finset.sum_congr rfl fun j _ => Sum_congr fun e he => ?_
  have s : still t φ (spot (S.F.v j) e) = φ (spot (S.F.v j) e) := still_on he
  unfold Mt cY; rw [s]; simp [sq]; ring
/-- energy -/
theorem energy_eq {φ : Event → ℝ} (hφ : Test A t φ) :
    Sum A t (fun e => S.root e * (φ e * L3 (S.q e) (sD S.h e) - ∑ i : Fin 3, D i.succ φ e * Fl (S.q e) (sD S.h e) i))
      = Sum A t (fun e => S.root e * φ e * (S.kk e - S.grow e ^ 2 + 2 * w.Lam + 16 * Real.pi * w.c.G * S.W w e))
        + 16 * Real.pi * w.c.G * ∑ j, Sum A t fun e => (K j).M (place e) * S.gam j e * φ (spot (S.F.v j) e) := by
  have G := w.c.hG.ne'; have pi := Real.pi_ne_zero
  have J' : ∀ {z : Event}, z 0 = t → z 0 ∈ J := fun h => by rwa [h]
  have c := still_c1 hφ
  have a := law_still oJ hA hK M ht (g := cN (still t φ)) (fun z _ => ((c z).prodMk contDiffAt_const).prodMk (contDiffAt_const.prodMk (contDiffAt_const.prodMk contDiffAt_const))) ((still_glue hφ.glue).map fun x => ((x, 0), 0, 0, 0)) fun _ => rfl
  have m : ∑ j, Sum A t (Mt K S j (cN (still t φ))) = ∑ j, Sum A t fun e => (K j).M (place e) * S.gam j e * φ (spot (S.F.v j) e) := Finset.sum_congr rfl fun j _ => Sum_congr fun e he => by
    have s : still t φ (spot (S.F.v j) e) = φ (spot (S.F.v j) e) := still_on he
    unfold Mt cN Story.gam; rw [s]; simp [sq]; ring
  rw [m] at a; rw [← a]
  have fr : Fn A t S.root := ⟨fun e he => (root_c2 M (J' he)).continuousAt, glue_root M⟩
  have fφ := hφ.fn
  have fL : Fn A t fun e => L3 (S.q e) (sD S.h e) := ⟨fun e he => (L3_c1 M (J' he)).continuousAt, glue_L3 M⟩
  have fF : ∀ i : Fin 3, Fn A t fun e => Fl (S.q e) (sD S.h e) i := fun i => ⟨fun e he => (Fl_c1 M (J' he) i).continuousAt, glue_Fl M i⟩
  have fD : ∀ i : Fin 3, Fn A t (D i.succ φ) := fun i => hφ.dfn _
  have fk : Fn A t S.kk := ⟨fun e he => (kk_c1 M (J' he) oJ hA hK).continuousAt, glue_kk M⟩
  have fg : Fn A t S.grow := ⟨fun e he => (grow_c1 M (J' he) oJ hA hK).continuousAt, glue_grow M⟩
  have fW : Fn A t (S.W w) := ⟨fun e he => W_ca M (J' he), glue_W M⟩
  rw [← Sum_mul]
  have f1 : Fn A t fun e => S.root e * φ e * (S.kk e - S.grow e ^ 2 + 2 * w.Lam + 16 * Real.pi * w.c.G * S.W w e) := by fn
  have f2 : Fn A t fun e => S.root e * (φ e * L3 (S.q e) (sD S.h e) - ∑ i : Fin 3, D i.succ φ e * Fl (S.q e) (sD S.h e) i) := by fn
  have e : ∀ e, e 0 = t → 16 * Real.pi * w.c.G * Gd w S e (look (cN (still t φ) e, slop (cN (still t φ)) e)) =
      S.root e * (φ e * L3 (S.q e) (sD S.h e) - ∑ i : Fin 3, D i.succ φ e * Fl (S.q e) (sD S.h e) i) - S.root e * φ e * (S.kk e - S.grow e ^ 2 + 2 * w.Lam + 16 * Real.pi * w.c.G * S.W w e) := fun e he => by
    rw [Gd_N M (J' he) ((c e).differentiableAt (by simp))]
    simp only [still_D hφ he, still_on he, nu_even oJ hA hK M (J' he), mu_even oJ hA hK M (J' he), mul_zero, Finset.sum_const_zero, add_zero]
    field_simp; ring
  rw [Sum_congr (f := fun e => 16 * Real.pi * w.c.G * Gd w S e (look (cN (still t φ) e, slop (cN (still t φ)) e))) e, SFsub f2 f1]; ring
/-! ### the even numbers -/
theorem Y_mean : Sum A t (fun e => S.root e * S.Y e) = 0 := by
  have a := law_still oJ hA hK M ht (g := cn fun _ => 1) (fun z _ => contDiffAt_const) (fun _ _ => rfl) fun _ => rfl
  have m : ∀ j, Sum A t (Mt K S j (cn fun _ => 1)) = 0 := fun j => by
    have : Mt K S j (cn fun _ => 1) = fun _ => 0 := funext fun z => by simp [Mt, cn, sq]
    rw [this]; unfold Sum; simp
  rw [Finset.sum_eq_zero fun j _ => m j] at a
  rw [← a]; exact Sum_congr fun e he => by rw [Gd_n M (by rwa [he]) (differentiableAt_const _)]; simp only [D_num, mul_zero, Finset.sum_const_zero, add_zero, mul_one]
theorem mu_is : S.F.mu (Fin.cons t 0) * bulk A t S = ∑ j, Sum A t fun e => (K j).m (place e) := by
  have a := law_still oJ hA hK M ht (g := ck fun _ => 1) (fun z _ => contDiffAt_const) (fun _ _ => rfl) fun _ => rfl
  have m : ∑ j, Sum A t (Mt K S j (ck fun _ => 1)) = ∑ j, Sum A t fun e => (K j).m (place e) := Finset.sum_congr rfl fun j _ => Sum_congr fun e _ => by simp [Mt, ck, sq]
  rw [← m, ← a]
  show _ * Sum A t S.root = _
  rw [← Sum_mul]
  refine Sum_congr fun e he => ?_
  rw [Gd_k M (by rwa [he]) (differentiableAt_const _), ← one_place (f := S.F.mu) (fun z hz => (M.even.2.2 z (by rwa [hz])).differentiableAt (by simp)) (fun z hz i => mu_even oJ hA hK M (by rwa [hz]) i) he]
  simp only [D_num, mul_zero, Finset.sum_const_zero, add_zero, mul_one]; ring
theorem nu_is : S.F.nu (Fin.cons t 0) * bulk A t S = ∑ j, Sum A t fun e => (K j).m (place e) * (K j).f := by
  have a := law_still oJ hA hK M ht (g := cY fun _ => 1) (fun z _ => contDiffAt_const) (fun _ _ => rfl) fun _ => rfl
  have m : ∑ j, Sum A t (Mt K S j (cY fun _ => 1)) = ∑ j, Sum A t fun e => (K j).m (place e) * (K j).f := Finset.sum_congr rfl fun j _ => Sum_congr fun e _ => by simp [Mt, cY, sq]
  rw [← m, ← a]
  show _ * Sum A t S.root = _
  rw [← Sum_mul]
  refine Sum_congr fun e he => ?_
  rw [Gd_Y M (by rwa [he]) (differentiableAt_const _), ← one_place (f := S.F.nu) (fun z hz => (M.even.1 z (by rwa [hz])).differentiableAt (by simp)) (fun z hz i => nu_even oJ hA hK M (by rwa [hz]) i) he]
  simp only [D_num, mul_zero, Finset.sum_const_zero, zero_add, mul_one]; ring
theorem kp_is : S.kp (Fin.cons t 0) * bulk A t S = Sum A t fun e => S.root e * S.N e * deriv (fun m => Wr w.c (w.thr m) (S.p e)) (S.F.mu e) := by
  have J' : ∀ {z : Event}, z 0 = t → z 0 ∈ J := fun h => by rwa [h]
  have a := law_still oJ hA hK M ht (g := cm fun _ => 1) (fun z _ => contDiffAt_const) (fun _ _ => rfl) fun _ => rfl
  have m : ∀ j, Sum A t (Mt K S j (cm fun _ => 1)) = 0 := fun j => by
    have : Mt K S j (cm fun _ => 1) = fun _ => 0 := funext fun z => by simp [Mt, cm, sq]
    rw [this]; unfold Sum; simp
  rw [Finset.sum_eq_zero fun j _ => m j] at a
  have q : ∀ e, e 0 = t → S.root e * S.N e * deriv (fun m => Wr w.c (w.thr m) (S.p e)) (S.F.mu e) = S.root e * S.kp e - Gd w S e (look (cm (fun _ => 1) e, slop (cm fun _ => 1) e)) := fun e he => by
    rw [Gd_m M (J' he) (differentiableAt_const _)]; simp only [D_num, mul_zero, Finset.sum_const_zero, add_zero, mul_one]; ring
  rw [Sum_congr q, Sum_sub (f := fun e => S.root e * S.kp e) (g := fun e => Gd w S e (look (cm (fun _ => 1) e, slop (cm fun _ => 1) e))) (fun e he => ((root_c2 M (J' he)).continuousAt).mul (kp_c1 M (J' he)).continuousAt) (fun e he => by
    have : (fun e => Gd w S e (look (cm (fun _ => 1) e, slop (cm fun _ => 1) e))) = fun e => Gd w S e ((0, fun _ => 0), (0, fun _ => 0), 0, ((0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0), (1, fun _ => 0)), (0, 0, 0, 0)) := funext fun e => by
      rw [look_cm (differentiableAt_const _)]; simp only [D_num]
    rw [this]; exact (Gd_ca M (J' he)).clm_apply continuousAt_const), a, sub_zero]
  show _ * Sum A t S.root = _
  rw [← Sum_mul]
  refine Sum_congr fun e he => ?_
  rw [← one_place (f := S.kp) (fun z hz => (kp_c1 M (J' hz)).differentiableAt (by simp)) (fun z hz i => kp_even oJ hA hK M (J' hz) i) he]; ring
end eqs
end LCC19
