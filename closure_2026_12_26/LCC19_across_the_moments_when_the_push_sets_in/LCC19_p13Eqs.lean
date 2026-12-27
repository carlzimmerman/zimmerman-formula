import LCC13_Eqs
import LCC19_Statement
import LCC19_p13Even
import LCC19_p13Motion
/-! For the wider class of motions: what LCC13_Eqs proves of a motion, changed in 1 place where the wider class asks for it. What the action says on a slice, test by test: the even numbers, the push, charge, energy. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC19
open LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (Glued cube slab door)
open LCC10 hiding Same Bump Gd cP cX vec_sum
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k} {t : ℝ}
section eqs
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S)
include oJ hA hK M
/-- changes that leave the shape alone -/
lemma law_still (ht : t ∈ J) {g : Event → Fld} (hg : ∀ e, e 0 ∈ J → ContDiffAt ℝ 1 g e) (gg : Glued A g) (g0 : ∀ e, (g e).1.2 = 0) :
    Sum A t (fun e => Gd w S e (look (g e, slop g e))) = ∑ j, Sum A t (Mt K S j g) := by
  have a := law_told oJ hA hK M ht hg gg
  have z : (fun t => Sum A t fun e => Gd w S e (look (0, Pi.single 0 (g e)))) = fun _ => 0 := funext fun s => by
    have : (fun e => Gd w S e (look (0, Pi.single 0 (g e)))) = fun _ => 0 := funext fun e => by rw [look_calm (g0 e), map_zero]
    rw [this]; unfold Sum; simp
  rw [z] at a
  have := a.unique (hasDerivAt_const t (0 : ℝ)); linarith
omit oJ hA hK in
/-- a slope of the action that is zero against every test is zero -/
lemma by_quiet (hA : 0 < A) (ht : t ∈ J) {F : Event → ℝ} (δ : Jets) (h : ∀ e, e 0 = t → F e = Gd w S e δ)
    (z : ∀ φ : Event → ℝ, ContDiff ℝ ∞ φ → Glued A φ → Sum A t (fun e => φ e * F e) = 0) : ∀ e, e 0 = t → F e = 0 := by
  have a := quiet hA (t := t) (f := fun e => Gd w S e δ) (fun e he => (Gd_ca M (by rwa [he])).clm_apply continuousAt_const) ((glue_Gd M).map fun L => L δ) fun φ hφ gφ => by
    rw [← z φ hφ gφ]; exact Sum_congr fun e he => by rw [h e he, mul_comm]
  exact fun e he => by rw [h e he]; exact a e he
lemma four_even {e : Event} (he : e 0 ∈ J) (i : Fin 3) : D i.succ S.kp e = 0 ∧ D i.succ S.F.nu e = 0 ∧ D i.succ S.F.mu e = 0 ∧ D i.succ S.Y e = S.N e * (S.pull w e / S.p e * ∑ l, S.h e i l * S.F.P e l) := by
  have r := (root0 M he).ne'; have n := (M.N.2 e he).ne'
  have J' : ∀ {z : Event}, z 0 = e 0 → z 0 ∈ J := fun h => by rwa [h]
  have dc : ∀ z : Event, DifferentiableAt ℝ (fun _ : Event => (EuclideanSpace.single i 1 : Space)) z := fun z => differentiableAt_const _
  have dv : ∀ {φ : Event → ℝ}, ContDiff ℝ ∞ φ → ∀ z, DifferentiableAt ℝ (fun z => φ z • (EuclideanSpace.single i 1 : Space)) z := fun h z => (vec_c1 h i z).differentiableAt (by simp)
  have one : ∀ F : Fin 3 → ℝ, ∑ m : Fin 3, (EuclideanSpace.single i 1 : Space) m * F m = F i := fun F => by have := vec_sum 1 i F; rwa [one_smul, one_mul] at this
  have hh : ∀ (z : Event) (V : Space), ∑ a, ∑ b, S.h z a b * S.F.P z a * V b = ∑ b, V b * ∑ a, S.h z a b * S.F.P z a := fun z V => by
    rw [Finset.sum_comm]; exact Finset.sum_congr rfl fun b _ => by rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun a _ => by ring
  refine ⟨?_, ?_, ?_, ?_⟩
  · have := by_quiet M hA he (F := fun z => S.root z * D i.succ S.kp z) _ (fun z hz => by rw [← one fun m => D m.succ S.kp z]; exact (Gd_Q M (J' hz) (dc z)).symm.trans (by rw [look_cQ (dc z)])) (fun φ hφ gφ => ?_) e rfl
    · exact (mul_eq_zero.1 this).resolve_left r
    · have a := law_still oJ hA hK M he (g := cQ fun z => φ z • (EuclideanSpace.single i 1 : Space)) (fun z _ => contDiffAt_const.prodMk (contDiffAt_const.prodMk ((contDiffAt_const.prodMk ((vec_c1 hφ i z).prodMk (contDiffAt_const.prodMk contDiffAt_const))).prodMk contDiffAt_const))) ((vec_glue gφ i).map fun v => (0, 0, (0, v, 0, 0), 0)) fun _ => rfl
      have b : ∀ j, Sum A (e 0) (Mt K S j (cQ fun z => φ z • (EuclideanSpace.single i 1 : Space))) = 0 := fun j => by
        have : Mt K S j (cQ fun z => φ z • (EuclideanSpace.single i 1 : Space)) = fun _ => 0 := funext fun z => by simp [Mt, cQ, sq]
        rw [this]; unfold Sum; simp
      rw [Finset.sum_eq_zero fun j _ => b j] at a
      rw [← a]; exact Sum_congr fun z hz => by rw [Gd_Q M (J' hz) (dv hφ z), vec_sum]; ring
  · have := by_quiet M hA he (F := fun z => S.root z * (S.N z * D i.succ S.F.nu z)) _ (fun z hz => by rw [← one fun m => D m.succ S.F.nu z]; exact (Gd_Z M (J' hz) (dc z)).symm.trans (by rw [look_cZ (dc z)])) (fun φ hφ gφ => ?_) e rfl
    · exact (mul_eq_zero.1 ((mul_eq_zero.1 this).resolve_left r)).resolve_left n
    · have a := law_still oJ hA hK M he (g := cZ fun z => φ z • (EuclideanSpace.single i 1 : Space)) (fun z _ => contDiffAt_const.prodMk (contDiffAt_const.prodMk ((contDiffAt_const.prodMk (contDiffAt_const.prodMk ((vec_c1 hφ i z).prodMk contDiffAt_const))).prodMk contDiffAt_const))) ((vec_glue gφ i).map fun v => (0, 0, (0, 0, v, 0), 0)) fun _ => rfl
      have b : ∀ j, Sum A (e 0) (Mt K S j (cZ fun z => φ z • (EuclideanSpace.single i 1 : Space))) = 0 := fun j => by
        have : Mt K S j (cZ fun z => φ z • (EuclideanSpace.single i 1 : Space)) = fun _ => 0 := funext fun z => by simp [Mt, cZ, sq]
        rw [this]; unfold Sum; simp
      rw [Finset.sum_eq_zero fun j _ => b j] at a
      rw [← a]; exact Sum_congr fun z hz => by rw [Gd_Z M (J' hz) (dv hφ z), vec_sum]; ring
  · have := by_quiet M hA he (F := fun z => S.root z * (S.N z * D i.succ S.F.mu z)) _ (fun z hz => by rw [← one fun m => D m.succ S.F.mu z]; exact (Gd_X M (J' hz) (dc z)).symm.trans (by rw [look_cX (dc z)])) (fun φ hφ gφ => ?_) e rfl
    · exact (mul_eq_zero.1 ((mul_eq_zero.1 this).resolve_left r)).resolve_left n
    · have a := law_still oJ hA hK M he (g := cX fun z => φ z • (EuclideanSpace.single i 1 : Space)) (fun z _ => contDiffAt_const.prodMk (contDiffAt_const.prodMk ((contDiffAt_const.prodMk (contDiffAt_const.prodMk (contDiffAt_const.prodMk (vec_c1 hφ i z)))).prodMk contDiffAt_const))) ((vec_glue gφ i).map fun v => (0, 0, (0, 0, 0, v), 0)) fun _ => rfl
      have b : ∀ j, Sum A (e 0) (Mt K S j (cX fun z => φ z • (EuclideanSpace.single i 1 : Space))) = 0 := fun j => by
        have : Mt K S j (cX fun z => φ z • (EuclideanSpace.single i 1 : Space)) = fun _ => 0 := funext fun z => by simp [Mt, cX, sq]
        rw [this]; unfold Sum; simp
      rw [Finset.sum_eq_zero fun j _ => b j] at a
      rw [← a]; exact Sum_congr fun z hz => by rw [Gd_X M (J' hz) (dv hφ z), vec_sum]; ring
  · have sm : ∀ (z : Event), z 0 = e 0 → ∑ a, S.h z a i * S.F.P z a = ∑ l, S.h z i l * S.F.P z l := fun z hz => Finset.sum_congr rfl fun a _ => by rw [M.symm (J' hz) a i]
    have := by_quiet M hA he (F := fun z => S.root z * (D i.succ S.Y z - S.N z * (S.pull w z / S.p z * ∑ l, S.h z i l * S.F.P z l))) _ (fun z hz => by
      have q := Gd_P M (J' hz) (dc z)
      rw [hh, one fun m => D m.succ S.Y z, one fun m => ∑ a, S.h z a m * S.F.P z a, sm z hz] at q
      exact q.symm.trans (by rw [look_cP (dc z)])) (fun φ hφ gφ => ?_) e rfl
    · exact sub_eq_zero.1 ((mul_eq_zero.1 this).resolve_left r)
    · have a := law_still oJ hA hK M he (g := cP fun z => φ z • (EuclideanSpace.single i 1 : Space)) (fun z _ => contDiffAt_const.prodMk (contDiffAt_const.prodMk (((vec_c1 hφ i z).prodMk (contDiffAt_const.prodMk (contDiffAt_const.prodMk contDiffAt_const))).prodMk contDiffAt_const))) ((vec_glue gφ i).map fun v => (0, 0, (v, 0, 0, 0), 0)) fun _ => rfl
      have b : ∀ j, Sum A (e 0) (Mt K S j (cP fun z => φ z • (EuclideanSpace.single i 1 : Space))) = 0 := fun j => by
        have : Mt K S j (cP fun z => φ z • (EuclideanSpace.single i 1 : Space)) = fun _ => 0 := funext fun z => by simp [Mt, cP, sq]
        rw [this]; unfold Sum; simp
      rw [Finset.sum_eq_zero fun j _ => b j] at a
      rw [← a]; exact Sum_congr fun z hz => by rw [Gd_P M (J' hz) (dv hφ z), hh, vec_sum, vec_sum, sm z hz]; ring
/-- nu, N kap, mu are the same all over a slice; the push's potential slopes as the flux pulls -/
theorem nu_even {e : Event} (he : e 0 ∈ J) (i : Fin 3) : D i.succ S.F.nu e = 0 := (four_even oJ hA hK M he i).2.1
theorem kp_even {e : Event} (he : e 0 ∈ J) (i : Fin 3) : D i.succ S.kp e = 0 := (four_even oJ hA hK M he i).1
theorem mu_even {e : Event} (he : e 0 ∈ J) (i : Fin 3) : D i.succ S.F.mu e = 0 := (four_even oJ hA hK M he i).2.2.1
theorem push_eq {e : Event} (he : e 0 ∈ J) (i : Fin 3) : D i.succ S.Y e = S.N e * (S.pull w e / S.p e * ∑ l, S.h e i l * S.F.P e l) := (four_even oJ hA hK M he i).2.2.2
end eqs
end LCC19
