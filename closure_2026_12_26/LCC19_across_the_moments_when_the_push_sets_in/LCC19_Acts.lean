import LCC19_p18Course
import LCC19_p13Two2
import LCC13_B11
/-! X7: the push acts at the same places in two motions that are one at a moment. The potential is the same all over the slice, so its slopes are; the pull is their size by the clock's rate; and the push acts where the pull is not zero. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC19
open LCC1 LCC2 LCC3
open LCC13
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S S' : Story k}
/-- the pull's square: what the slopes of the potential say of it -/
lemma pull_two (S : Story k) {e : Event} (H : LCC10.Real3 (S.h e)) (u : Fin 3 → ℝ) (hu : ∀ i, u i = S.pull w e / S.p e * S.F.P e i) : bil (S.h e) u u = S.pull w e ^ 2 := by
  have a : bil (S.h e) u u = (S.pull w e / S.p e) ^ 2 * S.p e ^ 2 := by
    rw [p_sq H]; unfold bil; rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun i _ => ?_
    rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun j _ => ?_
    rw [hu, hu]; ring
  rw [a]
  rcases eq_or_ne (S.p e) 0 with h | h
  · have z : S.pull w e = 0 := LCC9.slope_under _ (by rw [h]; exact (LCC9.door_pos _).le)
    rw [z, h]; ring
  · rw [div_pow, div_mul_cancel₀ _ (pow_ne_zero 2 h)]
/-- it acts where it pulls -/
lemma acts_pull (M : Motion w K J A S) (e : Event) : Acts w S e ↔ S.pull w e ≠ 0 := by
  unfold Acts; rw [len_p M]
  exact ⟨fun h => (LCC13.Lim.slope_pos _ h).ne', fun h => not_le.1 fun q => h (LCC9.slope_under _ q)⟩
theorem acts_same (oJ : IsOpen J) (ht : t ∈ J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (M' : Motion w K J A S') (o : LCC15.One w K t S S') {e : Event} (he : e 0 = t) : Acts w S' e ↔ Acts w S e := by
  have hJ : e 0 ∈ J := by rwa [he]
  have H := M.h.2 e hJ
  have n0 := (M.N.2 e hJ).ne'
  have hh := o.look.shape e he
  have yY : ∀ z, z 0 = t → S'.Y z = S.Y z := fun z hz => by unfold Story.Y; rw [o.told.clock z hz, o.told.push z hz]
  have d : ∀ i : Fin 3, D i.succ S'.Y e = D i.succ S.Y e := fun i => D_slice (fun z hz => (Y_c1 M' (by rwa [hz])).differentiableAt (by simp)) (fun z hz => (Y_c1 M (by rwa [hz])).differentiableAt (by simp)) yY i he
  let u : Fin 3 → ℝ := fun i => S.pull w e / S.p e * S.F.P e i
  let u' : Fin 3 → ℝ := fun i => S'.pull w e / S'.p e * S'.F.P e i
  have a : ∀ i, ∑ l, S.h e i l * u' l = ∑ l, S.h e i l * u l := fun i => by
    have h1 := push_eq oJ hA hK M hJ i; have h2 := push_eq oJ hA hK M' hJ i
    rw [d i, h1, o.told.clock e he, hh] at h2
    have h3 := mul_left_cancel₀ n0 h2
    rw [Finset.mul_sum, Finset.mul_sum] at h3
    calc ∑ l, S.h e i l * u' l = ∑ l, S'.pull w e / S'.p e * (S.h e i l * S'.F.P e l) := Finset.sum_congr rfl fun l _ => by simp only [u']; ring
      _ = ∑ l, S.pull w e / S.p e * (S.h e i l * S.F.P e l) := h3.symm
      _ = _ := Finset.sum_congr rfl fun l _ => by simp only [u]; ring
  have sy : ∀ i j, S.h e i j = S.h e j i := LCC10.real_symm H
  have b : ∀ x y : Fin 3 → ℝ, bil (S.h e) x y = ∑ i, y i * ∑ l, S.h e i l * x l := fun x y => by rw [bil_low]; simp only [fun i l => sy l i]
  have e1 : bil (S.h e) u' u' = bil (S.h e) u u := by
    rw [b u' u']; simp only [a]; rw [← b u u', bil_comm sy, b u' u]; simp only [a]; rw [← b u u]
  have p1 := pull_two (w := w) S H u fun i => rfl
  have p2 := pull_two (w := w) S' (by rw [hh]; exact H) u' fun i => rfl
  rw [hh, e1, p1] at p2
  rw [acts_pull M', acts_pull M, not_iff_not]
  constructor
  · intro h; rw [h] at p2; exact pow_eq_zero_iff (two_ne_zero) |>.1 (by rw [p2]; ring)
  · intro h; rw [h] at p2; exact pow_eq_zero_iff (two_ne_zero) |>.1 (by rw [← p2]; ring)
theorem x7 : X7 := by
  refine ⟨fun k w K J A t S S' oJ ht hA hK M M' o e he => acts_same oJ ht hA hK M M' o he, ?_⟩
  intro k w K J A B t S S' oJ cJ ht hA hK hC thr M M' F F' L P W e he
  exact acts_same oJ he hA hK M M' (h1 k w K J A B t S S' oJ cJ ht hA hK hC thr M M' F F' L P W (e 0) he) rfl
end LCC19
#print axioms LCC19.x7
