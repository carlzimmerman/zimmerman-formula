import LCC18_Flat
import LCC15_Flat1
/-! A world made of flat sheets with straight axes: shape, volume and slopes by a, b, r, B and psi. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC18
open LCC1 LCC2 LCC3 LCC13 LCC15
open LCC9 (Glued cube spread)
open LCC10 (Shape Real3 qi up ga L3 Fl sD)

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
section shape
variable (M : Motion w K J A S) (F : Sheets K J S)
include F
lemma th_h (i j : Fin 3) : Thru J fun e => S.h e i j := fun e he => by simp only [← F.shape e he]
lemma th_N : Thru J S.N := F.clock
lemma th_root : Thru J S.root := fun e he => by unfold Story.root; rw [← F.shape e he]
lemma th_q (i j : Fin 3) : Thru J fun e => S.q e i j := fun e he => by unfold Story.q; simp only [← F.shape e he]
lemma th_sD (oJ : IsOpen J) : Thru J (sD S.h) := fun e he => by
  funext c i j; exact (th_h F i j).D oJ c e he
lemma th_p : Thru J S.p := fun e he => by unfold Story.p; rw [← F.shape e he, ← (F.push e he).2.1]
lemma th_Y : Thru J S.Y := fun e he => by unfold Story.Y; rw [← F.clock e he, ← (F.push e he).1]
/-- h, h^ij and sqrt(h) by the three lengths -/
lemma h_diag {e : Event} (he : e 0 ∈ J) : S.h e = fun i j => if i = j then ![S.h e 0 0, S.h e 1 1, S.h e 2 2] i else 0 := by
  funext i j
  by_cases q : i = j
  · subst q; fin_cases i <;> simp
  · rw [F.straight e he i j q, ite_eq_right q]
include M
lemma q_diag {e : Event} (he : e 0 ∈ J) : S.q e = fun i j => if i = j then ![1 / S.h e 0 0, 1 / S.h e 1 1, 1 / S.h e 2 2] i else 0 := by
  have p0 := (h_pos M he 0).ne'; have p1 := (h_pos M he 1).ne'; have p2 := (h_pos M he 2).ne'
  have i1 : (Matrix.of (S.h e))⁻¹ = Matrix.of fun i j => if i = j then ![1 / S.h e 0 0, 1 / S.h e 1 1, 1 / S.h e 2 2] i else 0 := by
    refine Matrix.inv_eq_right_inv ?_
    ext i j
    rw [Matrix.mul_apply]
    simp only [Matrix.of_apply]
    rw [h_diag F he]
    fin_cases i <;> fin_cases j <;> simp [p0, p1, p2]
  funext i j; unfold Story.q LCC10.qi; rw [i1]; rfl
omit M in
lemma det_diag {e : Event} (he : e 0 ∈ J) : (Matrix.of (S.h e)).det = S.h e 0 0 * (S.h e 1 1 * S.h e 2 2) := by
  rw [Matrix.det_fin_three]; simp only [Matrix.of_apply]
  have b := F.straight e he
  rw [b 0 1 (by decide), b 0 2 (by decide), b 1 2 (by decide), b 2 1 (by decide)]; ring
omit F
lemma side_pos {e : Event} (he : e 0 ∈ J) : 0 < side S e := Real.sqrt_pos.2 (Real.sqrt_pos.2 (mul_pos (h_pos M he 1) (h_pos M he 2)))
/-- b^4 = h_22 h_33 -/
lemma side_four {e : Event} (he : e 0 ∈ J) : side S e ^ 4 = S.h e 1 1 * S.h e 2 2 := by
  have p := mul_pos (h_pos M he 1) (h_pos M he 2)
  unfold side
  rw [show ∀ y : ℝ, y ^ 4 = (y ^ 2) ^ 2 from fun y => by ring, Real.sq_sqrt (Real.sqrt_nonneg _), Real.sq_sqrt p.le]
variable (ht : t ∈ J) (x : ℝ)
include ht
lemma La_pos : 0 < La S t x := Real.sqrt_pos.2 (h_pos M (e := pt t x) ht 0)
lemma Lb_pos : 0 < Lb S t x := side_pos M (e := pt t x) ht
lemma Lr_pos : 0 < Lr S t x := div_pos (La_pos M ht x) (Lb_pos M ht x)
lemma LN_pos : 0 < LN S t x := M.N.2 _ ht
lemma La_sq : La S t x ^ 2 = S.h (pt t x) 0 0 := Real.sq_sqrt (h_pos M (e := pt t x) ht 0).le
lemma Lb_four : Lb S t x ^ 4 = S.h (pt t x) 1 1 * S.h (pt t x) 2 2 := side_four M (e := pt t x) ht
lemma La_r : La S t x = Lr S t x * Lb S t x := by unfold Lr; field_simp [(Lb_pos M ht x).ne']
include F
/-- the slice's volume -/
lemma root_flat : S.root (pt t x) = Lr S t x * Lb S t x ^ 3 := by
  have a := La_pos M ht x; have b := Lb_pos M ht x
  unfold Story.root; rw [det_diag F (e := pt t x) ht, ← La_sq M ht, ← Lb_four M ht, show La S t x ^ 2 * Lb S t x ^ 4 = (La S t x * Lb S t x ^ 2) ^ 2 by ring, Real.sqrt_sq (by positivity), La_r M ht]; ring
end shape

/-! ### slopes of the shape -/
section slopes
variable (oJ : IsOpen J) (M : Motion w K J A S) (F : Sheets K J S) (ht : t ∈ J) (x : ℝ)
include oJ F in
/-- no slopes of what is not on the diagonal; none along the sheets -/
lemma sD_flat {e : Event} (he : e 0 ∈ J) : (∀ c i j, i ≠ j → sD S.h e c i j = 0) ∧ ∀ (i : Fin 3), i ≠ 0 → sD S.h e i.succ = 0 := by
  refine ⟨fun c i j n => ?_, fun i hi => ?_⟩
  · have a : (fun z => S.h z i j) =ᶠ[𝓝 e] fun _ => 0 := by filter_upwards [Thru.nearJ oJ he] with z hz using F.straight z hz i j n
    unfold LCC10.sD LCC2.D; rw [a.fderiv_eq, fderiv_const_apply]; rfl
  · funext a b; exact (th_h F a b).side hi he
include oJ M in
/-- log b and psi, near an event, by the two lengths along the sheets -/
lemma log_near {e : Event} (he : e 0 ∈ J) : ((fun z => Real.log (side S z)) =ᶠ[𝓝 e] fun z => (Real.log (S.h z 1 1) + Real.log (S.h z 2 2)) / 4) ∧ wave S =ᶠ[𝓝 e] fun z => (Real.log (S.h z 1 1) - Real.log (S.h z 2 2)) / 4 := by
  constructor <;> filter_upwards [Thru.nearJ oJ he] with z hz
  · have p1 := h_pos M hz 1; have p2 := h_pos M hz 2
    unfold side; rw [Real.log_sqrt (Real.sqrt_nonneg _), Real.log_sqrt (mul_pos p1 p2).le, Real.log_mul p1.ne' p2.ne']; ring
  · have p1 := h_pos M hz 1; have p2 := h_pos M hz 2
    unfold wave; rw [Real.log_div p1.ne' p2.ne']
include oJ M in
/-- they are as smooth as the shape -/
lemma log_c2 {e : Event} (he : e 0 ∈ J) : ContDiffAt ℝ 2 (fun z => Real.log (side S z)) e ∧ ContDiffAt ℝ 2 (wave S) e := by
  have l1 := (M.h2 he 1 1).log (h_pos M he 1).ne'; have l2 := (M.h2 he 2 2).log (h_pos M he 2).ne'
  obtain ⟨a, b⟩ := log_near oJ M he
  exact ⟨((l1.add l2).div_const 4).congr_of_eventuallyEq a, ((l1.sub l2).div_const 4).congr_of_eventuallyEq b⟩
include oJ M in
/-- their slopes -/
lemma log_D {e : Event} (he : e 0 ∈ J) (c : Fin 4) :
    D c (fun z => Real.log (side S z)) e = (sD S.h e c 1 1 / S.h e 1 1 + sD S.h e c 2 2 / S.h e 2 2) / 4 ∧ D c (wave S) e = (sD S.h e c 1 1 / S.h e 1 1 - sD S.h e c 2 2 / S.h e 2 2) / 4 := by
  have h1 := ((M.h2 he 1 1).differentiableAt (by norm_num)).hasFDerivAt.log (h_pos M he 1).ne'
  have h2 := ((M.h2 he 2 2).differentiableAt (by norm_num)).hasFDerivAt.log (h_pos M he 2).ne'
  obtain ⟨a, b⟩ := log_near oJ M he
  have d1 := ((h1.add h2).mul_const (4⁻¹ : ℝ)).congr_of_eventuallyEq (a.trans (.of_eq (funext fun z => div_eq_mul_inv _ _)))
  have d2 := ((h1.sub h2).mul_const (4⁻¹ : ℝ)).congr_of_eventuallyEq (b.trans (.of_eq (funext fun z => div_eq_mul_inv _ _)))
  unfold LCC10.sD LCC2.D
  rw [d1.fderiv, d2.fderiv]
  constructor <;> simp <;> ring
include oJ M ht
lemma LB_der : HasDerivAt (LB S t) (D 1 (fun z => Real.log (side S z)) (pt t x)) x := der_x ((log_c2 oJ M (e := pt t x) ht).1.differentiableAt (by norm_num))
lemma Lz_der : HasDerivAt (Lz S t) (D 1 (wave S) (pt t x)) x := der_x ((log_c2 oJ M (e := pt t x) ht).2.differentiableAt (by norm_num))
/-- the two lengths along the sheets slope by B' and psi' -/
lemma sD_B : sD S.h (pt t x) 1 1 1 = 2 * S.h (pt t x) 1 1 * (deriv (LB S t) x + deriv (Lz S t) x) ∧ sD S.h (pt t x) 1 2 2 = 2 * S.h (pt t x) 2 2 * (deriv (LB S t) x - deriv (Lz S t) x) := by
  have p1 := (h_pos M (e := pt t x) ht 1).ne'; have p2 := (h_pos M (e := pt t x) ht 2).ne'
  obtain ⟨a, b⟩ := log_D oJ M (e := pt t x) ht 1
  rw [(LB_der oJ M ht x).deriv, (Lz_der oJ M ht x).deriv, a, b]
  constructor <;> field_simp <;> ring
omit oJ in
lemma LN_der : HasDerivAt (LN S t) (D 1 S.N (pt t x)) x := der_x ((M.N.1 (pt t x) ht).differentiableAt (by norm_num))
end slopes
end LCC18
