import LCC14_Two
import LCC11_Same
/-! The slice's curvature and the clock's slope when the shape is x^4 times another and the clock's rate is m/x: an exact identity at one place, by first slopes, with nothing left over to sum. -/
open MeasureTheory Set Filter Topology
namespace LCC14
open LCC1 LCC2 LCC3
open LCC10

section
variable {h q : Shape} {p : Fin 3 → ℝ} {g : Fin 3 → Fin 3 → Fin 3 → ℝ}
lemma Hq (H : Inv h q) (hs : ∀ i j, h i j = h j i) (qs : ∀ i j, q i j = q j i) (i k : Fin 3) : q i 0 * h 0 k + q i 1 * h 1 k + q i 2 * h 2 k = if i = k then 1 else 0 := by
  have k1 := H.at k i; rw [show (if i = k then (1 : ℝ) else 0) = if k = i then 1 else 0 by simp only [eq_comm], ← k1, qs i 0, qs i 1, qs i 2, hs 0 k, hs 1 k, hs 2 k]; ring
/-- a slope with its index up -/
def upv (q : Shape) (p : Fin 3 → ℝ) (k : Fin 3) : ℝ := ∑ l, q k l * p l
/-- what x^4 adds to Christoffel's symbols, times x/2 -/
def add4 (h : Shape) (p P : Fin 3 → ℝ) (k i j : Fin 3) : ℝ := p i * (if k = j then 1 else 0) + p j * (if k = i then 1 else 0) - P k * h i j
lemma down (H : Inv h q) (k : Fin 3) : h k 0 * upv q p 0 + h k 1 * upv q p 1 + h k 2 * upv q p 2 = p k := by
  have H00 : h 0 0 * q 0 0 + h 0 1 * q 1 0 + h 0 2 * q 2 0 = 1 := by have := H.at 0 0; simpa using this
  have H01 : h 0 0 * q 0 1 + h 0 1 * q 1 1 + h 0 2 * q 2 1 = 0 := by have := H.at 0 1; simpa using this
  have H02 : h 0 0 * q 0 2 + h 0 1 * q 1 2 + h 0 2 * q 2 2 = 0 := by have := H.at 0 2; simpa using this
  have H10 : h 1 0 * q 0 0 + h 1 1 * q 1 0 + h 1 2 * q 2 0 = 0 := by have := H.at 1 0; simpa using this
  have H11 : h 1 0 * q 0 1 + h 1 1 * q 1 1 + h 1 2 * q 2 1 = 1 := by have := H.at 1 1; simpa using this
  have H12 : h 1 0 * q 0 2 + h 1 1 * q 1 2 + h 1 2 * q 2 2 = 0 := by have := H.at 1 2; simpa using this
  have H20 : h 2 0 * q 0 0 + h 2 1 * q 1 0 + h 2 2 * q 2 0 = 0 := by have := H.at 2 0; simpa using this
  have H21 : h 2 0 * q 0 1 + h 2 1 * q 1 1 + h 2 2 * q 2 1 = 0 := by have := H.at 2 1; simpa using this
  have H22 : h 2 0 * q 0 2 + h 2 1 * q 1 2 + h 2 2 * q 2 2 = 1 := by have := H.at 2 2; simpa using this
  unfold upv; simp only [Fin.sum_univ_three]
  fin_cases k <;> simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk]
  · linear_combination p 0 * H00 + p 1 * H01 + p 2 * H02
  · linear_combination p 0 * H10 + p 1 * H11 + p 2 * H12
  · linear_combination p 0 * H20 + p 1 * H21 + p 2 * H22
lemma add4_t (H : Inv h q) (k : Fin 3) : ∑ l, add4 h p (upv q p) l k l = 3 * p k := by
  have d := down (p := p) H k
  unfold add4; simp only [Fin.sum_univ_three]
  fin_cases k <;> simp at d ⊢ <;> linarith
lemma add4_q (H : Inv h q) (hs : ∀ i j, h i j = h j i) (qs : ∀ i j, q i j = q j i) (k : Fin 3) : ∑ i, ∑ j, q i j * add4 h p (upv q p) k i j = -upv q p k := by
  have H00 : q 0 0 * h 0 0 + q 0 1 * h 1 0 + q 0 2 * h 2 0 = 1 := by have := Hq H hs qs 0 0; simpa using this
  have H01 : q 0 0 * h 0 1 + q 0 1 * h 1 1 + q 0 2 * h 2 1 = 0 := by have := Hq H hs qs 0 1; simpa using this
  have H02 : q 0 0 * h 0 2 + q 0 1 * h 1 2 + q 0 2 * h 2 2 = 0 := by have := Hq H hs qs 0 2; simpa using this
  have H10 : q 1 0 * h 0 0 + q 1 1 * h 1 0 + q 1 2 * h 2 0 = 0 := by have := Hq H hs qs 1 0; simpa using this
  have H11 : q 1 0 * h 0 1 + q 1 1 * h 1 1 + q 1 2 * h 2 1 = 1 := by have := Hq H hs qs 1 1; simpa using this
  have H12 : q 1 0 * h 0 2 + q 1 1 * h 1 2 + q 1 2 * h 2 2 = 0 := by have := Hq H hs qs 1 2; simpa using this
  have H20 : q 2 0 * h 0 0 + q 2 1 * h 1 0 + q 2 2 * h 2 0 = 0 := by have := Hq H hs qs 2 0; simpa using this
  have H21 : q 2 0 * h 0 1 + q 2 1 * h 1 1 + q 2 2 * h 2 1 = 0 := by have := Hq H hs qs 2 1; simpa using this
  have H22 : q 2 0 * h 0 2 + q 2 1 * h 1 2 + q 2 2 * h 2 2 = 1 := by have := Hq H hs qs 2 2; simpa using this
  have e : ∑ i, ∑ j, q i j * (p i * (if k = j then 1 else 0) + p j * (if k = i then 1 else 0)) = 2 * upv q p k := by
    unfold upv; simp only [Fin.sum_univ_three]; rw [qs 1 0, qs 2 0, qs 2 1]; fin_cases k <;> simp [qs 1 0, qs 2 0, qs 2 1] <;> ring
  have t : ∑ i, ∑ j, q i j * h i j = 3 := by
    simp only [Fin.sum_univ_three]; rw [hs 1 0, hs 2 0, hs 2 1]; rw [hs 1 0, hs 2 0] at H00; rw [hs 2 1] at H11
    linear_combination H00 + H11 + H22
  calc _ = ∑ i, ∑ j, q i j * (p i * (if k = j then 1 else 0) + p j * (if k = i then 1 else 0)) - upv q p k * ∑ i, ∑ j, q i j * h i j := by
        unfold add4; rw [Finset.mul_sum, ← Finset.sum_sub_distrib]; refine Finset.sum_congr rfl fun i _ => ?_; rw [Finset.mul_sum, ← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun j _ => by ring
    _ = _ := by rw [e, t]; ring
lemma add4_g (H : Inv h q) (hs : ∀ i j, h i j = h j i) (qs : ∀ i j, q i j = q j i) (gs : ∀ k i j, g k i j = g k j i) :
    ∑ i, ∑ j, ∑ k, ∑ l, q i j * (g k i l * add4 h p (upv q p) l j k) = ∑ k, (∑ i, ∑ j, q i j * g k i j) * p k := by
  have H00 : q 0 0 * h 0 0 + q 0 1 * h 1 0 + q 0 2 * h 2 0 = 1 := by have := Hq H hs qs 0 0; simpa using this
  have H01 : q 0 0 * h 0 1 + q 0 1 * h 1 1 + q 0 2 * h 2 1 = 0 := by have := Hq H hs qs 0 1; simpa using this
  have H02 : q 0 0 * h 0 2 + q 0 1 * h 1 2 + q 0 2 * h 2 2 = 0 := by have := Hq H hs qs 0 2; simpa using this
  have H10 : q 1 0 * h 0 0 + q 1 1 * h 1 0 + q 1 2 * h 2 0 = 0 := by have := Hq H hs qs 1 0; simpa using this
  have H11 : q 1 0 * h 0 1 + q 1 1 * h 1 1 + q 1 2 * h 2 1 = 1 := by have := Hq H hs qs 1 1; simpa using this
  have H12 : q 1 0 * h 0 2 + q 1 1 * h 1 2 + q 1 2 * h 2 2 = 0 := by have := Hq H hs qs 1 2; simpa using this
  have H20 : q 2 0 * h 0 0 + q 2 1 * h 1 0 + q 2 2 * h 2 0 = 0 := by have := Hq H hs qs 2 0; simpa using this
  have H21 : q 2 0 * h 0 1 + q 2 1 * h 1 1 + q 2 2 * h 2 1 = 0 := by have := Hq H hs qs 2 1; simpa using this
  have H22 : q 2 0 * h 0 2 + q 2 1 * h 1 2 + q 2 2 * h 2 2 = 1 := by have := Hq H hs qs 2 2; simpa using this
  have u : ∀ k, upv q p k = q k 0 * p 0 + q k 1 * p 1 + q k 2 * p 2 := fun k => by unfold upv; exact Fin.sum_univ_three _
  have a : ∀ i j, ∑ k, ∑ l, q i j * (g k i l * add4 h p (upv q p) l j k) = q i j * (p j * (∑ k, g k i k) + ∑ k, g k i j * p k) - ∑ k, ∑ l, q i j * h j k * (g k i l * upv q p l) := fun i j => by
    unfold add4; simp only [Fin.sum_univ_three]; fin_cases j <;> simp <;> ring
  simp only [a, Finset.sum_sub_distrib]
  have b : ∑ i, ∑ j, ∑ k, ∑ l, q i j * h j k * (g k i l * upv q p l) = ∑ i, (∑ j, q i j * p j) * ∑ k, g k i k := by
    generalize hP : upv q p = P at *
    have u' : ∀ i, ∑ j, q i j * p j = P i := fun i => by rw [← hP]; rfl
    simp only [u', Fin.sum_univ_three]
    rw [gs 0 1 0, gs 0 2 0, gs 0 2 1, gs 1 1 0, gs 1 2 0, gs 1 2 1, gs 2 1 0, gs 2 2 0, gs 2 2 1]
    linear_combination (g 0 0 0 * P 0 + g 0 0 1 * P 1 + g 0 0 2 * P 2) * H00 + (g 1 0 0 * P 0 + g 1 0 1 * P 1 + g 1 0 2 * P 2) * H01 + (g 2 0 0 * P 0 + g 2 0 1 * P 1 + g 2 0 2 * P 2) * H02 + (g 0 0 1 * P 0 + g 0 1 1 * P 1 + g 0 1 2 * P 2) * H10 + (g 1 0 1 * P 0 + g 1 1 1 * P 1 + g 1 1 2 * P 2) * H11 + (g 2 0 1 * P 0 + g 2 1 1 * P 1 + g 2 1 2 * P 2) * H12 + (g 0 0 2 * P 0 + g 0 1 2 * P 1 + g 0 2 2 * P 2) * H20 + (g 1 0 2 * P 0 + g 1 1 2 * P 1 + g 1 2 2 * P 2) * H21 + (g 2 0 2 * P 0 + g 2 1 2 * P 1 + g 2 2 2 * P 2) * H22
  rw [b]; simp only [Fin.sum_univ_three]; ring

/-- L3 by Christoffel's symbols; what the clock's slope meets -/
def Lg (q : Shape) (g : Fin 3 → Fin 3 → Fin 3 → ℝ) : ℝ := ∑ i, ∑ j, ∑ k, ∑ l, q i j * (g k i l * g l j k - g k i j * g l k l)
def Fg (q : Shape) (g : Fin 3 → Fin 3 → Fin 3 → ℝ) (k : Fin 3) : ℝ := ∑ i, ∑ j, q i j * g k i j - ∑ j, q k j * ∑ l, g l j l
lemma Lg_add (H : Inv h q) (hs : ∀ i j, h i j = h j i) (qs : ∀ i j, q i j = q j i) (gs : ∀ k i j, g k i j = g k j i) (c : ℝ) :
    Lg q (fun k i j => g k i j + c * add4 h p (upv q p) k i j) = Lg q g - c * ∑ k, Fg q g k * p k + 2 * c ^ 2 * ∑ k, upv q p k * p k := by
  set A := add4 h p (upv q p) with hA
  have As : ∀ k i j, A k i j = A k j i := fun k i j => by simp only [hA, add4, hs i j]; ring
  have t := fun k => add4_t (p := p) H k
  have r := fun k => add4_q (p := p) H hs qs k
  have a1 := add4_g (p := p) H hs qs gs
  have a2 := add4_g (p := p) (g := A) H hs qs As
  rw [← hA] at a1 a2; simp only [← hA] at t r
  have a1' : ∑ i, ∑ j, ∑ k, ∑ l, q i j * (A k i l * g l j k) = ∑ k, (∑ i, ∑ j, q i j * g k i j) * p k := by
    rw [← a1, Finset.sum_comm]; refine Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun i _ => ?_
    rw [Finset.sum_comm]; exact Finset.sum_congr rfl fun l _ => Finset.sum_congr rfl fun k _ => by rw [qs i j]; ring
  have b1 : ∑ i, ∑ j, ∑ k, ∑ l, q i j * (g k i j * A l k l) = ∑ k, (∑ i, ∑ j, q i j * g k i j) * (3 * p k) := by
    simp only [← t]; simp only [Fin.sum_univ_three]; ring
  have b2 : ∑ i, ∑ j, ∑ k, ∑ l, q i j * (A k i j * g l k l) = ∑ k, -upv q p k * ∑ l, g l k l := by
    simp only [← r]; simp only [Fin.sum_univ_three]; ring
  have b3 : ∑ i, ∑ j, ∑ k, ∑ l, q i j * (A k i j * A l k l) = ∑ k, -upv q p k * (3 * p k) := by
    simp only [← r, ← t]; simp only [Fin.sum_univ_three]; ring
  have e : Lg q (fun k i j => g k i j + c * A k i j) = Lg q g + c * ((∑ i, ∑ j, ∑ k, ∑ l, q i j * (g k i l * A l j k)) + (∑ i, ∑ j, ∑ k, ∑ l, q i j * (A k i l * g l j k)) - (∑ i, ∑ j, ∑ k, ∑ l, q i j * (g k i j * A l k l)) - ∑ i, ∑ j, ∑ k, ∑ l, q i j * (A k i j * g l k l))
      + c ^ 2 * ((∑ i, ∑ j, ∑ k, ∑ l, q i j * (A k i l * A l j k)) - ∑ i, ∑ j, ∑ k, ∑ l, q i j * (A k i j * A l k l)) := by
    unfold Lg; simp only [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun l _ => by ring
  rw [e, a1, a1', a2, b1, b2, b3]
  have fin : ∑ k, (∑ i, ∑ j, q i j * A k i j) * p k = -∑ k, upv q p k * p k := by simp only [r]; rw [← Finset.sum_neg_distrib]; exact Finset.sum_congr rfl fun k _ => by ring
  rw [fin]
  have sw : ∑ k, (∑ j, q k j * ∑ l, g l j l) * p k = ∑ k, upv q p k * ∑ l, g l k l := by
    unfold upv; simp only [Fin.sum_univ_three]; rw [qs 1 0, qs 2 0, qs 2 1]; ring
  have f : ∑ k, Fg q g k * p k = ∑ k, (∑ i, ∑ j, q i j * g k i j) * p k - ∑ k, upv q p k * ∑ l, g l k l := by
    rw [← sw, ← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun k _ => by unfold Fg; ring
  rw [f]
  have m1 : ∀ x : Fin 3 → ℝ, ∑ k, x k * (3 * p k) = 3 * ∑ k, x k * p k := fun x => by rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun k _ => by ring
  have m2 : ∑ k, -upv q p k * (∑ l, g l k l) = -∑ k, upv q p k * ∑ l, g l k l := by rw [← Finset.sum_neg_distrib]; exact Finset.sum_congr rfl fun k _ => by ring
  have m3 : ∑ k, -upv q p k * (3 * p k) = -(3 * ∑ k, upv q p k * p k) := by rw [Finset.mul_sum, ← Finset.sum_neg_distrib]; exact Finset.sum_congr rfl fun k _ => by ring
  rw [m1, m2, m3]; ring
lemma Fg_add (H : Inv h q) (hs : ∀ i j, h i j = h j i) (qs : ∀ i j, q i j = q j i) (c : ℝ) (k : Fin 3) :
    Fg q (fun k i j => g k i j + c * add4 h p (upv q p) k i j) k = Fg q g k - 4 * c * upv q p k := by
  have t := fun k => add4_t (p := p) H k
  have r := add4_q (p := p) H hs qs k
  have e : Fg q (fun k i j => g k i j + c * add4 h p (upv q p) k i j) k = Fg q g k + c * (∑ i, ∑ j, q i j * add4 h p (upv q p) k i j) - c * ∑ j, q k j * ∑ l, add4 h p (upv q p) l j l := by
    unfold Fg; simp only [Fin.sum_univ_three]; ring
  rw [e, r]; simp only [t]
  have : ∑ j, q k j * (3 * p j) = 3 * upv q p k := by unfold upv; rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun j _ => by ring
  rw [this]; ring
end

/-! ### the shape x^4 h -/
section
variable {h q : Shape} {p dm : Fin 3 → ℝ} {s : Fin 4 → Shape} {x m : ℝ}
lemma L3_g (q : Shape) (s : Fin 4 → Shape) : L3 q s = Lg q (ga q s) := rfl
lemma Fl_g (q : Shape) (s : Fin 4 → Shape) (k : Fin 3) : Fl q s k = Fg q (ga q s) k := rfl
/-- Christoffel's symbols of x^4 h -/
lemma ga4 (H : Inv h q) (hs : ∀ i j, h i j = h j i) (qs : ∀ i j, q i j = q j i) (hx : x ≠ 0) (t : Fin 4 → Shape) (ht : ∀ (i a b : Fin 3), t i.succ a b = 4 * x ^ 3 * p i * h a b + x ^ 4 * s i.succ a b) (k i j : Fin 3) :
    ga (fun a b => (x ^ 4)⁻¹ * q a b) t k i j = ga q s k i j + 2 / x * add4 h p (upv q p) k i j := by
  have H00 : q 0 0 * h 0 0 + q 0 1 * h 1 0 + q 0 2 * h 2 0 = 1 := by have := Hq H hs qs 0 0; simpa using this
  have H01 : q 0 0 * h 0 1 + q 0 1 * h 1 1 + q 0 2 * h 2 1 = 0 := by have := Hq H hs qs 0 1; simpa using this
  have H02 : q 0 0 * h 0 2 + q 0 1 * h 1 2 + q 0 2 * h 2 2 = 0 := by have := Hq H hs qs 0 2; simpa using this
  have H10 : q 1 0 * h 0 0 + q 1 1 * h 1 0 + q 1 2 * h 2 0 = 0 := by have := Hq H hs qs 1 0; simpa using this
  have H11 : q 1 0 * h 0 1 + q 1 1 * h 1 1 + q 1 2 * h 2 1 = 1 := by have := Hq H hs qs 1 1; simpa using this
  have H12 : q 1 0 * h 0 2 + q 1 1 * h 1 2 + q 1 2 * h 2 2 = 0 := by have := Hq H hs qs 1 2; simpa using this
  have H20 : q 2 0 * h 0 0 + q 2 1 * h 1 0 + q 2 2 * h 2 0 = 0 := by have := Hq H hs qs 2 0; simpa using this
  have H21 : q 2 0 * h 0 1 + q 2 1 * h 1 1 + q 2 2 * h 2 1 = 0 := by have := Hq H hs qs 2 1; simpa using this
  have H22 : q 2 0 * h 0 2 + q 2 1 * h 1 2 + q 2 2 * h 2 2 = 1 := by have := Hq H hs qs 2 2; simpa using this
  have e : ga (fun a b => (x ^ 4)⁻¹ * q a b) t k i j = ga q s k i j + 2 / x * (p i * (∑ l, q k l * h l j) + p j * (∑ l, q k l * h l i) - (∑ l, q k l * p l) * h i j) := by
    unfold ga; simp only [ht, Fin.sum_univ_three]; field_simp; ring
  have k1 : ∀ a b : Fin 3, ∑ l, q a l * h l b = if a = b then 1 else 0 := fun a b => by rw [Fin.sum_univ_three]; exact Hq H hs qs a b
  rw [e]; simp only [k1]; rfl
/-- THE IDENTITY: m/x is the clock's rate, dm the slope of m, p that of x -/
theorem conf (H : Inv h q) (hs : ∀ i j, h i j = h j i) (qs : ∀ i j, q i j = q j i) (ss : ∀ c i j, s c i j = s c j i) (hx : x ≠ 0) (t : Fin 4 → Shape) (ht : ∀ (i a b : Fin 3), t i.succ a b = 4 * x ^ 3 * p i * h a b + x ^ 4 * s i.succ a b) :
    x ^ 6 * (m / x * L3 (fun a b => (x ^ 4)⁻¹ * q a b) t - ∑ i, (dm i / x - m * p i / x ^ 2) * Fl (fun a b => (x ^ 4)⁻¹ * q a b) t i)
      = 8 * (∑ i, ∑ j, q i j * p i * dm j) + m * x * L3 q s - ∑ i, (m * p i + x * dm i) * Fl q s i := by
  have g := fun k i j => ga4 (p := p) H hs qs hx t ht k i j
  have gs : ∀ k i j, ga q s k i j = ga q s k j i := fun k i j => by unfold ga; congr 1; refine Finset.sum_congr rfl fun l _ => ?_; rw [ss l.succ i j]; ring
  have a : L3 (fun a b => (x ^ 4)⁻¹ * q a b) t = (x ^ 4)⁻¹ * Lg q (fun k i j => ga q s k i j + 2 / x * add4 h p (upv q p) k i j) := by
    rw [L3_g, ← funext fun k => funext fun i => funext fun j => g k i j]; unfold Lg; simp only [Finset.mul_sum, mul_assoc]
  have b : ∀ k, Fl (fun a b => (x ^ 4)⁻¹ * q a b) t k = (x ^ 4)⁻¹ * Fg q (fun k i j => ga q s k i j + 2 / x * add4 h p (upv q p) k i j) k := fun k => by
    rw [Fl_g, ← funext fun k => funext fun i => funext fun j => g k i j]; unfold Fg; rw [mul_sub]; simp only [Finset.mul_sum, mul_assoc]
  rw [a, Lg_add H hs qs gs]; simp only [b, Fg_add (g := ga q s) H hs qs]
  rw [L3_g]; simp only [Fl_g]
  have e : ∑ i, ∑ j, q i j * p i * dm j = ∑ j, upv q p j * dm j := by unfold upv; simp only [Fin.sum_univ_three]; rw [qs 1 0, qs 2 0, qs 2 1]; ring
  rw [e]
  generalize Lg q (ga q s) = L
  generalize Fg q (ga q s) = F
  generalize upv q p = P
  simp only [Fin.sum_univ_three]; field_simp; ring
end
end LCC14
