import LCC10_Split
import LCC10_Point
/-! How the slice's curvature terms change when all lengths change by one factor that may differ from place to place. -/
open Finset
namespace LCC13
open LCC1 LCC2 LCC3
open LCC10

section conf
variable {h q : Shape} (H : ∀ i j, ∑ l, h i l * q l j = if i = j then 1 else 0) (hs : ∀ i j, h i j = h j i) (qs : ∀ i j, q i j = q j i)
/-- what the symbols of a slice gain -/
noncomputable def gain (h q : Shape) (f : Fin 3 → ℝ) (k i j : Fin 3) : ℝ := ((if k = j then f i else 0) + (if k = i then f j else 0) - h i j * ∑ l, q k l * f l) / 2
include H hs qs
lemma ga_conf (s : Fin 4 → Shape) (f : Fin 4 → ℝ) (r : ℝ) (k i j : Fin 3) : ga q (fun m a b => s m a b + r * (f m * h a b)) k i j = ga q s k i j + r * gain h q (fun m => f m.succ) k i j := by
  have Q : ∀ j, ∑ l, q k l * h l j = if k = j then 1 else 0 := fun j => by
    rw [← (show (if j = k then (1 : ℝ) else 0) = if k = j then 1 else 0 by simp only [eq_comm]), ← H j k]
    exact Finset.sum_congr rfl fun l _ => by rw [qs k l, hs l j]; ring
  have a : ga q (fun m a b => s m a b + r * (f m * h a b)) k i j = ga q s k i j + r * (((∑ l, q k l * h l j) * f i.succ + (∑ l, q k l * h l i) * f j.succ - h i j * ∑ l, q k l * f l.succ) / 2) := by
    unfold ga; simp only [Fin.sum_univ_three]; ring
  rw [a, Q, Q]; unfold gain; congr 2
  simp only [ite_mul, one_mul, zero_mul]
end conf

/-- the symbols' two traces -/
noncomputable def tT (q : Shape) (G : Fin 3 → Shape) (k : Fin 3) : ℝ := ∑ i, ∑ j, q i j * G k i j
noncomputable def tV (G : Fin 3 → Shape) (k : Fin 3) : ℝ := ∑ l, G l k l
noncomputable def two (q : Shape) (G G' : Fin 3 → Shape) : ℝ := ∑ i, ∑ j, ∑ k, ∑ l, q i j * (G k i l * G' l j k - G k i j * G' l k l)
lemma L3_two (q : Shape) (s : Fin 4 → Shape) : L3 q s = two q (ga q s) (ga q s) := rfl
lemma Fl_two (q : Shape) (s : Fin 4 → Shape) (k : Fin 3) : Fl q s k = tT q (ga q s) k - ∑ j, q k j * tV (ga q s) j := rfl

section conf
variable {h q : Shape} (H : ∀ i j, ∑ l, h i l * q l j = if i = j then 1 else 0) (hs : ∀ i j, h i j = h j i) (qs : ∀ i j, q i j = q j i) {G : Fin 3 → Shape} (Gs : ∀ k i j, G k i j = G k j i) (f : Fin 3 → ℝ)
include H
lemma tr3 (qs : ∀ i j, q i j = q j i) : ∑ i, ∑ j, q i j * h i j = 3 := by
  have : ∀ i, ∑ j, q i j * h i j = 1 := fun i => by rw [← (H i i).trans (ite_eq_left rfl)]; exact Finset.sum_congr rfl fun j _ => by rw [qs i j]; ring
  simp only [this]; simp
include qs
lemma tT_gain (k : Fin 3) : tT q (gain h q f) k = -(∑ l, q k l * f l) / 2 := by
  have a : tT q (gain h q f) k = ((∑ i, ∑ j, q i j * (if k = j then f i else 0)) + (∑ i, ∑ j, q i j * (if k = i then f j else 0)) - (∑ i, ∑ j, q i j * h i j) * ∑ l, q k l * f l) / 2 := by
    unfold tT gain; rw [Finset.sum_mul, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib, Finset.sum_div]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Finset.sum_mul, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib, Finset.sum_div]
    exact Finset.sum_congr rfl fun j _ => by ring
  have b : ∑ i, ∑ j, q i j * (if k = j then f i else 0) = ∑ l, q k l * f l := Finset.sum_congr rfl fun i _ => by simp [qs i k]
  have c : ∑ i, ∑ j, q i j * (if k = i then f j else 0) = ∑ l, q k l * f l := by rw [Finset.sum_comm]; exact Finset.sum_congr rfl fun i _ => by simp
  rw [a, b, c, tr3 H qs]; ring
omit qs in
lemma tV_gain (k : Fin 3) : tV (gain h q f) k = 3 / 2 * f k := by
  have b : ∑ l, h k l * ∑ m, q l m * f m = f k := by
    simp only [Finset.mul_sum]; rw [Finset.sum_comm]
    have : ∀ m, ∑ l, h k l * (q l m * f m) = (if k = m then 1 else 0) * f m := fun m => by rw [← H k m, Finset.sum_mul]; exact Finset.sum_congr rfl fun l _ => by ring
    simp [this]
  have a : tV (gain h q f) k = ((∑ l : Fin 3, if l = l then f k else 0) + (∑ l : Fin 3, if l = k then f l else 0) - ∑ l, h k l * ∑ m, q l m * f m) / 2 := by
    unfold tV gain; rw [← Finset.sum_add_distrib, ← Finset.sum_sub_distrib, Finset.sum_div]
  rw [a, b]; simp; ring
include hs Gs
lemma cross : two q (gain h q f) G + two q G (gain h q f) = -(∑ k, f k * (tT q G k - ∑ j, q k j * tV G j)) / 2 := by
  -- the pieces: with F^k = q^kl f_l
  set F : Fin 3 → ℝ := fun k => ∑ l, q k l * f l with hF
  have p1 : ∀ X Y : Fin 3 → Shape, two q X Y = (∑ i, ∑ j, ∑ k, ∑ l, q i j * (X k i l * Y l j k)) - ∑ k, tT q X k * tV Y k := fun X Y => by
    unfold two tT tV; simp only [Fin.sum_univ_three]; ring
  have key : ∀ j l, ∑ i, q i j * h i l = if j = l then 1 else 0 := fun j l => by
    rw [show (if j = l then (1 : ℝ) else 0) = if l = j then 1 else 0 by simp only [eq_comm], ← H l j]
    exact Finset.sum_congr rfl fun i _ => by rw [hs l i]; ring
  have a1 : (∑ i, ∑ j, ∑ k, ∑ l, q i j * ((if k = l then f i else 0) * G l j k)) = ∑ j, F j * tV G j := by
    have : ∀ j, F j = ∑ i, q i j * f i := fun j => Finset.sum_congr rfl fun i _ => by rw [qs j i]
    simp only [this]; unfold tV; simp only [Fin.sum_univ_three]; simp; ring
  have a2 : (∑ i, ∑ j, ∑ k, ∑ l, q i j * ((if k = i then f l else 0) * G l j k)) = ∑ l, f l * tT q G l := by
    have : ∀ l, tT q G l = ∑ i, ∑ j, q i j * G l j i := fun l => Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by rw [Gs l i j]
    simp only [this]; simp only [Fin.sum_univ_three]; simp; ring
  have a3 : (∑ i, ∑ j, ∑ k, ∑ l, q i j * (h i l * F k * G l j k)) = ∑ j, F j * tV G j := by
    have e : (∑ i, ∑ j, ∑ k, ∑ l, q i j * (h i l * F k * G l j k)) = ∑ j, ∑ k, ∑ l, (∑ i, q i j * h i l) * (F k * G l j k) := by simp only [Fin.sum_univ_three]; ring
    rw [e]; simp only [key]
    have : ∀ j, tV G j = ∑ l, G l l j := fun j => Finset.sum_congr rfl fun l _ => Gs l j l
    simp only [this]; simp only [Fin.sum_univ_three]; simp; ring
  have b1 : (∑ i, ∑ j, ∑ k, ∑ l, q i j * (G k i l * (if l = k then f j else 0))) = ∑ j, F j * tV G j := by
    unfold tV; simp only [hF, Fin.sum_univ_three]; simp; ring
  have b2 : (∑ i, ∑ j, ∑ k, ∑ l, q i j * (G k i l * (if l = j then f k else 0))) = ∑ l, f l * tT q G l := by
    unfold tT; simp only [Fin.sum_univ_three]; simp; ring
  have b3 : (∑ i, ∑ j, ∑ k, ∑ l, q i j * (G k i l * (h j k * F l))) = ∑ j, F j * tV G j := by
    have key' : ∀ i k, ∑ j, q i j * h j k = if i = k then 1 else 0 := fun i k => by rw [← key i k]; exact Finset.sum_congr rfl fun j _ => by rw [qs i j]
    have e : (∑ i, ∑ j, ∑ k, ∑ l, q i j * (G k i l * (h j k * F l))) = ∑ i, ∑ k, ∑ l, (∑ j, q i j * h j k) * (F l * G k i l) := by simp only [Fin.sum_univ_three]; ring
    rw [e]; simp only [key']
    have : ∀ j, tV G j = ∑ l, G l l j := fun j => Finset.sum_congr rfl fun l _ => Gs l j l
    simp only [this]; simp only [Fin.sum_univ_three]; simp; ring
  have c1 : (∑ i, ∑ j, ∑ k, ∑ l, q i j * (gain h q f k i l * G l j k)) = (∑ l, f l * tT q G l) / 2 := by
    have : (∑ i, ∑ j, ∑ k, ∑ l, q i j * (gain h q f k i l * G l j k)) = ((∑ i, ∑ j, ∑ k, ∑ l, q i j * ((if k = l then f i else 0) * G l j k)) + (∑ i, ∑ j, ∑ k, ∑ l, q i j * ((if k = i then f l else 0) * G l j k)) - (∑ i, ∑ j, ∑ k, ∑ l, q i j * (h i l * F k * G l j k))) / 2 := by
      simp only [← Finset.sum_add_distrib, ← Finset.sum_sub_distrib, Finset.sum_div]
      refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun l _ => ?_
      unfold gain; ring
    rw [this, a1, a2, a3]; ring
  have c2 : (∑ i, ∑ j, ∑ k, ∑ l, q i j * (G k i l * gain h q f l j k)) = (∑ l, f l * tT q G l) / 2 := by
    have : (∑ i, ∑ j, ∑ k, ∑ l, q i j * (G k i l * gain h q f l j k)) = ((∑ i, ∑ j, ∑ k, ∑ l, q i j * (G k i l * (if l = k then f j else 0))) + (∑ i, ∑ j, ∑ k, ∑ l, q i j * (G k i l * (if l = j then f k else 0))) - (∑ i, ∑ j, ∑ k, ∑ l, q i j * (G k i l * (h j k * F l)))) / 2 := by
      simp only [← Finset.sum_add_distrib, ← Finset.sum_sub_distrib, Finset.sum_div]
      refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun l _ => ?_
      unfold gain; ring
    rw [this, b1, b2, b3]; ring
  have d : ∑ k, f k * ∑ j, q k j * tV G j = ∑ j, F j * tV G j := by
    have : ∀ j, F j = ∑ i, q i j * f i := fun j => Finset.sum_congr rfl fun i _ => by rw [qs j i]
    simp only [this, Fin.sum_univ_three]; ring
  rw [p1, p1, c1, c2]
  simp only [tT_gain H qs, tV_gain H, mul_sub, Finset.sum_sub_distrib, d]
  have g : ∀ k, ∑ l, q k l * f l = F k := fun _ => rfl
  simp only [g]
  simp only [Fin.sum_univ_three]
  ring

end conf
section conf
variable {h q : Shape} (H : ∀ i j, ∑ l, h i l * q l j = if i = j then 1 else 0) (hs : ∀ i j, h i j = h j i) (qs : ∀ i j, q i j = q j i)
include H hs qs
/-- how the slice's curvature terms change when lengths change by one factor, the factor's slopes alone -/
theorem L3_conf (s : Fin 4 → Shape) (ss : ∀ c i j, s c i j = s c j i) (f : Fin 4 → ℝ) (r : ℝ) :
    L3 q (fun m a b => s m a b + r * (f m * h a b)) = L3 q s + r * (-(∑ k : Fin 3, f k.succ * Fl q s k) / 2) + r ^ 2 * two q (gain h q fun m => f m.succ) (gain h q fun m => f m.succ) := by
  have Gs : ∀ k i j, ga q s k i j = ga q s k j i := fun k i j => by
    unfold ga; congr 1; refine Finset.sum_congr rfl fun l _ => ?_; rw [ss l.succ i j]; ring
  have e : ga q (fun m a b => s m a b + r * (f m * h a b)) = fun k i j => ga q s k i j + r * gain h q (fun m => f m.succ) k i j := by
    funext k i j; exact ga_conf H hs qs s f r k i j
  have c := cross H hs qs Gs fun m => f m.succ
  have b : ∀ X Y : Fin 3 → Shape, two q (fun k i j => X k i j + r * Y k i j) (fun k i j => X k i j + r * Y k i j) = two q X X + r * (two q Y X + two q X Y) + r ^ 2 * two q Y Y := fun X Y => by
    unfold two; simp only [Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun l _ => ?_
    ring
  rw [L3_two, e, b, c]; rfl
theorem Fl_conf (s : Fin 4 → Shape) (f : Fin 4 → ℝ) (r : ℝ) (k : Fin 3) :
    Fl q (fun m a b => s m a b + r * (f m * h a b)) k = Fl q s k - r * (2 * ∑ l : Fin 3, q k l * f l.succ) := by
  have e : ga q (fun m a b => s m a b + r * (f m * h a b)) = fun k i j => ga q s k i j + r * gain h q (fun m => f m.succ) k i j := by
    funext k i j; exact ga_conf H hs qs s f r k i j
  have a : tT q (fun k i j => ga q s k i j + r * gain h q (fun m => f m.succ) k i j) k = tT q (ga q s) k + r * tT q (gain h q fun m => f m.succ) k := by
    unfold tT; simp only [Finset.mul_sum, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring
  have b : ∀ j, tV (fun k i j => ga q s k i j + r * gain h q (fun m => f m.succ) k i j) j = tV (ga q s) j + r * tV (gain h q fun m => f m.succ) j := fun j => by
    unfold tV; simp only [Finset.mul_sum, ← Finset.sum_add_distrib]
  rw [Fl_two, e, a, Fl_two, tT_gain H qs]
  simp only [b, tV_gain H, Fin.sum_univ_three]; ring
omit H hs qs in
/-- when all lengths at a place change by one factor -/
lemma L3_scale (q : Shape) (s : Fin 4 → Shape) (a b : ℝ) : L3 (fun i j => a * q i j) (fun m i j => b * s m i j) = a ^ 3 * b ^ 2 * L3 q s := by
  have g : ∀ k i j, ga (fun i j => a * q i j) (fun m i j => b * s m i j) k i j = a * b * ga q s k i j := fun k i j => by
    unfold ga; simp only [Finset.mul_sum]; exact Finset.sum_congr rfl fun l _ => by ring
  unfold L3; simp only [g, Finset.mul_sum]
  exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun l _ => by ring
omit H hs qs in
lemma Fl_scale (q : Shape) (s : Fin 4 → Shape) (a b : ℝ) (k : Fin 3) : Fl (fun i j => a * q i j) (fun m i j => b * s m i j) k = a ^ 2 * b * Fl q s k := by
  have g : ∀ k i j, ga (fun i j => a * q i j) (fun m i j => b * s m i j) k i j = a * b * ga q s k i j := fun k i j => by
    unfold ga; simp only [Finset.mul_sum]; exact Finset.sum_congr rfl fun l _ => by ring
  unfold Fl; simp only [g, Fin.sum_univ_three]; ring
end conf
end LCC13
