import LCC13_B4
/-! How fast the slice's own curvature by first slopes, and what the clock's slope meets, part: the algebra, and the two twins. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13.Lim
set_option linter.unusedVariables false
open LCC1 LCC2 LCC3
open LCC4 (D_near emb along_emb spot_emb emb_norm)
open LCC9 (Glued cube cube_compact door)
open LCC10 hiding Same Bump
open LCC11 (hold hold_self hold_cd hold_s hold_0)

section alg
variable {q h : Shape} {T V : Fin 3 → ℝ} {g : Fin 3 → Fin 3 → Fin 3 → ℝ}
/-- how ga changes when h grows by 2 tau h -/
def cg (h : Shape) (T V : Fin 3 → ℝ) (k i j : Fin 3) : ℝ := (if k = j then T i else 0) + (if k = i then T j else 0) - h i j * V k
lemma alg_ga (H : ∀ i j, ∑ l, q i l * h l j = if i = j then 1 else 0) (hs : ∀ i j, h i j = h j i) (hV : ∀ k, V k = ∑ l, q k l * T l) (s : Fin 4 → Shape) (τ : ℝ) (k i j : Fin 3) :
    1 / 2 * ∑ l, (-2 * τ * q k l * (s i.succ l j + s j.succ l i - s l.succ i j) + q k l * (2 * (T i * h l j + τ * s i.succ l j) + 2 * (T j * h l i + τ * s j.succ l i) - 2 * (T l * h i j + τ * s l.succ i j))) = cg h T V k i j := by
  have a := H k j; have b := H k i; have c := hV k
  have e1 : (if k = j then T i else 0) = T i * (if k = j then 1 else 0) := by split_ifs <;> simp
  have e2 : (if k = i then T j else 0) = T j * (if k = i then 1 else 0) := by split_ifs <;> simp
  unfold cg; rw [e1, e2, ← a, ← b, c]; simp only [Fin.sum_univ_three]; ring
lemma alg_Fl (H : ∀ i j, ∑ l, q i l * h l j = if i = j then 1 else 0) (qs : ∀ i j, q i j = q j i) (hs : ∀ i j, h i j = h j i) (hV : ∀ k, V k = ∑ l, q k l * T l) (hW : ∀ k, ∑ l, h k l * V l = T k) (τ : ℝ) (k : Fin 3) :
    ∑ i, ∑ j, (-2 * τ * q i j * g k i j + q i j * cg h T V k i j) - ∑ j, (-2 * τ * q k j * (∑ l, g l j l) + q k j * ∑ l, cg h T V l j l) = -2 * τ * (∑ i, ∑ j, q i j * g k i j - ∑ j, q k j * ∑ l, g l j l) - 4 * V k := by
  have a : ∑ i, ∑ j, q i j * cg h T V k i j = -V k := by
    have h0 := H 0 0; have h1 := H 1 1; have h2 := H 2 2; have c := hV k; have s0 := qs 0 k; have s1 := qs 1 k; have s2 := qs 2 k
    have e1 : ∑ i, ∑ j, q i j * (if k = j then T i else 0) = V k := by
      rw [c]; refine Finset.sum_congr rfl fun i _ => ?_; simp [qs k i]
    have e2 : ∑ i, ∑ j, q i j * (if k = i then T j else 0) = V k := by
      rw [c, Finset.sum_comm]; refine Finset.sum_congr rfl fun i _ => ?_; simp
    have e3 : ∑ i, ∑ j, q i j * (h i j * V k) = 3 * V k := by
      simp only [Fin.sum_univ_three, Fin.isValue, ite_true] at h0 h1 h2 ⊢
      rw [hs 1 0, hs 2 0, hs 2 1] at *
      linear_combination V k * h0 + V k * h1 + V k * h2
    have e : ∑ i, ∑ j, q i j * cg h T V k i j = ∑ i, ∑ j, q i j * (if k = j then T i else 0) + ∑ i, ∑ j, q i j * (if k = i then T j else 0) - ∑ i, ∑ j, q i j * (h i j * V k) := by
      simp only [← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by unfold cg; ring
    rw [e, e1, e2, e3]; ring
  have b : ∀ j, ∑ l, cg h T V l j l = 3 * T j := fun j => by
    have := hW j; unfold cg; simp only [Finset.sum_sub_distrib, Finset.sum_add_distrib, this]; simp; try ring
  have c := hV k
  simp only [b, Finset.sum_add_distrib, a]
  simp only [Fin.sum_univ_three] at c ⊢
  linear_combination 3 * c
lemma alg_L3 (H : ∀ i j, ∑ l, q i l * h l j = if i = j then 1 else 0) (qs : ∀ i j, q i j = q j i) (hs : ∀ i j, h i j = h j i) (gs : ∀ k i j, g k i j = g k j i) (hV : ∀ k, V k = ∑ l, q k l * T l) (hW : ∀ k, ∑ l, h k l * V l = T k) (τ : ℝ) :
    ∑ i, ∑ j, ∑ k, ∑ l, (-2 * τ * q i j * (g k i l * g l j k - g k i j * g l k l) + q i j * (cg h T V k i l * g l j k + g k i l * cg h T V l j k - (cg h T V k i j * g l k l + g k i j * cg h T V l k l)))
      = -2 * τ * (∑ i, ∑ j, ∑ k, ∑ l, q i j * (g k i l * g l j k - g k i j * g l k l)) - ∑ k, T k * (∑ i, ∑ j, q i j * g k i j - ∑ j, q k j * ∑ l, g l j l) := by
  have b : ∀ k, ∑ l, cg h T V l k l = 3 * T k := fun j => by
    have := hW j; unfold cg; simp only [Finset.sum_sub_distrib, Finset.sum_add_distrib, this]; simp; try ring
  have p1 : ∀ i j, ∑ k, ∑ l, cg h T V k i l * g l j k = T i * (∑ l, g l j l) + ∑ l, T l * g l j i - ∑ k, ∑ l, h i l * V k * g l j k := fun i j => by
    unfold cg; simp only [sub_mul, add_mul, Finset.sum_sub_distrib, Finset.sum_add_distrib, Finset.mul_sum, ite_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ, ite_true]
    congr 2; rw [Finset.sum_comm]; simp
  have p2 : ∀ i j, ∑ k, ∑ l, g k i l * cg h T V l j k = T j * (∑ l, g l i l) + ∑ l, T l * g l i j - ∑ k, ∑ l, h j l * V k * g l i k := fun i j => by
    rw [← p1 j i, Finset.sum_comm]; exact Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun l _ => mul_comm _ _
  have p3 : ∀ i j, ∑ k, ∑ l, cg h T V k i j * g l k l = T i * (∑ l, g l j l) + T j * (∑ l, g l i l) - h i j * ∑ k, V k * ∑ l, g l k l := fun i j => by
    simp only [← Finset.mul_sum]; unfold cg; simp only [sub_mul, add_mul, Finset.sum_sub_distrib, Finset.sum_add_distrib, ite_mul, zero_mul, mul_assoc, ← Finset.mul_sum]; simp
  have p4 : ∀ i j, ∑ k, ∑ l, g k i j * cg h T V l k l = 3 * ∑ k, T k * g k i j := fun i j => by
    simp only [← Finset.mul_sum, b]; rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun k _ => by ring
  have c1 : ∑ j, ∑ i, q j i * (∑ k, ∑ l, h i l * V k * g l j k) = ∑ k, V k * ∑ l, g l k l := by
    have H := H
    simp only [Fin.sum_univ_three] at H ⊢
    have h00 := H 0 0; have h01 := H 0 1; have h02 := H 0 2; have h10 := H 1 0; have h11 := H 1 1; have h12 := H 1 2; have h20 := H 2 0; have h21 := H 2 1; have h22 := H 2 2
    simp only [Fin.isValue, Fin.reduceEq, ite_true, ite_false] at h00 h01 h02 h10 h11 h12 h20 h21 h22
    linear_combination V 0 * g 0 0 0 * h00 + V 0 * g 1 0 0 * h01 + V 0 * g 2 0 0 * h02 + V 1 * g 0 0 1 * h00 + V 1 * g 1 0 1 * h01 + V 1 * g 2 0 1 * h02 + V 2 * g 0 0 2 * h00 + V 2 * g 1 0 2 * h01 + V 2 * g 2 0 2 * h02 + V 0 * g 0 1 0 * h10 + V 0 * g 1 1 0 * h11 + V 0 * g 2 1 0 * h12 + V 1 * g 0 1 1 * h10 + V 1 * g 1 1 1 * h11 + V 1 * g 2 1 1 * h12 + V 2 * g 0 1 2 * h10 + V 2 * g 1 1 2 * h11 + V 2 * g 2 1 2 * h12 + V 0 * g 0 2 0 * h20 + V 0 * g 1 2 0 * h21 + V 0 * g 2 2 0 * h22 + V 1 * g 0 2 1 * h20 + V 1 * g 1 2 1 * h21 + V 1 * g 2 2 1 * h22 + V 2 * g 0 2 2 * h20 + V 2 * g 1 2 2 * h21 + V 2 * g 2 2 2 * h22 + V 0 * gs 0 0 0 + V 1 * gs 0 0 1 + V 2 * gs 0 0 2 + V 0 * gs 1 1 0 + V 1 * gs 1 1 1 + V 2 * gs 1 1 2 + V 0 * gs 2 2 0 + V 1 * gs 2 2 1 + V 2 * gs 2 2 2
  have c2 : ∑ i, ∑ j, q i j * (∑ k, ∑ l, h i l * V k * g l j k) = ∑ k, V k * ∑ l, g l k l := by
    rw [← c1, Finset.sum_comm]; exact Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun i _ => by rw [qs i j]
  have c3 : ∑ i, ∑ j, q i j * h i j = 3 := by
    have : ∀ i, ∑ j, q i j * h i j = 1 := fun i => by have := H i i; rw [ite_eq_left rfl] at this; rw [← this]; exact Finset.sum_congr rfl fun j _ => by rw [hs i j]
    simp only [this]; simp
  have c4 : ∑ k, V k * ∑ l, g l k l = ∑ k, T k * ∑ j, q k j * ∑ l, g l j l := by
    simp only [hV, Finset.sum_mul]; rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun j _ => ?_
    simp only [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by rw [qs i j]; ring
  have c5 : ∀ i j, ∑ l, T l * g l j i = ∑ l, T l * g l i j := fun i j => Finset.sum_congr rfl fun l _ => by rw [gs l i j]
  have c6 : ∑ i, ∑ j, q i j * ∑ l, T l * g l i j = ∑ k, T k * ∑ i, ∑ j, q i j * g k i j := by
    simp only [Fin.sum_univ_three]; ring
  have m : ∀ i j, ∑ k, ∑ l, (-2 * τ * q i j * (g k i l * g l j k - g k i j * g l k l) + q i j * (cg h T V k i l * g l j k + g k i l * cg h T V l j k - (cg h T V k i j * g l k l + g k i j * cg h T V l k l)))
      = -2 * τ * (∑ k, ∑ l, q i j * (g k i l * g l j k - g k i j * g l k l)) - q i j * (∑ l, T l * g l i j) - q i j * (∑ k, ∑ l, h i l * V k * g l j k) - q i j * (∑ k, ∑ l, h j l * V k * g l i k) + q i j * h i j * ∑ k, V k * ∑ l, g l k l := fun i j => by
    have e : ∑ k, ∑ l, (-2 * τ * q i j * (g k i l * g l j k - g k i j * g l k l) + q i j * (cg h T V k i l * g l j k + g k i l * cg h T V l j k - (cg h T V k i j * g l k l + g k i j * cg h T V l k l)))
      = -2 * τ * (∑ k, ∑ l, q i j * (g k i l * g l j k - g k i j * g l k l)) + q i j * (∑ k, ∑ l, cg h T V k i l * g l j k + ∑ k, ∑ l, g k i l * cg h T V l j k - ∑ k, ∑ l, cg h T V k i j * g l k l - ∑ k, ∑ l, g k i j * cg h T V l k l) := by
      simp only [← Finset.sum_add_distrib, ← Finset.sum_sub_distrib, Finset.mul_sum]; exact Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun l _ => by ring
    rw [e, p1, p2, p3, p4, c5]; ring
  have n : ∀ (a b c d : Fin 3 → Fin 3 → ℝ) (x y : ℝ), ∑ i, ∑ j, (x * a i j - b i j - c i j - d i j + q i j * h i j * y) = x * (∑ i, ∑ j, a i j) - ∑ i, ∑ j, b i j - ∑ i, ∑ j, c i j - ∑ i, ∑ j, d i j + (∑ i, ∑ j, q i j * h i j) * y := fun a b c d x y => by
    simp only [Finset.sum_add_distrib, Finset.sum_sub_distrib, Finset.mul_sum, Finset.sum_mul]
  rw [Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => m i j, n, c1, c2, c3, c6]
  simp only [mul_sub, Finset.sum_sub_distrib]; rw [← c4]; ring
end alg

end LCC13.Lim
