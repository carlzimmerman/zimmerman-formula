import LCC4_Metric
/-! The ripple's bending as a table, and Einstein's action by first slopes when one Christoffel table is that of uniform space. -/
open Set Filter Topology
open scoped ContDiff
namespace LCC4
open LCC1 LCC2 LCC3

/-- the ripple's bending -/
def rp (a A C : ℝ) (b : Fin 4 → ℝ) : Tab := fun i j => if i = 0 then (if j = 0 then -(2 * A) else b j) else if j = 0 then b i else if i = j then 2 * a ^ 2 * C else 0
/-- its slopes -/
def rk (a p C : ℝ) (Ad Cd : Fin 4 → ℝ) (bd : Fin 4 → Fin 4 → ℝ) : Slopes := fun c i j =>
  if i = 0 then (if j = 0 then -(2 * Ad c) else bd c j) else if j = 0 then bd c i else if i = j then 2 * a ^ 2 * Cd c + (if c = 0 then 4 * a * p * C else 0) else 0

section
variable (q h : ℝ) (u : Fin 4 → Fin 4 → ℝ) (X Y : Fin 4 → Fin 4 → Fin 4 → ℝ)
lemma tri_left : Tri u (evG 0 q h) Y = q * (∑ b, (u 1 b * Y 1 b 0 + u 2 b * Y 2 b 0 + u 3 b * Y 3 b 0)) + h * (∑ b, u 0 b * (Y 1 b 1 + Y 2 b 2 + Y 3 b 3))
    + h * (∑ b, (u 1 b * Y 0 b 1 + u 2 b * Y 0 b 2 + u 3 b * Y 0 b 3)) - q * (u 1 1 + u 2 2 + u 3 3) * (∑ d, Y d 0 d)
    - h * ((u 0 1 + u 1 0) * (∑ d, Y d 1 d) + (u 0 2 + u 2 0) * (∑ d, Y d 2 d) + (u 0 3 + u 3 0) * (∑ d, Y d 3 d)) := by
  simp only [Tri, Fin.sum_univ_four]; simp [evG]; ring
lemma tri_right : Tri u X (evG 0 q h) = q * (∑ a, (u a 1 * X 1 a 0 + u a 2 * X 2 a 0 + u a 3 * X 3 a 0)) + h * (∑ a, (u a 1 * X 0 a 1 + u a 2 * X 0 a 2 + u a 3 * X 0 a 3))
    + h * (∑ a, u a 0 * (X 1 a 1 + X 2 a 2 + X 3 a 3)) - 3 * h * (∑ a, ∑ b, u a b * X 0 a b) := by
  simp only [Tri, Fin.sum_univ_four]; simp [evG]; ring
lemma tri_diag (d : Fin 4 → ℝ) : Tri (fun i j => if i = j then d i else 0) X Y = ∑ a, d a * ∑ c, ∑ e, (X c a e * Y e a c - X c a a * Y e c e) := by
  simp only [Tri, ite_mul, zero_mul]
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [Finset.sum_eq_single a (fun b _ hb => by simp [hb.symm]) (by simp)]
  simp only [ite_true, Finset.mul_sum, mul_sub, Finset.sum_sub_distrib]
end

end LCC4
