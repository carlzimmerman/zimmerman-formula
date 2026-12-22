import Mathlib

/-!
# LGF1: two galaxies that fall together with their held halos

`b` ordinary matter, `Q` held charge, `M = b + Q`, `N = G/d²`, `h` the clock's far field over a pull that falls as 1/d² (1 = not stiff).
Lean certifies that the conclusions follow from the premises, not that nature uses form B.

1. `action_reaction`: the pulls on the two galaxies are equal and opposite. 2. `closing`: their closing pull. 3. `closing_soft`: with `h = 1` it is made of ordinary matter times a factor.
4. `twice`: equal halo shares: less than twice the ordinary matter's own pull, whatever the halo. 5. `more_halo`: more halo helps, but never past that. 6. `h_le_one`, `h_falls`: a stiffer clock or a larger distance only weakens the push. 7. `edge`: a galaxy at the group's edge still falls inward.
-/

open Real

namespace LGF1

theorem action_reaction (N h b1 Q1 b2 Q2 : ℝ) :
    ((b1 + Q1) * (N * (b2 + Q2)) - Q1 * (N * h * Q2)) - ((b2 + Q2) * (N * (b1 + Q1)) - Q2 * (N * h * Q1)) = 0 := by ring

theorem closing (N h M1 Q1 M2 Q2 a1 a2 : ℝ) (h1 : 0 < M1) (h2 : 0 < M2) (e1 : M1 * a1 = M1 * (N * M2) - Q1 * (N * h * Q2)) (e2 : M2 * a2 = M2 * (N * M1) - Q2 * (N * h * Q1)) :
    a1 + a2 = N * (M1 + M2) * (1 - h * (Q1 * Q2 / (M1 * M2))) := by
  have f1 : a1 = N * M2 - Q1 * (N * h * Q2) / M1 := by field_simp; linarith
  have f2 : a2 = N * M1 - Q2 * (N * h * Q1) / M2 := by field_simp; linarith
  rw [f1, f2]
  field_simp
  ring

theorem closing_soft (b1 b2 m1 m2 : ℝ) (h1 : 0 < b1) (h2 : 0 < b2) (k1 : 0 ≤ m1) (k2 : 0 ≤ m2) :
    (b1 * (1 + m1) + b2 * (1 + m2)) * (1 - 1 * (b1 * m1 * (b2 * m2) / (b1 * (1 + m1) * (b2 * (1 + m2))))) = b1 * (1 + m1 / (1 + m2)) + b2 * (1 + m2 / (1 + m1)) := by
  have p1 : (1 + m1) ≠ 0 := by positivity
  have p2 : (1 + m2) ≠ 0 := by positivity
  field_simp
  ring

theorem twice (b1 b2 m : ℝ) (h1 : 0 < b1) (h2 : 0 < b2) (k : 0 ≤ m) : b1 * (1 + m / (1 + m)) + b2 * (1 + m / (1 + m)) < 2 * (b1 + b2) := by
  have : m / (1 + m) < 1 := by rw [div_lt_one (by linarith)]; linarith
  nlinarith

theorem more_halo (m n : ℝ) (k : 0 ≤ m) (l : m < n) : 1 + m / (1 + m) < 1 + n / (1 + n) := by
  have : m / (1 + m) < n / (1 + n) := by rw [div_lt_div_iff₀ (by linarith) (by linarith)]; nlinarith
  linarith

theorem h_le_one (x : ℝ) : (1 + x) * exp (-x) ≤ 1 := by
  have h : 1 + x ≤ exp x := by linarith [add_one_le_exp x]
  calc (1 + x) * exp (-x) ≤ exp x * exp (-x) := by gcongr
    _ = 1 := by rw [← exp_add]; simp

theorem h_falls (x y : ℝ) (hx : 0 ≤ x) (hxy : x ≤ y) : (1 + y) * exp (-y) ≤ (1 + x) * exp (-x) := by
  have h : y - x + 1 ≤ exp (y - x) := add_one_le_exp (y - x)
  have h2 : 1 + y ≤ (1 + x) * exp (y - x) := by nlinarith
  calc (1 + y) * exp (-y) ≤ (1 + x) * exp (y - x) * exp (-y) := by gcongr
    _ = (1 + x) * exp (-x) := by rw [mul_assoc, ← exp_add]; ring_nf

theorem edge (h q s : ℝ) (h1 : h ≤ 1) (h0 : 0 ≤ h) (q0 : 0 ≤ q) (q1 : q < 1) (s0 : 0 ≤ s) (s1 : s ≤ 1) : 0 < 1 - h * q * s := by
  have a : h * q ≤ q := by nlinarith
  have b : h * q * s ≤ h * q := by nlinarith [mul_nonneg h0 q0]
  linarith

#print axioms action_reaction
#print axioms closing
#print axioms closing_soft
#print axioms twice
#print axioms more_halo
#print axioms h_le_one
#print axioms h_falls
#print axioms edge

end LGF1
