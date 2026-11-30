/-
D4F1 certificate. Lane: is D = 4 forced, and does that make kappa = 1/2 determinate?
(closure_2026_11_30/D4F1_why_four_dimensions). Integer and rational facts behind the words: each forcing argument as a
statement about the integer D, each route's intersection, and the rational values of the D = 4 menu R2.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
-/
import Mathlib

-- F1: polarisations D(D-3)/2 are positive iff D >= 4 (for D >= 3)
theorem F1 (D : ℕ) (h : 3 ≤ D) : 0 < D * (D - 3) ↔ 4 ≤ D := by
  constructor
  · intro hp; by_contra hc; push_neg at hc; interval_cases D <;> simp_all
  · intro h4; exact Nat.mul_pos (by omega) (by omega)

-- F2: the Poisson coupling's D-factor (D-3)/(D-2) is positive iff D >= 4 (for D >= 3)
theorem F2 (D : ℕ) (h : 3 ≤ D) : (0 : ℚ) < ((D : ℚ) - 3) / ((D : ℚ) - 2) ↔ 4 ≤ D := by
  have h2 : (0 : ℚ) < (D : ℚ) - 2 := by
    have : (3 : ℚ) ≤ D := by exact_mod_cast h
    linarith
  rw [div_pos_iff_of_pos_right h2]
  constructor
  · intro hp
    have : (3 : ℚ) < D := by linarith
    have : 3 < D := by exact_mod_cast this
    omega
  · intro h4
    have : (4 : ℚ) ≤ D := by exact_mod_cast h4
    linarith

-- F3: the order-2 Lovelock (Gauss-Bonnet) term is dynamical iff D > 4
theorem F3 (D : ℕ) : ¬ (D > 2 * 2) ↔ D ≤ 4 := by omega

-- F4: force exponent m = D - 2; circular orbits stable iff m < 3
theorem F4 (D : ℕ) (h : 3 ≤ D) : D - 2 < 3 ↔ D ≤ 4 := by omega

-- F5: deep law g^2 = a0 g_N with g_N ~ r^-(D-2): g ~ r^-(D-2)/2 equals 1/r iff D = 4
theorem F5 (D : ℕ) (h : 2 ≤ D) : ((D : ℚ) - 2) / 2 = 1 ↔ D = 4 := by
  constructor
  · intro e
    have : (D : ℚ) = 4 := by linarith
    exact_mod_cast this
  · intro e; subst e; norm_num

-- F7: the gauge coupling's dimension exponent D - 4 vanishes iff D = 4
theorem F7 (D : ℤ) : D - 4 = 0 ↔ D = 4 := by omega

-- routes: a lower bound D >= 4 and an upper bound D <= 4 force D = 4
theorem route (D : ℕ) (lo : 4 ≤ D) (up : D ≤ 4) : D = 4 := by omega

-- F6 + F4: D - 1 odd and >= 3, and D <= 4, force D = 4
theorem route_F6F4 (D : ℕ) (odd : (D - 1) % 2 = 1) (big : 3 ≤ D - 1) (up : D ≤ 4) : D = 4 := by omega

-- Part 2, R2 at D = 4: the rational members of the menu (V1 = 1, V2 = 1/2) differ, so R2 is not determinate
theorem R2_V2 : ((4 : ℚ) - 3) / 2 * 1 = 1 / 2 := by norm_num
theorem R2_menu : (1 : ℚ) ≠ 1 / 2 := by norm_num

-- TW3: at D = 5 the Tangherlini factor is 1, not 1/2
theorem tw3 : ((5 : ℚ) - 3) / 2 ≠ 1 / 2 := by norm_num
