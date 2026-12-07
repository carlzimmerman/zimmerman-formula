/-
D0PN1: the words re-derived from the printed numbers (d0pn1.out, d0pn1_d1.out) at the Lean point
K_B = 1/10, lambda_s = 1, K_2 = 1. Fractions as (numerator, denominator) with positive denominators.
H2: c2 * alpha_2 -> 1521/551 as c2 -> 0: nonzero, so DIVERGES AS 1/c2.
Scalar: Form D0 alpha_1 = -156/29; Einstein-aether alone at the same c's alpha_1 = -4 K_B = -2/5: they differ.
Bound (information): |alpha_1| = 156/29 against 4e-5 = 1/25000: outside.
D1: at c2 = 0 the aether amplitude goes as v_z^(-1) (power -1 < 0); static G_N/G = 58/19, moving -> 1: a jump.
No sorry, no axiom; `decide` only. Form D0 is not a record form. Adopts nothing.
-/
namespace D0PN1

def nonzero (n : Int) : Bool := decide (n ≠ 0)
def fracNe (a b c d : Int) : Bool := decide (a * d ≠ c * b)
def fracAbsGt (a b c d : Int) : Bool := decide (a.natAbs * d.natAbs > c.natAbs * b.natAbs)
def negPower (p : Int) : Bool := decide (p < 0)

theorem h2_diverges : nonzero 1521 = true := by decide
theorem scalar_changes_alpha1 : fracNe (-156) 29 (-2) 5 = true := by decide
theorem alpha1_outside_bound : fracAbsGt (-156) 29 1 25000 = true := by decide
theorem d1_aether_not_small : negPower (-1) = true := by decide
theorem d1_metric_jumps : fracNe 58 19 1 1 = true := by decide

end D0PN1
