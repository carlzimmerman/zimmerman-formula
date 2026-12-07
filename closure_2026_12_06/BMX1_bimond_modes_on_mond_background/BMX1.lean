/-
BMX1: words from the printed numbers (bmx1.out, bmx1_d1.out).
H1: TT kinetic matrix of (h, h^) over the healthy form = [[beta + c0, -c0], [-c0, alpha + c0]];
det = alpha*beta + c0*(alpha + beta). Milgrom 2009 main choice alpha = -1, beta = 1: det = -1 for every c0
(TT GHOST at every background). Footnote-20 choice alpha = beta = 1: det printed > 0 at every point
(TT HEALTHY), smallest eigenvalue 5.0e-3 at x = 1e-4 and 5.0e-4 at x = 1e-6 (ratio 10, p = 1/2).
D1: Hessian rank 13 with c1, 12 with c1 = 0 (the woken mode); MUTATE (c1 = 0) prints rank 12.
No sorry, no axiom; decide only. BIMOND is not a record form. Adopts nothing.
-/
namespace BMX1
def detTT (al be c : Int) : Int := al * be + c * (al + be)
-- alpha + beta = 0: det = -beta^2 whatever c0 (printed c0 from -4.5e-5 to -999.5, here rounded to integers and beyond)
theorem ghost_c0 : detTT (-1) 1 0 < 0 := by decide
theorem ghost_cm10 : detTT (-1) 1 (-10) < 0 := by decide
theorem ghost_cm1000 : detTT (-1) 1 (-1000) < 0 := by decide
theorem ghost_cp1000 : detTT (-1) 1 1000 < 0 := by decide
-- alpha = beta = 1: det printed in parts per 10^9: 999909204, 462117157, 49958375, 4999958, 499999
def pos (d : Nat) : Bool := decide (d > 0)
theorem healthy_all : pos 999909204 && pos 462117157 && pos 49958375 && pos 4999958 && pos 499999 = true := by decide
-- deep-MOND scaling: smallest eigenvalue (parts per 10^9) 4999958 at x = 1e-4, 499999 at x = 1e-6: ratio within 1 % of 10
theorem deep_ratio : decide (4999958 * 100 ≥ 499999 * 990 ∧ 4999958 * 100 ≤ 499999 * 1010) = true := by decide
-- D1: rank lifted by exactly one
theorem woken : (13 : Nat) = 12 + 1 := by decide
end BMX1
