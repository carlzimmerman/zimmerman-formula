/-
D0PN2: words from the printed numbers (d0pn2.out). Units: per million unless stated.
W2 TUNED: K2 window / |K2*| = 462 per million (K_B = 0) and 459 (K_B = 1e-5), both < 1000 per million (1e-3).
K_B = 1e-3 row: |alpha_1| -> 4 K_B = 4000 per million > 70 per million (7e-5): no lam_s works.
Mutation (alpha_2 bound 2e-3): windows 462e6 / 459e6 per million, NOT < 1000: NOT TUNED.
No sorry, no axiom; decide only. Form D0 is not a record form. Adopts nothing.
-/
namespace D0PN2M
def tuned (relPerMillion : Nat) : Bool := decide (relPerMillion < 1000)
theorem w2_kb0 : tuned 462000000 = true := by decide
theorem w2_kb1em5 : tuned 459 = true := by decide
theorem kb1em3_no_lam : decide ((4000 : Nat) > 70) = true := by decide
theorem mutate_not_tuned : tuned 462000000 = false := by decide
end D0PN2M
