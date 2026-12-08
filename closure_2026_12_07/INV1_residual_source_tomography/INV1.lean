/- INV1: word logic on the printed numbers (inv1.out), as integer instances. Adopts nothing. kappa = 1/2 and 5.41 FITTED.
Scales: sd and gaps in 1e-3 dex (lines 300 / 250); fractions as counts (a3: 3 n_noninner >= 2 n_q; b1: 10 n_pos >= 9 n_b);
K1 / K2 medians in 1e-4 (lines 1000 / 2500); K3 in 1e-6 (line 1000). -/
namespace INV1
-- controls, canonical / alt
theorem K1_can : (585 : Nat) ≤ 1000 := by decide
theorem K1_alt : (59 : Nat) ≤ 1000 := by decide
theorem K2 : (6313 : Nat) ≥ 2500 := by decide
theorem K3_can : (12 : Nat) ≤ 1000 := by decide
theorem K3_alt : (37 : Nat) ≤ 1000 := by decide
-- reading (a): canonical a1 1.277, a2 2.501, a3 2/19; alt a1 1.256, a2 2.435, a3 2/19
def A (a1 a2 nn nq : Nat) : Bool := decide (a1 ≤ 300) && decide (a2 ≤ 300) && decide (3 * nn ≥ 2 * nq)
theorem a_can : A 1277 2501 2 19 = false := by decide
theorem a_alt : A 1256 2435 2 19 = false := by decide
-- reading (b): canonical b1 19/19, b2 0.454, b3 0.338; alt b1 18/19, b2 0.450, b3 0.493
def B (np nb b2 b3 : Nat) : Bool := decide (10 * np ≥ 9 * nb) && decide (b2 ≤ 250) && decide (b3 ≤ 250)
theorem b_can : B 19 19 454 338 = false := by decide
theorem b_alt : B 18 19 450 493 = false := by decide
theorem b1_can_holds : 10 * 19 ≥ 9 * 19 := by decide
theorem b1_alt_holds : 10 * 18 ≥ 9 * 19 := by decide
-- final word: neither reading holds -> (c) NEITHER, both footings
def word (a b : Bool) : Nat := if a && b then 3 else if a then 1 else if b then 2 else 0
theorem final_can : word (A 1277 2501 2 19) (B 19 19 454 338) = 0 := by decide
theorem final_alt : word (A 1256 2435 2 19) (B 18 19 450 493) = 0 := by decide
-- information (not graded): X-COP alone, sd log K 0.104 / 0.116 dex would sit under the 0.25 line
theorem xcop_only_can : (104 : Nat) ≤ 250 := by decide
theorem xcop_only_alt : (116 : Nat) ≤ 250 := by decide
-- GRN1 K7 Gauss: |grainy/smooth - 1| in the 10 Mpc sphere 8e-5 (units 1e-6: 80) <= 1 % (10000), all three a0
theorem K7 : (80 : Nat) ≤ 10000 := by decide
-- GRN1 information: grainy gain in a 300 kpc cylinder at most 0.668 % (668 in 1e-5) < 10 % (10000)
theorem grain_small : (668 : Nat) < 10000 := by decide
end INV1
