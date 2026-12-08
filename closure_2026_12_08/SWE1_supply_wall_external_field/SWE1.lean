-- SWE1: the no-go's supply leg (NOGO1 route C2) with the galaxy in the actual external field.
-- Written by swe1_make_lean.py from swe1.json. kappa = 1/2 and 5.41 FITTED. Information only; adopts nothing;
-- changes no gate word. G0b stays FAILS: this certificate covers route C2 only, with the clock taken to stand
-- out to turnaround (rule 6 does not say that), QUMOND's field equation, a uniform field, point-mass baryons.
-- Delivery (route C3) is not touched. Not blind.

-- 1. Closed forms, with the actual field e = p/q (in a0). nu_e = (q+p)/p, e_N = p^2/(q(q+p)).
-- The law nu^2 - nu = 1/e_N, multiplied by p^2:
theorem nu_e_solves_the_law (p q : Nat) : (q + p) * (q + p) = (q + p) * p + q * (q + p) := by
  rw [Nat.mul_add, Nat.mul_comm q (q + p)]; exact Nat.add_comm _ _
-- L_e = -1/(e_N nu_e (2 nu_e - 1)) = -1/(2 + e): e_N nu_e (2 nu_e - 1) = (2q+p)/q, at e = 1/100 and e = 1/50
-- (e_N = 1/10100, nu_e = 101; e_N = 1/2550, nu_e = 51):
theorem L_e_at_1_100 : 101 * (2 * 101 - 1) * 100 = (2 * 100 + 1) * 10100 := by decide
theorem L_e_at_1_50 : 51 * (2 * 51 - 1) * 50 = (2 * 50 + 1) * 2550 := by decide
-- X_tot + 1 = nu_e (1 + L_e/3) = ((q+p)/p) (3(2q+p) - q)/(3(2q+p)) = (q+p)(5q+3p)/(3p(2q+p)):
theorem X_tot_closed_form (p q : Nat) : 3 * (2 * q + p) = (5 * q + 3 * p) + q := by omega

-- 2. Saturated totals against the supply. X_tot(p/q) > a/b reads b (q+p)(5q+3p) > (a+b) 3p(2q+p).
theorem X_tot_at_001_above_supply : 10 * ((100 + 1) * (5 * 100 + 3 * 1)) > (595 + 10) * (3 * 1 * (2 * 100 + 1)) := by decide
theorem X_tot_at_002_below_supply : 100 * ((50 + 1) * (5 * 50 + 3 * 1)) < (5949 + 100) * (3 * 1 * (2 * 50 + 1)) := by decide
-- the saturated e* lies between 0.0139 and 0.0141 (frozen by-hand value 0.0140), and between 0.01398 and 0.01399:
theorem e_star_sat_above_00139 : 10 * ((10000 + 139) * (5 * 10000 + 3 * 139)) > (595 + 10) * (3 * 139 * (2 * 10000 + 139)) := by decide
theorem e_star_sat_below_00141 : 100 * ((10000 + 141) * (5 * 10000 + 3 * 141)) < (5949 + 100) * (3 * 141 * (2 * 10000 + 141)) := by decide
theorem e_star_sat_above_001398 : 10 * ((100000 + 1398) * (5 * 100000 + 3 * 1398)) > (595 + 10) * (3 * 1398 * (2 * 100000 + 1398)) := by decide
theorem e_star_sat_below_001399 : 100 * ((100000 + 1399) * (5 * 100000 + 3 * 1399)) < (5949 + 100) * (3 * 1399 * (2 * 100000 + 1399)) := by decide
-- the Milky Way's actual field, e = 1191/93603 (canonical): the whole halo is above the supply 5949/100
theorem X_tot_at_e_MW_above_supply_canonical : 100 * ((93603 + 1191) * (5 * 93603 + 3 * 1191)) > (5949 + 100) * (3 * 1191 * (2 * 93603 + 1191)) := by decide
-- the Milky Way's actual field, e = 1191/113120 (alt): the whole halo is above the supply 595/10
theorem X_tot_at_e_MW_above_supply_alt : 10 * ((113120 + 1191) * (5 * 113120 + 3 * 1191)) > (595 + 10) * (3 * 1191 * (2 * 113120 + 1191)) := by decide

-- 3. The cells. Q(<x_ta; e) x 1e6 at e = 0.01, e_MW, 0.02 (down, up); B_+(<x_ta; 0.02) x 1e6 (up); e* x 1e9 (down, up).
structure Cell where
  q01dn : Nat
  q01up : Nat
  qmwdn : Nat
  qmwup : Nat
  q02dn : Nat
  q02up : Nat
  bpup : Nat
  esdn : Nat
  esup : Nat
-- 0 = SUPPLY WALL STANDS IN THE ACTUAL FIELD, 1 = REMOVED, 2 = DEPENDS ON THE FIELD
def w1 (n a b c : Nat) : Nat := if a = 0 ∧ b = 0 ∧ c = 0 then 0 else if a = n ∧ b = n ∧ c = n then 1 else 2
def met (xs : Nat) (l : List Nat) : Nat := (l.filter fun v => decide (v ≤ xs)).length
-- [canonical] supply 59490000 (x 1e6); cells in the order of swe1.out (z 0 then 0.3; k 2 then 3; log M_b 9.4, 10.45, 11.5)
def cells_canonical : List Cell := [{ q01dn := 83176702, q01up := 83176703, qmwdn := 65388290, qmwup := 65388291, q02dn := 41581808, q02up := 41581809, bpup := 56019783, esdn := 13985242, esup := 13985243 }, { q01dn := 82873593, q01up := 82873594, qmwdn := 65298463, qmwup := 65298464, q02dn := 41572365, q02up := 41572366, bpup := 52099084, esdn := 13972039, esup := 13972040 }, { q01dn := 81096129, q01up := 81096130, qmwdn := 64826162, qmwup := 64826163, q02dn := 41524691, q02up := 41524692, bpup := 48158585, esdn := 13902015, esup := 13902016 }, { q01dn := 83176702, q01up := 83176703, qmwdn := 65388290, qmwup := 65388291, q02dn := 41581808, q02up := 41581809, bpup := 56019783, esdn := 13985242, esup := 13985243 }, { q01dn := 82873593, q01up := 82873594, qmwdn := 65298463, qmwup := 65298464, q02dn := 41572365, q02up := 41572366, bpup := 52099084, esdn := 13972039, esup := 13972040 }, { q01dn := 81096129, q01up := 81096130, qmwdn := 64826162, qmwup := 64826163, q02dn := 41524691, q02up := 41524692, bpup := 48158585, esdn := 13902015, esup := 13902016 }, { q01dn := 83078406, q01up := 83078407, qmwdn := 65358910, qmwup := 65358911, q02dn := 41578706, q02up := 41578707, bpup := 53974979, esdn := 13980928, esup := 13980929 }, { q01dn := 82344661, q01up := 82344662, qmwdn := 65147474, qmwup := 65147475, q02dn := 41556759, q02up := 41556760, bpup := 50047799, esdn := 13949762, esup := 13949763 }, { q01dn := 75288317, q01up := 75288318, qmwdn := 63937638, qmwup := 63937639, q02dn := 41444837, q02up := 41444838, bpup := 46074142, esdn := 13768159, esup := 13768160 }, { q01dn := 83078406, q01up := 83078407, qmwdn := 65358910, qmwup := 65358911, q02dn := 41578706, q02up := 41578707, bpup := 53974979, esdn := 13980928, esup := 13980929 }, { q01dn := 82344661, q01up := 82344662, qmwdn := 65147474, qmwup := 65147475, q02dn := 41556759, q02up := 41556760, bpup := 50047799, esdn := 13949762, esup := 13949763 }, { q01dn := 75288317, q01up := 75288318, qmwdn := 63937638, qmwup := 63937639, q02dn := 41444837, q02up := 41444838, bpup := 46074142, esdn := 13768159, esup := 13768160 }]
theorem twelve_cells_canonical : cells_canonical.length = 12 := by decide
theorem no_cell_met_at_001_canonical : (cells_canonical.all fun c => decide (59490000 < c.q01dn)) = true := by decide
theorem no_cell_met_at_e_MW_canonical : (cells_canonical.all fun c => decide (59490000 < c.qmwdn)) = true := by decide
theorem every_cell_met_at_002_canonical : (cells_canonical.all fun c => decide (c.q02up ≤ 59490000)) = true := by decide
theorem W1_depends_on_the_field_canonical : w1 cells_canonical.length (met 59490000 (cells_canonical.map (·.q01up))) (met 59490000 (cells_canonical.map (·.qmwup))) (met 59490000 (cells_canonical.map (·.q02up))) = 2 := by decide
theorem W2_non_negative_budget_met_canonical : (cells_canonical.all fun c => !(decide (c.q02up ≤ 59490000)) || decide (c.bpup ≤ 59490000)) = true := by decide
theorem every_e_star_between_00137_and_00140_canonical : (cells_canonical.all fun c => decide (13700000 ≤ c.esdn) && decide (c.esup ≤ 14000000)) = true := by decide
-- [alt] supply 59500000 (x 1e6); cells in the order of swe1.out (z 0 then 0.3; k 2 then 3; log M_b 9.4, 10.45, 11.5)
def cells_alt : List Cell := [{ q01dn := 83200038, q01up := 83200039, qmwdn := 79027312, qmwup := 79027313, q02dn := 41582550, q02up := 41582551, bpup := 56941287, esdn := 13983922, esup := 13983923 }, { q01dn := 82994547, q01up := 82994548, qmwdn := 78868874, qmwup := 78868875, q02dn := 41576090, q02up := 41576091, bpup := 53022135, esdn := 13974918, esup := 13974919 }, { q01dn := 81863074, q01up := 81863075, qmwdn := 78014303, qmwup := 78014304, q02dn := 41543555, q02up := 41543556, bpup := 49089471, esdn := 13928061, esup := 13928062 }, { q01dn := 83200038, q01up := 83200039, qmwdn := 79027312, qmwup := 79027313, q02dn := 41582550, q02up := 41582551, bpup := 56941287, esdn := 13983922, esup := 13983923 }, { q01dn := 82994547, q01up := 82994548, qmwdn := 78868874, qmwup := 78868875, q02dn := 41576090, q02up := 41576091, bpup := 53022135, esdn := 13974918, esup := 13974919 }, { q01dn := 81863074, q01up := 81863075, qmwdn := 78014303, qmwup := 78014304, q02dn := 41543555, q02up := 41543556, bpup := 49089471, esdn := 13928061, esup := 13928062 }, { q01dn := 83133101, q01up := 83133102, qmwdn := 78975612, qmwup := 78975613, q02dn := 41580427, q02up := 41580428, bpup := 54896992, esdn := 13980974, esup := 13980975 }, { q01dn := 82643085, q01up := 82643086, qmwdn := 78599916, qmwup := 78599917, q02dn := 41565426, q02up := 41565427, bpup := 50973411, esdn := 13959844, esup := 13959845 }, { q01dn := 78868511, q01up := 78868512, qmwdn := 76143789, qmwup := 76143790, q02dn := 41489351, q02up := 41489352, bpup := 47018237, esdn := 13843375, esup := 13843376 }, { q01dn := 83133101, q01up := 83133102, qmwdn := 78975612, qmwup := 78975613, q02dn := 41580427, q02up := 41580428, bpup := 54896992, esdn := 13980974, esup := 13980975 }, { q01dn := 82643085, q01up := 82643086, qmwdn := 78599916, qmwup := 78599917, q02dn := 41565426, q02up := 41565427, bpup := 50973411, esdn := 13959844, esup := 13959845 }, { q01dn := 78868511, q01up := 78868512, qmwdn := 76143789, qmwup := 76143790, q02dn := 41489351, q02up := 41489352, bpup := 47018237, esdn := 13843375, esup := 13843376 }]
theorem twelve_cells_alt : cells_alt.length = 12 := by decide
theorem no_cell_met_at_001_alt : (cells_alt.all fun c => decide (59500000 < c.q01dn)) = true := by decide
theorem no_cell_met_at_e_MW_alt : (cells_alt.all fun c => decide (59500000 < c.qmwdn)) = true := by decide
theorem every_cell_met_at_002_alt : (cells_alt.all fun c => decide (c.q02up ≤ 59500000)) = true := by decide
theorem W1_depends_on_the_field_alt : w1 cells_alt.length (met 59500000 (cells_alt.map (·.q01up))) (met 59500000 (cells_alt.map (·.qmwup))) (met 59500000 (cells_alt.map (·.q02up))) = 2 := by decide
theorem W2_non_negative_budget_met_alt : (cells_alt.all fun c => !(decide (c.q02up ≤ 59500000)) || decide (c.bpup ≤ 59500000)) = true := by decide
theorem every_e_star_between_00137_and_00140_alt : (cells_alt.all fun c => decide (13700000 ≤ c.esdn) && decide (c.esup ≤ 14000000)) = true := by decide
