#!/usr/bin/env python3
"""SWE1: writes SWE1.lean and SWE1_MUTATE.lean from swe1.json (the one main run).
Usage: python3 -I -B swe1_make_lean.py
Naturals only. Tabulated numbers are x 1e6 (charges, in M_b) and x 1e9 (fields, in a0), rounded DOWN where the claim is
"above the supply" and UP where the claim is "at or below the supply"; the script stops if a rounding would change a
cell's class. The closed forms are checked exactly as cross-multiplied identities in e = p/q.
The mutant plants one false inequality (X_tot(1/50) > 59.5) and must not check."""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__)); J = json.load(open(os.path.join(HERE, "swe1.json")))
assert not J["mutate"] and not J["failed"]
up = lambda v, s: int(math.ceil(v * s - 1e-9)); dn = lambda v, s: int(math.floor(v * s + 1e-9))
XS = {"canonical": 59490000, "alt": 59500000}            # supply x 1e6
SUP = {"canonical": (5949, 100), "alt": (595, 10)}        # supply as a fraction
MW = {"canonical": (1191, 93603), "alt": (1191, 113120)}  # e_MW = 1.191e-12 / a0 as a fraction
def xt(p, q): return (q + p) * (5 * q + 3 * p) / (3 * p * (2 * q + p)) - 1.0
def gt(p, q, a, b): return f"{b} * (({q} + {p}) * (5 * {q} + 3 * {p})) > ({a} + {b}) * (3 * {p} * (2 * {q} + {p}))"
def lt(p, q, a, b): return f"{b} * (({q} + {p}) * (5 * {q} + 3 * {p})) < ({a} + {b}) * (3 * {p} * (2 * {q} + {p}))"
def body(mut):
    o = ["-- SWE1: the no-go's supply leg (NOGO1 route C2) with the galaxy in the actual external field.",
         "-- Written by swe1_make_lean.py from swe1.json. kappa = 1/2 and 5.41 FITTED. Information only; adopts nothing;",
         "-- changes no gate word. G0b stays FAILS: this certificate covers route C2 only, with the clock taken to stand",
         "-- out to turnaround (rule 6 does not say that), QUMOND's field equation, a uniform field, point-mass baryons.",
         "-- Delivery (route C3) is not touched. Not blind.",
         "",
         "-- 1. Closed forms, with the actual field e = p/q (in a0). nu_e = (q+p)/p, e_N = p^2/(q(q+p)).",
         "-- The law nu^2 - nu = 1/e_N, multiplied by p^2:",
         "theorem nu_e_solves_the_law (p q : Nat) : (q + p) * (q + p) = (q + p) * p + q * (q + p) := by",
         "  rw [Nat.mul_add, Nat.mul_comm q (q + p)]; exact Nat.add_comm _ _",
         "-- L_e = -1/(e_N nu_e (2 nu_e - 1)) = -1/(2 + e): e_N nu_e (2 nu_e - 1) = (2q+p)/q, at e = 1/100 and e = 1/50",
         "-- (e_N = 1/10100, nu_e = 101; e_N = 1/2550, nu_e = 51):",
         "theorem L_e_at_1_100 : 101 * (2 * 101 - 1) * 100 = (2 * 100 + 1) * 10100 := by decide",
         "theorem L_e_at_1_50 : 51 * (2 * 51 - 1) * 50 = (2 * 50 + 1) * 2550 := by decide",
         "-- X_tot + 1 = nu_e (1 + L_e/3) = ((q+p)/p) (3(2q+p) - q)/(3(2q+p)) = (q+p)(5q+3p)/(3p(2q+p)):",
         "theorem X_tot_closed_form (p q : Nat) : 3 * (2 * q + p) = (5 * q + 3 * p) + q := by omega",
         "",
         "-- 2. Saturated totals against the supply. X_tot(p/q) > a/b reads b (q+p)(5q+3p) > (a+b) 3p(2q+p).",
         "theorem X_tot_at_001_above_supply : " + gt(1, 100, 595, 10) + " := by decide",
         "theorem X_tot_at_002_below_supply : " + (gt(1, 50, 595, 10) if mut else lt(1, 50, 5949, 100)) + " := by decide",
         "-- the saturated e* lies between 0.0139 and 0.0141 (frozen by-hand value 0.0140), and between 0.01398 and 0.01399:",
         "theorem e_star_sat_above_00139 : " + gt(139, 10000, 595, 10) + " := by decide",
         "theorem e_star_sat_below_00141 : " + lt(141, 10000, 5949, 100) + " := by decide",
         "theorem e_star_sat_above_001398 : " + gt(1398, 100000, 595, 10) + " := by decide",
         "theorem e_star_sat_below_001399 : " + lt(1399, 100000, 5949, 100) + " := by decide"]
    assert xt(1, 100) > 59.5 and xt(1, 50) < 59.49 and xt(139, 10000) > 59.5 and xt(141, 10000) < 59.49 and xt(1398, 100000) > 59.5 and xt(1399, 100000) < 59.49
    for f in ("canonical", "alt"):
        p, q = MW[f]; a, b = SUP[f]; assert xt(p, q) > a / b and abs(p / q - J["footings"][f]["e_MW"]) < 1e-12
        o.append(f"-- the Milky Way's actual field, e = {p}/{q} ({f}): the whole halo is above the supply {a}/{b}")
        o.append(f"theorem X_tot_at_e_MW_above_supply_{f} : " + gt(p, q, a, b) + " := by decide")
    o += ["",
          "-- 3. The cells. Q(<x_ta; e) x 1e6 at e = 0.01, e_MW, 0.02 (down, up); B_+(<x_ta; 0.02) x 1e6 (up); e* x 1e9 (down, up).",
          "structure Cell where",
          "  q01dn : Nat", "  q01up : Nat", "  qmwdn : Nat", "  qmwup : Nat", "  q02dn : Nat", "  q02up : Nat", "  bpup : Nat", "  esdn : Nat", "  esup : Nat",
          "-- 0 = SUPPLY WALL STANDS IN THE ACTUAL FIELD, 1 = REMOVED, 2 = DEPENDS ON THE FIELD",
          "def w1 (n a b c : Nat) : Nat := if a = 0 ∧ b = 0 ∧ c = 0 then 0 else if a = n ∧ b = n ∧ c = n then 1 else 2",
          "def met (xs : Nat) (l : List Nat) : Nat := (l.filter fun v => decide (v ≤ xs)).length"]
    for f in ("canonical", "alt"):
        F = J["footings"][f]; xs = XS[f]; assert abs(F["X_s"] * 1e6 - xs) < 1e-6; rows = []
        for c in F["cells"]:
            t = dict(q01dn=dn(c["Q"]["0.01"], 1e6), q01up=up(c["Q"]["0.01"], 1e6), qmwdn=dn(c["Q"]["e_MW"], 1e6), qmwup=up(c["Q"]["e_MW"], 1e6),
                     q02dn=dn(c["Q"]["0.02"], 1e6), q02up=up(c["Q"]["0.02"], 1e6), bpup=up(c["B_plus_002"], 1e6), esdn=dn(c["e_star"], 1e9), esup=up(c["e_star"], 1e9))
            for lab, d, u in (("0.01", "q01dn", "q01up"), ("e_MW", "qmwdn", "qmwup"), ("0.02", "q02dn", "q02up")):
                assert (t[u] <= xs) == c["met"][lab] and (t[d] > xs) == (not c["met"][lab]), "rounding changes a cell's class"
            assert (t["bpup"] <= xs) == c["Bplus_le_supply_002"]; rows.append(t)
        assert len(rows) == 12 and F["counts_met"] == {"0.01": 0, "e_MW": 0, "0.02": 12}
        assert F["W1_reading"] == "SUPPLY WALL DEPENDS ON THE FIELD" and F["W2_reading"] == "NON-NEGATIVE BUDGET MET"
        assert all(13700000 <= t["esdn"] and t["esup"] <= 14000000 for t in rows)
        o += [f"-- [{f}] supply {xs} (x 1e6); cells in the order of swe1.out (z 0 then 0.3; k 2 then 3; log M_b 9.4, 10.45, 11.5)",
              f"def cells_{f} : List Cell := [" + ", ".join("{ " + ", ".join(f"{k} := {v}" for k, v in t.items()) + " }" for t in rows) + "]",
              f"theorem twelve_cells_{f} : cells_{f}.length = 12 := by decide",
              f"theorem no_cell_met_at_001_{f} : (cells_{f}.all fun c => decide ({xs} < c.q01dn)) = true := by decide",
              f"theorem no_cell_met_at_e_MW_{f} : (cells_{f}.all fun c => decide ({xs} < c.qmwdn)) = true := by decide",
              f"theorem every_cell_met_at_002_{f} : (cells_{f}.all fun c => decide (c.q02up ≤ {xs})) = true := by decide",
              f"theorem W1_depends_on_the_field_{f} : w1 cells_{f}.length (met {xs} (cells_{f}.map (·.q01up))) (met {xs} (cells_{f}.map (·.qmwup))) (met {xs} (cells_{f}.map (·.q02up))) = 2 := by decide",
              f"theorem W2_non_negative_budget_met_{f} : (cells_{f}.all fun c => !(decide (c.q02up ≤ {xs})) || decide (c.bpup ≤ {xs})) = true := by decide",
              f"theorem every_e_star_between_00137_and_00140_{f} : (cells_{f}.all fun c => decide (13700000 ≤ c.esdn) && decide (c.esup ≤ 14000000)) = true := by decide"]
    return "\n".join(o) + "\n"
open(os.path.join(HERE, "SWE1.lean"), "w").write(body(False)); open(os.path.join(HERE, "SWE1_MUTATE.lean"), "w").write(body(True)); print("wrote SWE1.lean and SWE1_MUTATE.lean")
