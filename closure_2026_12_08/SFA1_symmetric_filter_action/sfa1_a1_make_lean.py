#!/usr/bin/env python3
"""SFA1 addendum A1: writes SFA1_A1.lean and SFA1_A1_MUTATE.lean from sfa1_a1.json (run once).
Usage: python3 -I -B sfa1_a1_make_lean.py
Naturals only, rounded as in sfa1_make_lean.py (chi2, Q2/Park, Q2/Hees, worst planet x 1e3 up; pooled gamma x 1e6, down
against the lower edge and up against the upper). The mutant raises the canonical count by one and must not check."""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__)); J = json.load(open(os.path.join(HERE, "sfa1_a1.json"))); assert not J["failed"]
BAND = {"canonical": (1161400, 1181400), "alt": (1191700, 1226700)}; CHI = 14067
up = lambda v, s: int(math.ceil(v * s - 1e-9)); dn = lambda v, s: int(math.floor(v * s + 1e-9))
def rows(f):
    out = []
    for k, r in J["rows"].items():
        if r["f"] != f: continue
        e = r["EXT"]; t = (up(r["chi2"], 1e3), up(r["park"], 1e3), up(r["hees"], 1e3), up(r["worst_planet"], 1e3), dn(r["S4"], 1e6), up(r["S4"], 1e6), 0 if e is None else dn(e, 1e6), 0 if e is None else up(e, 1e6))
        lo, hi = BAND[f]; ok = t[0] <= CHI and t[1] <= 1000 and t[3] <= 1000 and lo <= t[4] and t[5] <= hi and lo <= t[6] and t[7] <= hi
        assert ok == r["all_park"], f"rounding changes the class of {k}"; out.append((r["ell_kAU"], t, ok))
    out.sort(); assert len(out) == 9; return out
def body(mut):
    o = ["-- SFA1 addendum A1: the Gaussian member of the symmetric filter action on a finer length grid (nine lengths, 6.494 to 7.499 kAU),",
         "-- on the record's unchanged lines. Written by sfa1_a1_make_lean.py from sfa1_a1.json. kappa = 1/2 and 5.41 FITTED.",
         "-- Post hoc grid in a fitted constant; SFA1's own frozen word is NOT EVALUABLE; non-relativistic only. Adopts nothing; changes no gate word.",
         "-- Row = (chi2 e3, Q2/Park e3, Q2/Hees e3, worst planet e3, gamma4 down e6, gamma4 up e6, gamma16 down e6, gamma16 up e6).",
         "abbrev Row := Nat × Nat × Nat × Nat × Nat × Nat × Nat × Nat",
         f"def onPark (lo hi : Nat) (r : Row) : Bool := decide (r.1 ≤ {CHI}) && decide (r.2.1 ≤ 1000) && decide (r.2.2.2.1 ≤ 1000) && decide (lo ≤ r.2.2.2.2.1) && decide (r.2.2.2.2.2.1 ≤ hi) && decide (lo ≤ r.2.2.2.2.2.2.1) && decide (r.2.2.2.2.2.2.2 ≤ hi)"]
    com = {}
    for f in ("canonical", "alt"):
        R = rows(f); lo, hi = BAND[f]; n = sum(1 for _, _, ok in R if ok) + (1 if (mut and f == "canonical") else 0)
        com[f] = [t for e, t, ok in R if abs(e - 10 ** (108 / 128)) < 1e-9][0]
        o += [f"-- [{f}] ell (kAU): " + ", ".join(f"{e:.3f}" for e, _, _ in R),
              f"def rows_{f} : List Row := [" + ", ".join("(" + ", ".join(str(v) for v in t) + ")" for _, t, _ in R) + "]",
              f"theorem lengths_meeting_every_line_{f} : (rows_{f}.filter (onPark {lo} {hi})).length = {n} := by decide",
              f"def common_{f} : Row := (" + ", ".join(str(v) for v in com[f]) + ")",
              f"theorem common_length_6978_meets_every_line_{f} : onPark {lo} {hi} common_{f} = true := by decide"]
    return "\n".join(o) + "\n"
open(os.path.join(HERE, "SFA1_A1.lean"), "w").write(body(False)); open(os.path.join(HERE, "SFA1_A1_MUTATE.lean"), "w").write(body(True)); print("wrote SFA1_A1.lean and SFA1_A1_MUTATE.lean")
