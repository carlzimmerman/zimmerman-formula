#!/usr/bin/env python3
"""SFA1: writes SFA1.lean and SFA1_MUTATE.lean from sfa1_stage2.json (stage 2, run once) and sfa1_stage1_MUTATE.json.
Usage: python3 -I -B sfa1_make_lean.py
Naturals only. Per grid row: chi2 x 1e3 (up), Q2 / Park x 1e3 (up), Q2 / Hees x 1e3 (up), worst planet / line x 1e3 (up),
pooled gamma x 1e6 on the four and on the sixteen populations (down against the lower edge, up against the upper edge;
0 and 0 where the sixteen were not run because bins, Hees or planets already failed). The certificate states, per member
and footing, how many of the seventeen grid rows meet every line on Park and on Hees. The script stops if a rounded row
would be classified differently from the floating-point row. The mutant raises one count by one and must not check."""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
J = json.load(open(os.path.join(HERE, "sfa1_stage2.json"))); M = json.load(open(os.path.join(HERE, "sfa1_stage1_MUTATE.json")))
assert J["failed"] == ["KR"] and not M["failed"]      # frozen word NOT EVALUABLE (KR); the certificate covers the arithmetic of the reading under D1
BAND = {"canonical": (1161400, 1181400), "alt": (1191700, 1226700)}; CHI = 14067; CAP = 10 ** 9
up = lambda v, s: min(CAP, int(math.ceil(v * s - 1e-9))); dn = lambda v, s: min(CAP, int(math.floor(v * s + 1e-9)))
def rows(kern, f):
    out = []
    for k, r in J["rows"].items():
        if r["kern"] != kern or r["f"] != f: continue
        e = r["EXT"]; t = (up(r["chi2"], 1e3), up(r["park"], 1e3), up(r["hees"], 1e3), up(r["worst_planet"], 1e3), dn(r["S4"], 1e6), up(r["S4"], 1e6),
                           0 if e is None else dn(e, 1e6), 0 if e is None else up(e, 1e6))
        lo, hi = BAND[f]; base = t[0] <= CHI and t[3] <= 1000 and lo <= t[4] and t[5] <= hi and lo <= t[6] and t[7] <= hi
        assert (base and t[1] <= 1000) == r["all_park"] and (base and t[2] <= 1000) == r["all_hees"], f"rounding changes the class of {k}"
        out.append((r["ell_kAU"], t))
    out.sort(); assert len(out) == 17; return out
def body(mut):
    o = ["-- SFA1: the symmetric filter action, Phi = phi_N + K Phi_ph[K phi_N], on the record's unchanged lines (DR4's seven bins,",
         "-- chi2 <= 14.067; Cassini Q2 on Park and on Hees; Earth, Mars, Saturn; Arm A's band on four and on sixteen populations).",
         "-- Written by sfa1_make_lean.py from sfa1_stage2.json. kappa = 1/2 and 5.41 FITTED. Adopts nothing; changes no gate word.",
         "-- The lane's frozen word is NOT EVALUABLE (control KR: 3.115 GB against 3.0). This file certifies the arithmetic of the reading beside it (departure D1).",
         "-- ell is fitted and the kernel chosen; non-relativistic only. Row order: the seventeen grid ell, 3.16 to 31.6 kAU.",
         "-- Row = (chi2 e3, Q2/Park e3, Q2/Hees e3, worst planet e3, gamma4 down e6, gamma4 up e6, gamma16 down e6, gamma16 up e6).",
         "abbrev Row := Nat × Nat × Nat × Nat × Nat × Nat × Nat × Nat",
         f"def base (lo hi : Nat) (r : Row) : Bool := decide (r.1 ≤ {CHI}) && decide (r.2.2.2.1 ≤ 1000) && decide (lo ≤ r.2.2.2.2.1) && decide (r.2.2.2.2.2.1 ≤ hi) && decide (lo ≤ r.2.2.2.2.2.2.1) && decide (r.2.2.2.2.2.2.2 ≤ hi)",
         "def onPark (lo hi : Nat) (r : Row) : Bool := base lo hi r && decide (r.2.1 ≤ 1000)",
         "def onHees (lo hi : Nat) (r : Row) : Bool := base lo hi r && decide (r.2.2.1 ≤ 1000)"]
    first = True
    for kern in ("Y1", "GA"):
        for f in ("canonical", "alt"):
            R = rows(kern, f); lo, hi = BAND[f]; nm = f"{kern}_{f}"
            nP = sum(1 for _, t in R if onp(t, lo, hi)); nH = sum(1 for _, t in R if onh(t, lo, hi)); flip = 1 if (mut and first) else 0; first = False
            o += [f"-- [{kern}] [{f}] ell (kAU): " + ", ".join(f"{e:.2f}" for e, _ in R),
                  f"def rows_{nm} : List Row := [" + ", ".join("(" + ", ".join(str(v) for v in t) + ")" for _, t in R) + "]",
                  f"theorem rows_meeting_every_line_on_park_{nm} : (rows_{nm}.filter (onPark {lo} {hi})).length = {nP + flip} := by decide",
                  f"theorem rows_meeting_every_line_on_hees_{nm} : (rows_{nm}.filter (onHees {lo} {hi})).length = {nH} := by decide"]
    mm = [dn(M[f]["mutated"]["planets"]["Mars"], 1) for f in ("canonical", "alt")]; uu = [up(M[f]["unmutated"]["worst"], 1e3) for f in ("canonical", "alt")]
    o += ["-- MUTATE control at ell = 0.09 pc: the single-Yukawa (hedgehog) shape against the Mars line, and the symmetric Y1's worst planet (e3).",
          f"def hedgehogMars : List Nat := [{mm[0]}, {mm[1]}]", f"def symmetricWorst : List Nat := [{uu[0]}, {uu[1]}]",
          "theorem hedgehog_fails_mars_and_symmetric_passes : hedgehogMars.all (fun x => decide (100 < x)) = true ∧ symmetricWorst.all (fun x => decide (x ≤ 1000)) = true := by decide"]
    return "\n".join(o) + "\n"
def base_(t, lo, hi): return t[0] <= CHI and t[3] <= 1000 and lo <= t[4] and t[5] <= hi and lo <= t[6] and t[7] <= hi
def onp(t, lo, hi): return base_(t, lo, hi) and t[1] <= 1000
def onh(t, lo, hi): return base_(t, lo, hi) and t[2] <= 1000
open(os.path.join(HERE, "SFA1.lean"), "w").write(body(False)); open(os.path.join(HERE, "SFA1_MUTATE.lean"), "w").write(body(True))
print("wrote SFA1.lean and SFA1_MUTATE.lean")
