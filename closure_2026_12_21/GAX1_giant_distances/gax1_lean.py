#!/usr/bin/env python3
"""GAX1: writes GAX1_LEAN.lean and its false twin from gax1.json, gax1_extra.json and gax1_density_data.json (speeds in thousandths of km/s, errors rounded against the word they support)."""
import json, math, os
h = os.path.dirname(os.path.abspath(__file__)); J, X, D = (json.load(open(os.path.join(h, f))) for f in ("gax1.json", "gax1_extra.json", "gax1_density_data.json")); q = lambda x: int(round(1000 * x)); up, dn = (lambda x: math.ceil(1000 * x)), (lambda x: math.floor(1000 * x)); FT = ("canonical", "alt"); L, F = [], []
def T(name, stmt, false, doc="", by="decide"): L.append((f"/-- {doc} -/\n" if doc else "") + f"theorem {name} : {stmt} := by {by}"); F.append(f"theorem {name} : {false} := by {by}")
B = lambda b: "true" if b else "false"
aE, au = J["T1a"]["aE"], J["T1a"]["au"]; assert J["T1a"]["word"] == "MATCHES"
T("t1a_matches", f"fits {q(aE[0])} {up(aE[1])} = true ∧ fits {q(au[0])} {up(au[1])} = true", f"fits {q(aE[0])} {up(aE[1])} = false ∧ fits {q(au[0])} {up(au[1])} = true", "T1a: both amplitudes lie in 0.5 to 1.5 and are at least 3 sigma from zero: MATCHES.")
t = J["T1b"]; assert t["word"] == "JUMP GONE"; T("t1b_jump_gone", f"gone {q(t['J'])} {dn(t['eJ'])} = true", f"gone {q(t['J'])} {dn(t['eJ'])} = false", "T1b: the jump left is below 5 km/s and below 2 sigma: JUMP GONE.")
m = J["M"]; T("m1_and_m2_miss_their_line", f"decide (({q(m['M1'])} : Int) ≥ 5000) = {B(m['M1'] >= 5)} ∧ decide (({q(m['M2'])} : Int) ≥ 5000) = {B(m['M2'] >= 5)}", f"decide (({q(m['M1'])} : Int) ≥ 5000) = {B(m['M1'] < 5)} ∧ decide (({q(m['M2'])} : Int) ≥ 5000) = {B(m['M2'] >= 5)}", "M1 and M2, both asked for 5 km/s: neither reaches it, so T1b's word does not count.")
w = {"DISTANCE ERRORS ARE THE CAUSE": 2, "PART OF THE CAUSE": 1, "NOT THE CAUSE": 0}[J["T1"]]; T("t1_word", f"cause (fits {q(aE[0])} {up(aE[1])} && fits {q(au[0])} {up(au[1])}) (gone {q(t['J'])} {dn(t['eJ'])} && decide (({q(m['M2'])} : Int) ≥ 5000)) = {w}", f"cause (fits {q(aE[0])} {up(aE[1])} && fits {q(au[0])} {up(au[1])}) (gone {q(t['J'])} {dn(t['eJ'])} && decide (({q(m['M2'])} : Int) ≥ 5000)) = 2", "T1 (2 THE CAUSE, 1 PART OF THE CAUSE, 0 NOT THE CAUSE).")
i, e = D["inv"], D["total"]; T("t2_still_uncertain", f"decide (({dn(e)} : Int) ≤ 100) = false", f"decide (({dn(e)} : Int) ≤ 100) = true", "T2: the total error on 1/h is above 0.10 per kpc: STILL UNCERTAIN.")
T("t2_frozen_value_allowed", f"decide (950 - ({q(i)} : Int) ≤ {dn(e)}) = true", f"decide (950 - ({q(i)} : Int) ≤ {dn(e)}) = false", "T2: 0.95 per kpc is within 1 sigma: ALLOWED. That value is NCM1's sign slip; the next two statements use the right one.")
for f in FT: v = X[f"needs {f}"][1]; T(f"t2_{f}_needed_rate_is_3_sigma_away", f"decide (({dn(i)} : Int) - {up(v)} ≥ 3 * {up(e)}) = {B(dn(i) - up(v) >= 3 * up(e))}", f"decide (({dn(i)} : Int) - {up(v)} ≥ 3 * {up(e)}) = {B(dn(i) - up(v) < 3 * up(e))}", f"After the fact ({f}): the fastest thinning any hiding solution of NCM1 needs, {v:.3f} per kpc, against T2's result.")
for f in FT:
    a, b = J["T3"][f]["all"], J["T3"][f]["in30"]; T(f"t3_{f}", f"above {q(a['off'])} {up(a['e'])} = {B(J['T3'][f]['word'] == 'STILL ABOVE')} ∧ above {q(b['off'])} {dn(b['e'])} = {B(J['T3'][f]['word30'] == 'STILL ABOVE')}", f"above {q(a['off'])} {up(a['e'])} = {B(J['T3'][f]['word'] != 'STILL ABOVE')} ∧ above {q(b['off'])} {dn(b['e'])} = {B(J['T3'][f]['word30'] == 'STILL ABOVE')}", f"T3 {f}, all kept cells and within 30 degrees: {J['T3'][f]['word']}, {J['T3'][f]['word30']}.")
for f in FT:
    r = J["T4"][f"frozen {f}"]; ls = "[" + ", ".join(f"({q(x[0])}, {q(x[1])}, {q(x[2])})" for x in r["scan"]) + "]"; n = sum(x[5] == "HIDES IT" for x in r["scan"]); no = sum(x[5] == "HIDES IT" and x[0] > .1 + 1e-9 for x in r["scan"]); assert (n, no) == (len(r["hides"]), sum(x > .1 + 1e-9 for x in r["hides"]))
    T(f"t4_{f}", f"count {ls} {q(r['D'])} = ({n}, {no})", f"count {ls} {q(r['D'])} = ({n + 1}, {no})", f"T4 {f}: of the {len(r['scan'])} ages {n} hide the excess, {no} of them older than 100 Myr: {r['word']}. In thousandths of km/s.")
    T(f"lane_{f}", f"openDoor ({n}, {no}) = {B(J[f'word {f}'] == 'LOOPHOLE OPEN')}", f"openDoor ({n}, {no}) = {B(J[f'word {f}'] != 'LOOPHOLE OPEN')}", f"Lane word {f}: {J[f'word {f}']}.")
T("faster_thinning_raises_the_speed (m s R x d : ℤ)", "(m - s * (1 - R * (x + d))) - (m - s * (1 - R * x)) = s * R * d", "(m - s * (1 - R * (x + d))) - (m - s * (1 - R * x)) = -(s * R * d)", "The sign NCM1's text had backwards: the squared speed grows with x = 1/h, by s R d. A lower reading needs slower thinning.", "ring")
T("lower_reading_needs_slower_thinning (s R d : ℤ) (hs : 0 < s) (hR : 0 < R) (hd : s * R * d < 0)", "d < 0", "0 < d", "The same as an inequality.", "nlinarith [mul_pos hs hR]")
HD = '''import Mathlib.Tactic
/-! GAX1: the frozen word rules on the values read, speeds in thousandths of km/s, 1/h in thousandths per kpc. Certifies the arithmetic of the rules, not the data or the physics.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled. -/
set_option maxRecDepth 20000
namespace GAX1
/-- An amplitude (thousandths) inside 0.5 to 1.5 and at least 3 sigma from zero. -/
def fits (a e : Int) : Bool := decide (500 ≤ a) && decide (a ≤ 1500) && decide (a ≥ 3 * e)
/-- A jump below 5 km/s and below 2 sigma, either sign. -/
def gone (j e : Int) : Bool := decide (j < 5000) && decide (-j < 5000) && decide (j < 2 * e) && decide (-j < 2 * e)
def cause (a b : Bool) : Nat := if a && b then 2 else if a || b then 1 else 0
def above (o e : Int) : Bool := decide (o ≥ 2 * e)
/-- An age hides the excess: offset below 2 sigma and at most a third of D. -/
def hides (o e D : Int) : Bool := decide (o < 2 * e) && decide (3 * o ≤ D)
/-- How many ages hide it, and how many of those are older than 100 Myr. -/
def count (l : List (Int × Int × Int)) (D : Int) : Nat × Nat := ((l.filter (fun x => hides x.2.1 x.2.2 D)).length, (l.filter (fun x => hides x.2.1 x.2.2 D && decide (x.1 > 100))).length)
/-- LOOPHOLE OPEN when an age above 100 Myr hides it. -/
def openDoor (n : Nat × Nat) : Bool := decide (n.2 > 0)

'''
nm = [x.split()[1] for x in ("\n".join(L)).split("\n") if x.startswith("theorem")]; ax = "\n".join(f"#print axioms GAX1.{n}" for n in ("t1_word", "t4_canonical", "t4_alt", "faster_thinning_raises_the_speed", "lower_reading_needs_slower_thinning"))
open(os.path.join(h, "GAX1_LEAN.lean"), "w").write(HD + "\n".join(L) + "\nend GAX1\n" + ax + "\n"); open(os.path.join(h, "GAX1_LEAN_FALSE_TWIN.lean"), "w").write(HD.replace("GAX1: the frozen", "GAX1 FALSE TWIN: every statement below is wrong and must fail. The frozen") + "\n".join(F) + "\nend GAX1\n"); print(len(L), "theorems:", ", ".join(nm))
