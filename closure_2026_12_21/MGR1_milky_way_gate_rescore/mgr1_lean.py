#!/usr/bin/env python3
"""MGR1: writes MGR1_LEAN.lean and its false twin from mgr1.json and mgr1_extra.json (chi-squared and km/s in thousandths, p in units of 1e-4, rounded against the word they support)."""
import json, math, os
h = os.path.dirname(os.path.abspath(__file__)); J, X = (json.load(open(os.path.join(h, f))) for f in ("mgr1.json", "mgr1_extra.json")); up, dn = (lambda x: math.ceil(1000 * x)), (lambda x: math.floor(1000 * x)); FT = ("canonical", "alt"); L, F = [], []
def T(name, stmt, false, doc="", by="decide"): L.append((f"/-- {doc} -/\n" if doc else "") + f"theorem {name} : {stmt} := by {by}"); F.append(f"theorem {name} : {false} := by {by}")
B = lambda b: "true" if b else "false"; ls = lambda x: "[" + ", ".join(str(i) for i in x) + "]"; to = lambda d: dn(d) if d < 0 else up(d)
def code(x): return 0 if "EXCLUDED" in x else 1 if x.startswith("FORM B PREFERRED") else 2 if x == "PREDICTED HALO PREFERRED" else 3
for f in FT:
    r = J["T1"][f]; T(f"t1_{f}_whole_curve_level", f"lab {int(r['pF'] * 1e4)} {int(r['pL'] * 1e4)} ({to(r['delta'])}) = {code(r['own_LFL1']['vector'])}", f"lab {int(r['pF'] * 1e4)} {int(r['pL'] * 1e4)} ({to(r['delta'])}) = 2", f"T1 {f}: the repaired curve at its own R0, Delta {r['delta']:+.2f}: {r['own_LFL1']['vector']}.")
    rows = [[code(r["own_MWB1"][q])] + [code(p[f]["MWB1"][q]) for p in J["published"].values() if q in p[f]["MWB1"] and p[f]["LFL1"].get(q)] for q in r["own_MWB1"]] + [[code(r["own_LFL1"][q])] + [code(p[f]["LFL1"][q]) for p in J["published"].values() if q in p[f]["LFL1"]] for q in r["own_LFL1"]]
    T(f"t1_{f}_word", f"passes {ls(ls(x) for x in rows)} = {B(r['word'] == 'PASSES')}", f"passes {ls(ls(x) for x in rows)} = {B(r['word'] != 'PASSES')}", f"T1 {f}: every row with the labels of all analyses on the list (MWB1's rows, then LFL1's): {r['word']}.")
    d = [to(x) for x in J["T2"][f]["delta"]]; T(f"t2_{f}", f"canFail {ls(d)} = {B(J['T2'][f]['word'] == 'COULD HAVE FAILED')}", f"canFail {ls(d)} = {B(J['T2'][f]['word'] != 'COULD HAVE FAILED')}", f"T2 {f}: the four halos in place of the speeds: {J['T2'][f]['word']}.")
    u = J["T3"]["both"][f]; d = [to(x) for x in u["deltas"]]; T(f"t3_{f}", f"{ls(d)}.all (fun d => lab {int(u['pF'] * 1e4)} {int(u['pL'] * 1e4)} d == 3) = true", f"{ls(d)}.any (fun d => lab {int(u['pF'] * 1e4)} {int(u['pL'] * 1e4)} d == 2) = true", f"T3 {f}, both tracers, at the four R0 (p-values of the first): {u['label']}, {u['word']}.")
    w = J["words"][f]; t1, t3 = w["T1"] == "PASSES", w["T3"] == "WOULD PASS"; al = [f"lane {B(x[f][1] == 'PASSES')} {B(t3)}" for x in J["T1 brackets"].values()] + [f"lane {B(t1)} {B(x[f][1] == 'WOULD PASS')}" for x in J["T3 brackets"].values()]; n = {"G12 FAILS": 0, "G12 PASSES BY THE LETTER ONLY": 1, "G12 PASSES": 2}[w["lane"].replace(" (FRAGILE)", "")]
    T(f"lane_{f}", f"lane {B(t1)} {B(t3)} = {n} ∧ fragile {n} {ls(al)} = {B('FRAGILE' in w['lane'])}", f"lane {B(t1)} {B(t3)} = {n} ∧ fragile {n} {ls(al)} = {B('FRAGILE' not in w['lane'])}", f"Lane word {f}, with the {len(al)} single changes: {w['lane']}.")
T("a_level_curve_blocks_every_fail (l : List Nat)", "common (3 :: l) ≠ some 0 ∧ common (3 :: l) ≠ some 2", "common (3 :: l) = some 2", "The rule as written: once one analysis on the list reads level, the row cannot fail, whatever the others say.", "constructor <;> (simp only [common]; split <;> simp)"); F[-1] = "theorem a_level_curve_blocks_every_fail (l : List Nat) : common (3 :: l) = some 2 := by simp only [common]; split <;> simp"
st = [x for v in X["step"].values() for x in v]; e = X["step error"]; n = math.floor(min(st) / e); T("no_model_follows_the_step", f"{ls(dn(x) for x in st)}.all (fun x => decide (x ≥ {n} * {up(e)})) = true", f"{ls(dn(x) for x in st)}.any (fun x => decide (x ≤ 2 * {up(e)})) = true", f"After the fact: the step at 12 kpc left over by form B (both footings), the four halos and the fitted halo, at s 0.895, 1 and 1.105, is at least {n} sigma each time (measured and shared errors, no allowance for disc structure).")
HD = '''import Mathlib.Tactic
/-! MGR1: the gate's word rules on the values read; chi-squared and km/s in thousandths, p in units of 1e-4. Certifies the arithmetic of the rules, not the data or the physics.
Labels: 0 excluded, 1 form B preferred, 2 predicted halo preferred, 3 level or not diagnostic. kappa = 1/2, 5.41 and L* FITTED; footings never pooled. -/
set_option maxRecDepth 20000
namespace MGR1
/-- LFL1's label: both excluded below p = 0.0027, else a preference needs a gap of 9. -/
def lab (pF pL : Nat) (d : Int) : Nat := if pF < 27 ∧ pL < 27 then 0 else if d ≥ 9000 then 1 else if d ≤ -9000 then 2 else 3
/-- The label all analyses share; none if they differ (analysis dependent). -/
def common : List Nat → Option Nat
  | [] => none
  | a :: t => if t.all (· == a) then some a else none
/-- The gate's letter: no row's common label is excluded or predicted halo preferred. -/
def passes (rows : List (List Nat)) : Bool := rows.all (fun r => common r != some 0 && common r != some 2)
def canFail (l : List Int) : Bool := l.any (fun d => decide (d ≤ -9000))
/-- 0 FAILS, 1 PASSES BY THE LETTER ONLY, 2 PASSES. -/
def lane (t1 t3 : Bool) : Nat := if t1 then (if t3 then 2 else 1) else 0
def fragile (w : Nat) (l : List Nat) : Bool := l.any (· != w)

'''
nm = [x.split()[1] for x in ("\n".join(L)).split("\n") if x.startswith("theorem")]; ax = "\n".join(f"#print axioms MGR1.{n}" for n in ("t1_canonical_word", "t1_alt_word", "lane_canonical", "lane_alt", "a_level_curve_blocks_every_fail", "no_model_follows_the_step"))
open(os.path.join(h, "MGR1_LEAN.lean"), "w").write(HD + "\n".join(L) + "\nend MGR1\n" + ax + "\n"); open(os.path.join(h, "MGR1_LEAN_FALSE_TWIN.lean"), "w").write(HD.replace("MGR1: the gate's", "MGR1 FALSE TWIN: every statement below is wrong and must fail. The gate's") + "\n".join(F) + "\nend MGR1\n"); print(len(L), "theorems:", ", ".join(nm))
