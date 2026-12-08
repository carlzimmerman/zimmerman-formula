#!/usr/bin/env python3
"""Writes TWR1.lean (words re-derived by decide from twr1.json's integer twins) and TWR1_MUTATE.lean (one word flipped).
python3 -I -B twr1_lean.py; then lean TWR1.lean (exit 0) and lean TWR1_MUTATE.lean (exit 1)."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__)); R = json.load(open(os.path.join(HERE, "twr1.json")))
CTOR = {"WINDOW, G2 IN BAND": "W.inBand", "WINDOW, G2 BELOW BAND": "W.below", "WINDOW, G2 ABOVE BAND": "W.above",
        "WINDOW, G2 STRADDLES": "W.straddle", "NO WINDOW": "W.noWindow", "NOT EVALUABLE": "W.notEval"}
G6C = {"NEWTON PREFERRED": "V.newton", "FORM B CONSISTENT": "V.consistent", "FORM B PREFERRED": "V.formb", "NEITHER": "V.neither"}
ok = "true" if not R["failed"] else "false"
L = ["-- TWR1: CQ1's tidal-threshold / Vainshtein screen, window without the globulars, G2 through the registered pipeline.",
     "-- Integers: T in units of 1e-30 s^-2 (rounded); pooled gamma x 10^4 (floored); band edges x 10^4.",
     "-- The words are re-derived by decide; G6 cells by P4R1's rule (Delta x 100, p_R x 1000).",
     "inductive W | inBand | below | above | straddle | noWindow | notEval deriving DecidableEq, Repr",
     "def word (ok : Bool) (lo hi : Nat) (gs : List Nat) (fl tp : Nat) : W :=",
     "  if !ok then W.notEval else if lo > hi then W.noWindow",
     "  else if gs.any (fun g => decide (fl ≤ g) && decide (g ≤ tp)) then W.inBand",
     "  else if gs.all (fun g => decide (g < fl)) then W.below",
     "  else if gs.all (fun g => decide (g > tp)) then W.above else W.straddle",
     "inductive V | newton | formb | consistent | neither deriving DecidableEq, Repr",
     "def cell (d : Int) (p : Int) : V := if d >= 384 then V.newton else if d <= -384 then V.formb else if p >= 50 then V.consistent else V.neither"]
thms = []
for key, ints in R["lean_ints"].items():
    foot, fam, line = key.split("_"); w = R["words"][f"{foot}|{fam}|{line}"]
    assert w["int_word"] == w["word"], key
    gs = "[" + ", ".join(str(g) for g in ints["gs"]) + "]"
    thms.append((f"{key}_window", f"theorem {key}_window : ({ints['lo']} : Nat) {'<' if ints['lo'] < ints['hi'] else '>'} {ints['hi']} := by decide"))
    thms.append((f"{key}_word", f"theorem {key}_word : word {ok} {ints['lo']} {ints['hi']} {gs} {ints['fl']} {ints['tp']} = {CTOR[w['word']]} := by decide"))
for foot, cells in R["G6"].items():
    for c, v in cells.items():
        thms.append((f"g6_{foot}_{c}", f"theorem g6_{foot}_{c} : cell ({v['d100']}) ({v['p1000']}) = {G6C[v['word']]} := by decide"))
L += [t for _, t in thms]
open(os.path.join(HERE, "TWR1.lean"), "w").write("\n".join(L) + "\n")
# mutant: flip the first word theorem to another constructor
M = list(L); i = next(j for j, s in enumerate(M) if s.startswith("theorem canonical_i_hees_word"))
cur = M[i].split(" := ")[0].rsplit(" = ", 1)[1]; alt = "W.inBand" if cur != "W.inBand" else "W.below"
M[i] = M[i].replace(f"= {cur} := by decide", f"= {alt} := by decide")
open(os.path.join(HERE, "TWR1_MUTATE.lean"), "w").write("-- TWR1_MUTATE: canonical (i) Hees word flipped from " + cur + " to " + alt + "; must fail (exit 1).\n" + "\n".join(M) + "\n")
print(f"wrote TWR1.lean ({len(thms)} theorems) and TWR1_MUTATE.lean ({cur} -> {alt})")
