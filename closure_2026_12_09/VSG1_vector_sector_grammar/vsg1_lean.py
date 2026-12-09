"""Writes VSG1.lean (bookkeeping certificate from vsg1_main.json) and VSG1_MUTATE.lean (one group planted at 11/4/2/0, which
must make the no-beat theorem fail; plus one planted Part G key passing G2R, G1 and G6, which must make the joint theorem fail).  Lean checks the bookkeeping and the verdict word's condition, not the physics."""
import json, os, math
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, "vsg1_main.json")))
CRIT = 14.067140449340169
D3 = json.load(open(os.path.join(HERE, "vsg1_d3.json"))); D4 = json.load(open(os.path.join(HERE, "vsg1_D4.json")))
CWJ = json.load(open(os.path.join(HERE, "..", "..", "closure_2026_12_08/JGS1_joint_gate_search/jgs1_grade.json")))["class_words"]
def write(path, plant):
    L = ["-- VSG1 bookkeeping, written by vsg1_lean.py from vsg1_main.json. Tallies are (PASSES, FAILS, NOT DECIDED, NOT GRADED).",
         "-- Lean checks the funnel arithmetic, the stored tallies, Part G's chi2 minimum against the line and the words' conditions.",
         "def beats (t : Nat × Nat × Nat × Nat) : Bool := t.1 ≥ 11 && t.2.1 ≤ 5 && t.2.2.2 == 0",
         "def ties (t : Nat × Nat × Nat × Nat) : Bool := t == (10, 5, 2, 0)",
         f"def critE4 : Nat := {math.ceil(CRIT * 1e4)}   -- chi2 isf(0.05, 7) = {CRIT:.6f}, x 1e4 rounded up"]
    for f in ("canonical", "alt"):
        F = f.capitalize(); V = R["partV"][f]; Gb = R["partG"]["best"][f]
        for car in ("A", "D"):
            S = V[car]; tl = [tuple(g["tally"]) for g in S["groups"]]
            if plant and car == "A": tl = [(11, 4, 2, 0)] + tl
            fu = S["funnel"]
            L += [f"def groups{car}{F} : List (Nat × Nat × Nat × Nat) := [" + ", ".join(f"({a}, {b}, {c}, {d})" for a, b, c, d in tl) + "]",
                  f"def funnel{car}{F} : List Nat := [{fu['total']}, {fu['stop_i']}, {fu['stop_ii']}, {fu['stop_iii']}, {fu['graded']}]",
                  f"theorem no_member_beats_{car}_{f} : (groups{car}{F}.all (fun t => !beats t)) = true := by decide",
                  f"theorem no_tie_{car}_{f} : (groups{car}{F}.all (fun t => !ties t)) = {'true' if S['word'] != 'TIES' else 'false'} := by decide",
                  f"theorem funnel_adds_{car}_{f} : funnel{car}{F}.getD 0 0 = funnel{car}{F}.getD 1 0 + funnel{car}{F}.getD 2 0 + funnel{car}{F}.getD 3 0 + funnel{car}{F}.getD 4 0 := by decide",
                  f"-- groups are stored best first by (PASSES, -FAILS, -NOT GRADED) ({len(S['groups'])} of {S['n_groups']}); a beating group has",
                  f"-- PASSES >= 11 and would sort above every group with PASSES <= 10, so the head's PASSES <= 10 covers the unstored ones",
                  f"theorem head_passes_le_10_{car}_{f} : ((groups{car}{F}.head?.map (fun t => t.1)).getD 0) ≤ 10 := by decide"]
        mn = math.floor(Gb["min_chi2"] * 1e4)
        L += [f"def minChi2E4{F} : Nat := {mn}   -- Part G minimum chi2 {Gb['min_chi2']:.6f} at {Gb['at']}, x 1e4 rounded down",
              f"theorem partG_no_chi2_pass_{f} : minChi2E4{F} > critE4 := by decide" if Gb["n_pass_chi2"] == 0 else
              f"theorem partG_some_chi2_pass_{f} : minChi2E4{F} ≤ critE4 := by decide"]
    # D3 / D4 (departures, information): every G2R-passing key, with JGS1's G1 and G6 words at its step length
    for f in ("canonical", "alt"):
        F = f.capitalize(); keys = []
        for k, r in D3["points"][f].items():
            if r["G2R"] == "PASSES":
                Lk = k.split("|")[2]; w = CWJ[f][Lk]; keys.append((k, w["G1"] == "PASSES", w["G6"] == "PASSES"))
        for k, r in D4["points"][f].items():
            if r["G2R"] == "PASSES": keys.append((k, r["G1"] == "PASSES", r["G6"] == "PASSES"))
        if plant: keys = [("planted", True, True)] + keys
        b = lambda x: "true" if x else "false"
        L += [f"-- Part G keys passing G2R (D3 at L <= k12, D4 at k13-k15): " + ", ".join(k for k, _, _ in keys),
              f"def partGPass{F} : List (Bool × Bool) := [" + ", ".join(f"({b(g1)}, {b(g6)})" for _, g1, g6 in keys) + "]   -- (G1 PASSES, G6 PASSES)",
              f"theorem partG_pass_count_{f} : partGPass{F}.length = {len(keys)} := by decide",
              f"theorem partG_no_joint_G2R_G1_G6_{f} : (partGPass{F}.all (fun t => !(t.1 && t.2))) = true := by decide"]
    open(path, "w").write("\n".join(L) + "\n")
write(os.path.join(HERE, "VSG1.lean"), False)
write(os.path.join(HERE, "VSG1_MUTATE.lean"), True)
print("written VSG1.lean, VSG1_MUTATE.lean")
