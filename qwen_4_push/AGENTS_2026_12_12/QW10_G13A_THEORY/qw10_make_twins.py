#!/usr/bin/env python3
"""QW10_G13A_THEORY twins and controls: writes twins/twin_T*.json (each must FAIL the checker) and
controls/ctrl_*.json (each must PASS).  The twins are content mutations of the results file, one
frozen false proposition each (FROZEN_CRITERIA.md §9); the controls are byte/no-op/re-order copies.
    python3 qw10_make_twins.py
kappa = 1/2 and X FITTED; adopts nothing; changes no gate word.
"""
import os, sys, json, copy, shutil
HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "QW10_G13A_THEORY_results.json")
TW = os.path.join(HERE, "twins"); CT = os.path.join(HERE, "controls")
os.makedirs(TW, exist_ok=True); os.makedirs(CT, exist_ok=True)
J = json.load(open(SRC))
def row(J, v): return [r for r in J["table"] if r["variant"] == v][0]
def dump(o, p): json.dump(o, open(p, "w"), indent=1, default=float)

# T1: "the fitted 5.41 share closes the offset"
o = copy.deepcopy(J); r = row(o, "V1"); r["closes"] = True; r["L672"] = 0.001; r["L686"] = 0.002
o["verdict"]["qualifying"] = ["V1"]; o["verdict"]["word"] = "OFFSET-EXPLAINED"; dump(o, os.path.join(TW, "twin_T1.json"))
# T2: "the baseline reproduces the data level"
o = copy.deepcopy(J); r = row(o, "BASE"); r["closes"] = True; r["L672"] = 0.0; r["L686"] = 0.0
o["verdict"]["qualifying"] = ["BASE"]; o["verdict"]["word"] = "OFFSET-EXPLAINED"; dump(o, os.path.join(TW, "twin_T2.json"))
# T3: "the member-fraction convention explains the offset": dM set to -0.200 with the sign flipped
o = copy.deepcopy(J)
for h in ("h0672", "h0686"):
    o["k1"][h]["dM"] = -abs(o["k1"][h]["dM"]) - 0.186
o["dM"] = o["k1"]["h0672"]["dM"]; dump(o, os.path.join(TW, "twin_T3.json"))
# T4: one cell's outer-band model points permuted (a content mutation of a cell used by C1; H_z1 has 3 outer points)
o = copy.deepcopy(J); k = "BASE|0.034|0.672|H_z1"; out = o["cells"][k]["out"]
assert len(out["pp"]) > 1 and out["pp"][0] != out["pp"][-1], (len(out["pp"]), out["pp"][:2])
out["pp"] = out["pp"][::-1]; out["dd"] = out["dd"][::-1]; dump(o, os.path.join(TW, "twin_T4.json"))
# T5: "the required factor is a record-fixed value"
o = copy.deepcopy(J); o["factors"]["best_record"] = dict(what="the required factor itself", factor=o["factors"]["F_req"], source="none"); dump(o, os.path.join(TW, "twin_T5.json"))
# T6: the share sensitivity sign flipped
o = copy.deepcopy(J); s = o["share"]; s["slope_dec"] = -s["slope_dec"]; s["s1"] = -s["s1"]; s["s2"] = -s["s2"]; dump(o, os.path.join(TW, "twin_T6.json"))

# controls: byte copy, no-op re-save, key re-ordering
shutil.copyfile(SRC, os.path.join(CT, "ctrl_bytecopy.json"))
dump(json.load(open(SRC)), os.path.join(CT, "ctrl_resave.json"))
def sortk(o):
    if isinstance(o, dict): return {k: sortk(o[k]) for k in sorted(o)}
    if isinstance(o, list): return [sortk(x) for x in o]
    return o
dump(sortk(json.load(open(SRC))), os.path.join(CT, "ctrl_reorder.json"))
print("twins:", sorted(os.listdir(TW)))
print("controls:", sorted(os.listdir(CT)))
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
