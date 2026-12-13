#!/usr/bin/env python3
# QW5_GATE_PATHS twins/controls generator. Each twin mutates exactly one frozen rule in the
# deliverable; each control differs only in a legal way. The checker must fail every twin and
# pass every control. Writes twins/*.json, twins/controls/*.json and twins/twins.json.
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
# adopts nothing; changes no gate word.
import copy
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.join(HERE, "gate_paths.json")
TW = os.path.join(HERE, "twins")
CT = os.path.join(TW, "controls")
os.makedirs(CT, exist_ok=True)

doc = json.load(open(BASE))


def row(d, rid):
    for r in d["rows"]:
        if r["id"] == rid:
            return r
    raise SystemExit("no row " + rid)


def path(d, pid):
    for p in d["paths"]:
        if p["id"] == pid:
            return p
    raise SystemExit("no path " + pid)


def rerank(d):
    key = lambda p: (-p.get("coverage", 0), p.get("n_postulates", 0),
                     len(p.get("passes_at_risk", [])), -p.get("falsifiability", 0), p.get("id", ""))
    order = sorted(d["paths"], key=key)
    for i, p in enumerate(order, 1):
        p["rank"] = i
    d["paths"] = order
    return d


def write(name, d):
    with open(name, "w") as f:
        json.dump(d, f, indent=1)
        f.write("\n")


# ---- twins: exactly one mutation each -------------------------------------------------------
t1 = copy.deepcopy(doc)
row(t1, "G0b")["word_can"] = "PASSES"
write(os.path.join(TW, "T1_gate_word_changed.json"), t1)

t2 = copy.deepcopy(doc)
ing = path(t2, "P3")["ingredients"][0]
ing["status"] = "DERIVED"
ing["cite"] = ""
ing["slice"] = ""
write(os.path.join(TW, "T2_uncited_derived.json"), t2)

t3 = copy.deepcopy(doc)
ing = path(t3, "P6")["ingredients"][0]
ing["name"] = "aether vector with a second length"
write(os.path.join(TW, "T3_ruled_out_door.json"), t3)

t4 = copy.deepcopy(doc)
r = row(t4, "G2")
for k in ("m_alt", "gap_alt", "ratio_alt", "shortfall_alt", "margin_alt"):
    r[k] = None
write(os.path.join(TW, "T4_pooled_footing.json"), t4)

t5 = copy.deepcopy(doc)
row(t5, "G13a")["shortfall_can"] = 2.0
write(os.path.join(TW, "T5_gap_arithmetic.json"), t5)

t6 = copy.deepcopy(doc)
row(t6, "G11a")["record_file"] = ""
write(os.path.join(TW, "T6_missing_citation.json"), t6)

t7 = copy.deepcopy(doc)
t7["tally"]["FAILS"] = 3
write(os.path.join(TW, "T7_tally_mismatch.json"), t7)

# ---- controls: legal differences only -------------------------------------------------------
c1 = copy.deepcopy(doc)
write(os.path.join(CT, "C1_baseline.json"), c1)


def revdict(o):
    if isinstance(o, dict):
        return {k: revdict(o[k]) for k in reversed(list(o.keys()))}
    if isinstance(o, list):
        return [revdict(v) for v in o]
    return o


c2 = revdict(copy.deepcopy(doc))
write(os.path.join(CT, "C2_reordered_keys.json"), c2)

c3 = copy.deepcopy(doc)
c3["paths"].append(dict(
    id="P10", name="P_LEGAL_EXTRA",
    summary="a legal extra path: one postulate, no gate moved, used only to test the checker",
    ingredients=[dict(name="a named postulate with no gate attached", status="POSTULATED",
                      cite="FROZEN_CRITERIA.md section 4", params=1,
                      falsifier="a named measurement that would fire", slice="")],
    gates_moved=[], near_moves=[], passes_at_risk=[], row_conflicts=[],
    n_postulates=1,
    falsifier="a named measurement that would fire",
    falsifiability=2, coverage=0, n_conflicts=0))
rerank(c3)
write(os.path.join(CT, "C3_extra_legal_path.json"), c3)

c4 = copy.deepcopy(doc)
for r in c4["rows"]:
    r["note"] = "control: an extra legal field"
for p in c4["paths"]:
    p["note"] = "control: an extra legal field"
write(os.path.join(CT, "C4_extra_legal_field.json"), c4)

# ---- run the checker over every file --------------------------------------------------------
files = [(os.path.join(TW, f), "twin") for f in sorted(os.listdir(TW))
         if f.endswith(".json") and f != "twins.json"]
files += [(os.path.join(CT, f), "control") for f in sorted(os.listdir(CT)) if f.endswith(".json")]

results = []
ok = True
for fp, kind in files:
    p = subprocess.run([sys.executable, "-B", os.path.join(HERE, "gate_paths_check.py"), fp],
                       capture_output=True, text=True)
    verdict = "FAIL" if p.returncode != 0 else "PASS"
    if kind == "twin" and p.returncode == 0:
        ok = False
        verdict = "TWIN PASSED (criteria wrong)"
    if kind == "control" and p.returncode != 0:
        ok = False
        verdict = "CONTROL FAILED"
    first = ""
    for line in p.stdout.splitlines():
        if line.strip().startswith(("T", "R")) and ":" in line:
            first = line.strip()
            break
    results.append(dict(file=os.path.relpath(fp, HERE), kind=kind, exit=p.returncode,
                        verdict=verdict, first_fire=first))
    print("%-34s %-8s exit %d  %s  %s" % (os.path.relpath(fp, HERE), kind, p.returncode, verdict, first))

with open(os.path.join(TW, "twins.json"), "w") as f:
    json.dump(dict(twins=[r for r in results if r["kind"] == "twin"],
                   controls=[r for r in results if r["kind"] == "control"],
                   all_ok=ok,
                   termination=("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; "
                                "footings never pooled; adopts nothing; changes no gate word.")), f, indent=1)
    f.write("\n")

print("")
print("twins %d/%d FAILED AS REQUIRED; controls %d/%d PASS"
      % (sum(1 for r in results if r["kind"] == "twin" and r["exit"] != 0),
         sum(1 for r in results if r["kind"] == "twin"),
         sum(1 for r in results if r["kind"] == "control" and r["exit"] == 0),
         sum(1 for r in results if r["kind"] == "control")))
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
      "adopts nothing; changes no gate word.")
sys.exit(0 if ok else 1)
