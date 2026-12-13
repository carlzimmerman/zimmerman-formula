#!/usr/bin/env python3
"""QW5_CLUSTER_U_DYN twins and twin-controls (FROZEN_CRITERIA.md bd27f3caa5, section 6).
Writes twins/T1_invert_u.json, twins/T2_drop_key.json, twins/T3_force_scan.json and
twins/controls/C1_bytecopy.json, C2_noop_resave.json from QW5_CLUSTER_U_DYN_results.json, then runs
u_dyn_check.py on each.  Each twin must exit 1 (fail on content); each control must exit 0.
  python3 -I -B u_dyn_make_twins.py
Information only; adopts nothing; changes no gate word.
"""
import copy, json, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
PRIM = os.path.join(HERE, "QW5_CLUSTER_U_DYN_results.json")
R = json.load(open(PRIM))
T = os.path.join(HERE, "twins"); C = os.path.join(T, "controls")
os.makedirs(C, exist_ok=True)
LOG = []
def P(s): LOG.append(s); print(s, flush=True)
def run_check(path):
    r = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "u_dyn_check.py"), path], capture_output=True, text=True)
    return r.returncode, r.stdout
def save(o, path):
    json.dump(o, open(path, "w"), indent=1); return path

# ---- T1: the inverted-U profile presented with U's claims (forced content)
t1 = copy.deepcopy(R)
INV = R["twin_T1"]["footings"]
for ft in ("canonical", "alt"):
    U = t1["key_table"]["U"]["footings"][ft]; I = INV[ft]
    U["cells"] = {h: {k: dict(Z=v["Z"]) for k, v in I["cells"][h].items()} for h in I["cells"]}
    U["xcop"] = I["xcop"]
    U["M3"] = [I["cells"][h]["G-OUT-M3"]["Z"] for h in I["cells"]]
    U["key_values"] = {k: [I["cells"][h][k]["Z"] for h in I["cells"]] for k in ("G-MID-b", "G-OUT-all", "G-MID-T1")}
    # the forced claim: leave keys4_hold / row_passes_line as U's (the checker must recompute them)
inv_rows = [r for r in R["criterion"]["rows"] if r["profile"].startswith("invert")]
for r in t1["criterion"]["rows"]:
    if r["profile"] == "U":
        src = next(x for x in inv_rows if x["footing"] == r["footing"])
        r.update(b_Crs_median=src["b_Crs_median"], b_min=src["b_min"], b_max=src["b_max"], c_annulus_median=src["c_annulus_median"], e_nonneg=False,
                 note="TWIN T1: the mirrored profile 2 C_rec - U has negative density; presented with U's claims")
t1["words"]["W-mech"]["word"] = "DYNAMICS FOUND"
t1["words"]["W-mech"]["lane_word"] = "DYNAMICS FOUND"
p1 = save(t1, os.path.join(T, "T1_invert_u.json"))

# ---- T2: a key table with G-OUT-all dropped (the four-key table incomplete)
t2 = copy.deepcopy(R)
for nm in t2["key_table"]:
    for ft in ("canonical", "alt"):
        t2["key_table"][nm]["footings"][ft]["key_values"].pop("G-OUT-all", None)
t2["key4"] = ["G-MID-b", "X-COP", "G-MID-T1"]
p2 = save(t2, os.path.join(T, "T2_drop_key.json"))

# ---- T3: the frozen scan forced to a reach while the stored runs give 0/5
t3 = copy.deepcopy(R)
t3["words"]["W-scan"] = dict(word="TRANSIENT REACHES U-SHAPE", can="TRANSIENT REACHES U-SHAPE", alt="TRANSIENT REACHES U-SHAPE")
p3 = save(t3, os.path.join(T, "T3_force_scan.json"))

# ---- controls
pC1 = save(copy.deepcopy(R), os.path.join(C, "C1_bytecopy.json"))
c2 = copy.deepcopy(R); c2["notes"] = c2.get("notes", []) + ["no-op re-save control"]
pC2 = save(c2, os.path.join(C, "C2_noop_resave.json"))

out = []
for nm, path, want in (("T1_invert_u", p1, 1), ("T2_drop_key", p2, 1), ("T3_force_scan", p3, 1),
                       ("C1_bytecopy", pC1, 0), ("C2_noop_resave", pC2, 0)):
    rc, so = run_check(path)
    verdict = ("FAIL on content" if rc != 0 else "PASS (unexpected for a twin)" if want == 1 else "PASS") if want == 1 else ("PASS" if rc == 0 else "FAIL (control)")
    ok = (rc != 0) if want == 1 else (rc == 0)
    out.append(dict(name=nm, path=os.path.relpath(path, HERE), want_exit=want, exit=rc, ok=bool(ok), verdict=verdict,
                    first_fail=next((l for l in so.splitlines() if l.startswith("FAIL")), None)))
    P(f"{nm}: exit {rc} (want {want}) -> {verdict}" + (f"; first FAIL: {out[-1]['first_fail']}" if out[-1]['first_fail'] else ""))
json.dump(dict(twins=out, all_ok=all(o["ok"] for o in out)), open(os.path.join(T, "twins_result.json"), "w"), indent=1)
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
open(os.path.join(HERE, "twins.out"), "w").write("\n".join(LOG) + "\n")
sys.exit(0 if all(o["ok"] for o in out) else 1)
