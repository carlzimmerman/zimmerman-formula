"""MVG1 grader: rows 35-37 under CQ2 = MOVE against RGD1's ON run.  Criteria FROZEN_CRITERIA.md.
Run after mvg1_rb2.py --run ON and --run MOVE:  python3 -I -B mvg1_grade.py  -> mvg1.out / mvg1.json.
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing."""
import os, sys, json, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
RGD = os.path.join(REPO, "closure_2026_11_29", "RGD1_dwarf_rows_adopted_rule", "runs", "rgd1_run_ON.json")
OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(str(s))


ref = json.load(open(RGD)); on = json.load(open(os.path.join(HERE, "runs", "mvg1_run_ON.json")))
mv = json.load(open(os.path.join(HERE, "runs", "mvg1_run_MOVE.json")))
CHK = {}
# K1
k1 = (on["class_labels"] == ref["class_labels"] and on["lane_label"] == ref["lane_label"] and on["against_B"] == ref["against_B"])
dmax = 0.0
for f in ("canonical", "alt"):
    for cl, v in ref["footings"][f]["classes"].items():
        for rd, s in v["stats"].items():
            if isinstance(s, dict) and "median" in s:
                dmax = max(dmax, abs(s["median"] - on["footings"][f]["classes"][cl]["stats"][rd]["median"]))
CHK["K1"] = k1 and dmax < 1e-9
P(f"[K1] {'PASS' if CHK['K1'] else 'FAIL'}  labels / lane label / LOW lists equal RGD1 ON: {k1}; max class-median difference {dmax:.1e}")
# K2: swept field is Newton (import the patched module's functions without running its main block)
src = open(os.path.join(HERE, "mvg1_rb2.py")).read()
cut = src.index("RES = dict(lane=")
ns = {"__file__": os.path.join(HERE, "mvg1_rb2.py"), "__name__": "mvg1_lib"}
sys.argv = ["mvg1_rb2.py", "--run", "MOVE"]
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], "mvg1_prefix", "exec"), ns)
k2 = 0.0
for f in ("canonical", "alt"):
    for y in np.geomspace(1e-4, 10, 9):
        a_m = 0.3 * 3.0857e19
        J = ns["Jfor"](f, 7.0, a_m)
        g = float(ns["gAd"](ns["R12"], np.array([y]), 1e-30, J)[0]); gn = float(ns["gNp"](ns["R12"], y))
        k2 = max(k2, abs(g / gn - 1))
CHK["K2"] = k2 < 1e-6
P(f"[K2] {'PASS' if CHK['K2'] else 'FAIL'}  max |g_swept / g_N - 1| = {k2:.1e} (y 1e-4..10, 1e7 Msun layout, both footings)")
CHK["K3"] = bool(mv["KA_ok"])
P(f"[K3] {'PASS' if CHK['K3'] else 'FAIL'}  KA_ok in the MOVE run: {mv['KA_ok']}")

ROWS = {35: ["MW ultra-faint", "bright M31"], 36: [], 37: ["Coma UDGs", "MW classical"]}
P("\nClass labels, RGD1 ON -> MOVE (swept), with the primary class median (dex):")
changed = {r: [] for r in ROWS}
for r, cls in ROWS.items():
    for cl in cls:
        for f in ("canonical", "alt"):
            a, b = on["class_labels"][cl][f], mv["class_labels"][cl][f]
            if cl == "Coma UDGs":
                ma = on["footings"][f]["coma"]["meanE_dex_prim"]; mb = mv["footings"][f]["coma"]["meanE_dex_prim"]
            else:
                ma = on["footings"][f]["classes"][cl]["stats"]["prim"]["median"]; mb = mv["footings"][f]["classes"][cl]["stats"]["prim"]["median"]
            w = "UNCHANGED" if a == b else f"CHANGED: {a} -> {b}"
            if a != b: changed[r].append(f"{cl} ({f})")
            P(f"  row {r} {cl:15s} {f:9s} {w:70s} median {ma:+.3f} -> {mb:+.3f}")
P("\nRow 36 LOW rows (and Cassiopeia III on alt): primary residual, ON -> MOVE. RB2's tide words are NOT APPLICABLE under MOVE.")
low = {}
for f in ("canonical", "alt"):
    onl = {x["name"]: x for x in on["footings"][f]["low_rows"]}
    for x in mv["footings"][f]["low_rows"]:
        o = onl.get(x["name"], {})
        P(f"  {f:9s} {x['name']:15s} strong-edge residual {o.get('Delta_strong', float('nan')):+.3f} -> {x.get('Delta_strong', x.get('Delta_iso', float('nan'))):+.3f} (s {x.get('s_strong', x.get('s_i', float('nan'))):.3f}; {x.get('kind', '')})")
    for nm in ("DF2", "DF4"):
        a, b = on["footings"][f]["df"][nm], mv["footings"][f]["df"][nm]
        P(f"  {f:9s} {nm:15s} E_B {a['E_B']:+.3f} -> {b['E_B']:+.3f} (e {b['e_B']:.3f}); sigma_pred {a['sigma_pred_B']:.2f} -> {b['sigma_pred_B']:.2f} km/s")
P(f"\n  LOW lists: ON {on['against_B']['per_footing']['low']}  MOVE {mv['against_B']['per_footing']['low']}")
ok = all(CHK.values())
P("\nWords" + ("" if ok else " (NOT EVALUABLE: a gate failed)") + ":")
words = {}
for r in ROWS:
    if r == 36:
        lo_on, lo_mv = on["against_B"]["per_footing"]["low"], mv["against_B"]["per_footing"]["low"]
        w = "ROW UNCHANGED" if lo_on == lo_mv else f"ROW CHANGED (LOW lists {lo_on} -> {lo_mv})"
    else:
        w = "ROW UNCHANGED" if not changed[r] else "ROW CHANGED: " + ", ".join(changed[r])
    words[r] = w if ok else "NOT EVALUABLE"
    P(f"  row {r}: {words[r]}")
P(f"  lane label MOVE: {mv['lane_label']}; classes failing on both footings: {mv['against_B']['classes_failing_both']}")
P("kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing. No line here says the data confirm, support or rule out a theory.")
open(os.path.join(HERE, "mvg1.out"), "w").write("\n".join(OUT) + "\n")
json.dump(dict(lane="MVG1", checks=CHK, words={str(k): v for k, v in words.items()}, changed=changed), open(os.path.join(HERE, "mvg1.json"), "w"), indent=1)
sys.exit(0 if ok else 1)
