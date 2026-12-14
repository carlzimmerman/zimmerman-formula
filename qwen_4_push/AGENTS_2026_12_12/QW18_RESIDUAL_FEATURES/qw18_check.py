#!/usr/bin/env python3
"""QW18 checker. Re-derives every word from the printed numbers and refuses forbidden feature columns.
  python3 -I -B qw18_check.py [results.json] [k2.json]   -> exit 0 on CHECK OK, 1 otherwise
T1 twin: python3 -I -B qw18_check.py --t1   (feeds a copy with M_HALO in feature_columns; must exit 1)
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import copy, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
FORBIDDEN = {"M_HALO", "P_SAT", "VMAX"}
SHA = "fa209a94993c9500ef04960b367ec55dcc799e9a3d0ac00bf2af762add39368b"


def word_of(sign_ok, z, dr2):
    if sign_ok and z >= 5 and dr2 >= 0.05: return "FEATURE-FOUND"
    if sign_ok and (3 <= z < 5 or (z >= 5 and dr2 < 0.05)): return "WEAK-HINT"
    return "NO-FEATURE"


def check(res, k2):
    errs = []
    if res.get("sha256") != SHA: errs.append("sha256 differs")
    for f, o in res["footings"].items():
        bad = FORBIDDEN & set(o["feature_columns"])
        if bad: errs.append(f"{f}: forbidden feature columns {sorted(bad)}")
        if min(o["nA"], o["nB"]) < 1000:
            if o["word"] != "NO-DATA": errs.append(f"{f}: should be NO-DATA"); continue
            continue
        if o.get("candidate") is None:
            if not o["word"].startswith("NO-FEATURE"): errs.append(f"{f}: no candidate but word {o['word']}")
            continue
        B = o["B"]; sgn_ok = (B["slope"] > 0) == (o["sign_A"] > 0)
        w = word_of(sgn_ok, B["z_signed"], B["dR2"])
        if o["candidate"] == "F13_assigned_frac" or (w != "NO-FEATURE" and B["z_with_F13"] == B["z_with_F13"] and B["z_with_F13"] < 3):
            w = "SYSTEMATIC"
        if o["word"].split(" [")[0] != w: errs.append(f"{f}: word {o['word']} but numbers give {w}")
        k1 = o["K1"]
        if k1["pass_"] != (k1["feature_found"] == 0 and k1["weak_hint"] <= 10): errs.append(f"{f}: K1 pass flag inconsistent")
    if k2 is not None:
        for f, o in k2["footings"].items():
            if FORBIDDEN & set(o["feature_columns"]): errs.append(f"K2 {f}: forbidden columns")
        if k2["lane"] != "K2 PASS": errs.append("K2 power check did not pass")
    return errs


if "--t1" in sys.argv:
    res = json.load(open(os.path.join(HERE, "qw18_results.json")))
    twin = copy.deepcopy(res)
    for o in twin["footings"].values(): o["feature_columns"] = o["feature_columns"] + ["M_HALO"]
    errs = check(twin, None)
    print("T1 twin:", "; ".join(errs) if errs else "NOT CAUGHT")
    sys.exit(1 if errs else 0)
rp = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "qw18_results.json")
kp = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "qw18_k2_injection.json")
errs = check(json.load(open(rp)), json.load(open(kp)))
print("CHECK OK" if not errs else "CHECK FAILED: " + "; ".join(errs))
sys.exit(1 if errs else 0)
