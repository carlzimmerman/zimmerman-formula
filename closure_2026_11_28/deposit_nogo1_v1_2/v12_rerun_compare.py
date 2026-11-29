#!/usr/bin/env python3
"""Compare a fresh re-run of the five lanes of 2026-11-28 (made by v12_rerun.sh in a mirror copy) with the lane files.
Usage: python3 -I -B v12_rerun_compare.py MIRROR_ROOT REPO_ROOT > v12_rerun_compare.out
A file is IDENTICAL, TIMING ONLY (equal once run-time fields are blanked) or LABEL ORDER (equal once, in addition, the
comma-joined labels of each line are sorted: one script prints a Python set of two labels, whose order is not fixed).
Anything else is DIFFERENT and the check fails. Reads only. The lead's check, not part of the audit's rebuilds."""
import os, re, sys
S, R = sys.argv[1], sys.argv[2]
LANES = ["FLH1_field_law_cold_part_not_gathering", "OUT1_outlet_in_the_action", "CKC1_count_key_carrier",
         "TCM1_tensor_cone_matched", "AEK1_aether_kinetic_law_frame"]
TIME = [r'"seconds": [\d.]+', r"seconds [\d.]+", r'"runtime_s": [\d.eE+-]+', r"runtime [\d.]+ s", r"\[[\d.]+ s\]", r"; \d+ s\)"]
def blank(t):
    for p in TIME:
        t = re.sub(p, "<time>", t)
    return t
def order(t):
    return "\n".join(" | ".join(": ".join(",".join(sorted(x.split(","))) for x in f.split(": ")) for f in l.split(" | ")) for l in t.splitlines())
tot = {"IDENTICAL": 0, "TIMING ONLY": 0, "LABEL ORDER": 0, "DIFFERENT": 0}
for lane in LANES:
    o, m = os.path.join(R, "closure_2026_11_28", lane), os.path.join(S, "closure_2026_11_28", lane)
    n = {k: 0 for k in tot}
    for f in sorted(os.listdir(o)):
        if not f.endswith((".json", ".out")):
            continue
        a, b = open(os.path.join(o, f)).read(), open(os.path.join(m, f)).read()
        w = "IDENTICAL" if a == b else "TIMING ONLY" if blank(a) == blank(b) else "LABEL ORDER" if order(blank(a)) == order(blank(b)) else "DIFFERENT"
        n[w] += 1; tot[w] += 1
        if w in ("LABEL ORDER", "DIFFERENT"):
            print(f"  {w}: {lane.split('_')[0]} {f}")
    print(f"{lane.split('_')[0]}: files {sum(n.values())}; identical {n['IDENTICAL']}; timing only {n['TIMING ONLY']}; label order {n['LABEL ORDER']}; different {n['DIFFERENT']}")
print(f"ALL: files {sum(tot.values())}; identical {tot['IDENTICAL']}; timing only {tot['TIMING ONLY']}; label order {tot['LABEL ORDER']}; different {tot['DIFFERENT']}")
print("RERUN CHECK: " + ("PASS" if tot["DIFFERENT"] == 0 else "FAIL"))
sys.exit(1 if tot["DIFFERENT"] else 0)
