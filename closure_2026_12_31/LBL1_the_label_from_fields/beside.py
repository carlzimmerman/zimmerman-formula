#!/usr/bin/env python3
"""LBL1, told beside the votes, no line: how much is left farther out. Mass inside 4/3 Re, 10, 30, 100 kpc, log10 of cluster over alone (orig, same draw), mean of the last five outputs. python3 -B beside.py"""
import glob, json, os, re
import numpy as np
RUN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "_external_data", "lbl1", "runs"); R = {}
for f in glob.glob(RUN+"/*.json"):
    m = re.match(r"P_(\w+?)_(\w+)_d(\d)_(orig|place_t|sph_t|deep_t)\.json", os.path.basename(f))
    if m: R[m[1], m[2], int(m[3]), m[4]] = json.load(open(f))
L = lambda r: np.mean([x["all"][:4] for x in r["out"][-5:]], 0); S = {}
for k in sorted(R):
    g, o, d, rule = k
    if o not in ("o1000_150", "round500") or (g, "alone", d, "orig") not in R: continue
    q = np.log10(L(R[k])/L(R[g, "alone", d, "orig"])); e = R[k]["out"][-1]; c = e["cnt"]; S.setdefault(rule, {})[k[:3]] = q
    print(f"  {g:5s}{o:10s} draw {d} {rule:7s} | {' '.join(f'{x:+.3f}' for x in q)} | galaxy's, cluster's, broken {e['share'][0]:.3f} {e['share'][1]:.3f} {e['share'][2]:.3f} | at rest {e['rest']:.2f} | own touches {c[0]} ({c[1]} did something), with the cluster's charge {c[2]} ({c[3]})")
for rule in ("sph_t", "place_t"):
    k = [x for x in S.get(rule, {}) if x in S.get("orig", {})]
    if k: d = np.array([S[rule][x]-S["orig"][x] for x in k]); print(f"{rule} less orig, mean of {len(k)} runs: {' '.join(f'{x:+.3f}' for x in d.mean(0))}")
