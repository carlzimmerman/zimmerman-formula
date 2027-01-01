#!/usr/bin/env python3
"""LBL1, rule M: grades of FROZEN_CRITERIA_M.md from _external_data/lbl1/runs. python3 -B grade_m.py   (written before any outcome of rule M was read)"""
import json, os
import numpy as np
RUN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "_external_data", "lbl1", "runs")
def get(g, o, d, r):
    f = f"{RUN}/P_{g}_{o}_d{d}_{r}.json"; return json.load(open(f)) if os.path.exists(f) else None
M = lambda r: np.array([x["all"][0] for x in r["out"]]); OR = [(g, o) for g in ("1e11", "3e10") for o in ("round500", "o1500_300", "o1000_150")]
R = {(g, o, d, r): get(g, o, d, r) for d in (1, 2) for g in ("1e11", "3e10") for o in ("alone", "round500", "o1500_300", "o1000_150") for r in ("M", "Mmut", "orig", "place_t")}; R = {k: v for k, v in R.items() if v}
draws = [d for d in (1, 2) if all((g, o, d, "M") in R for g, o in OR+[("1e11", "alone"), ("3e10", "alone")])]; print("draws complete for rule M:", draws)
def dex(g, o, d, r, al=None): return np.log10(M(R[g, o, d, r])/M(R[g, "alone", d, al or r]))
print("\nAlone: log10 of the mass inside 4/3 Re, mean of the last five outputs")
ok_al = True
for g in ("1e11", "3e10"):
    v = [np.log10(M(R[g, "alone", d, "M"])/M(R[g, "alone", d, "orig"]))[-5:].mean() for d in draws if (g, "alone", d, "orig") in R]
    for d in (1, 2):
        if (g, "alone", d, "M") in R: print(f"  {g} draw {d}: rule M over its start {np.log10(M(R[g,'alone',d,'M'])[-5:].mean()/M(R[g,'alone',d,'M'])[0]):+.3f}"+(f", RULES.md over its start {np.log10(M(R[g,'alone',d,'orig'])[-5:].mean()/M(R[g,'alone',d,'orig'])[0]):+.3f}, rule M less RULES.md {dex(g,'alone',d,'M','orig')[-5:].mean():+.3f}" if (g, "alone", d, "orig") in R else ""))
    if v: ok_al &= abs(np.mean(v)) <= .02; print(f"  {g}: mean {np.mean(v):+.3f}: {'within' if abs(np.mean(v)) <= .02 else 'OUTSIDE'} 0.02")
print("\nIn the cluster less alone, same rule and draw; at 1, 2, 3, 4 billion years and the mean of the last five outputs")
mean = {}
for g, o in OR:
    w = []
    for d in (1, 2):
        for r in ("M", "Mmut", "orig", "place_t"):
            if (g, o, d, r) not in R: continue
            al = "orig" if r in ("orig", "place_t") else "M"
            if (g, "alone", d, al) not in R: continue
            q = dex(g, o, d, r, al); e = R[g, o, d, r]["out"][-1]; f = q[-5:].mean(); w += [f] if r == "M" and d in draws else []
            print(f"  {g} {o:9s} draw {d} {r:7s} | {' '.join(f'{x:+.3f}' for x in q[10:50:10])} | {f:+.3f} | end shares G/C/broken {'/'.join(f'{x:.2f}' for x in e['share'])}, at rest {e['rest']:.2f}, let go {e['letgo'][0]:.0f}, touches with the cluster {e['cnt'][2]} of them changed {e['cnt'][3]}")
    if w: mean[g, o] = np.mean(w)
print("\nMeans of the orbits:", {f"{g} {o}": round(float(v), 3) for (g, o), v in mean.items()})
if len(mean) == 6:
    out = max(max(-.035-v, v-.045, 0) for v in mean.values()); word = "MISSES" if not ok_al or out > .015 else "BY A HAIR" if out > 0 else "HOLDS"
    mut = {(g, o): dex(g, o, 1, "Mmut", "M")[-5:].mean() for g, o in (("1e11", "o1000_150"), ("3e10", "round500")) if (g, o, 1, "Mmut") in R}; teeth = len(mut) == 2 and all(not -.035 <= v <= .045 for v in mut.values())
    print(f"mean of the six {np.mean(list(mean.values())):+.3f}; furthest outside the lines {out:.3f}\nSabotage: {({f'{g} {o}': round(float(v), 3) for (g, o), v in mut.items()})}: {'REFUSED as it must be' if teeth else 'not refused on both, or not in yet'}\nWORD, rule M: {word if teeth else 'NO WORD (the sabotage is not refused on both); by the lines it would be '+word}")
