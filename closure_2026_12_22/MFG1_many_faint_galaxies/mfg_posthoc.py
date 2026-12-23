#!/usr/bin/env python3
"""MFG1, rows added AFTER the distances were opened (information, no word depends on them).  python3 -B mfg_posthoc.py FOOT
How well are the galaxy centres known; authors' own distances; other centring errors; without KK 221; without clusters heavier than a tenth of their galaxy's stars; which galaxies carry the leads. kappa = 1/2 FITTED. Adopts nothing."""
import copy, json, os, sys
import numpy as np
foot = sys.argv[1]; import mfg_compare as mc
S = json.load(open(os.path.join(mc.HERE, "mfg_sample.json"))); G = S["galaxies"]
def row(nm, smp, **kw):
    o, t, ix = mc.verdict(smp, foot, show=False, **kw); print(f"  {nm} ({o['n']} clusters): p " + ", ".join(f"{w} {o['detail'][w]['p']:.3f} (s {o['detail'][w]['s']:g}, strays {o['detail'][w]['c']:g})" for w in "LHS") + "; " + ", ".join(f"{k[0]}-{k[1]} {v[0]} {v[1]:+.1f} ({v[2]:.2f})" for k, v in o["pair"].items()) + "; middle p " + " ".join(f"{o['middle'][w]['p']:.3f}" for w in "LHS"), flush=True); return o, t, ix
print(f"\n=== {foot}"); d = np.array([(c["R"] - c["Rcat"]) / G[c["gal"]]["Re"] for c in S["clusters"] if c.get("Rcat")]); print(f"  measured minus listed distance over Re: rms {np.sqrt((d ** 2).mean()):.2f}, from the median {np.median(abs(d)) / 0.67:.2f} (the criteria assume 0.10 along each axis)")
o, t, ix = row("as frozen", S); J = np.arange(t.n); l = {w: -2 * t.T[w][J, o["detail"][w]["k"], ix] for w in "LHS"}; print("  who carries it (H minus S | L minus S): " + ", ".join(f"{a} {(l['H'] - l['S'])[t.gal == a].sum():+.1f} | {(l['L'] - l['S'])[t.gal == a].sum():+.1f}" for a in sorted(set(t.gal), key=lambda a: -abs((l["L"] - l["S"])[t.gal == a].sum()))[:6]))
row("without KK 221", S, keep=lambda c, g: c["gal"] != "KK221"); row("no cluster above a tenth of its galaxy's stars", S, keep=lambda c, g: c["m"] < 0.1 * 10 ** g["logM"])
A = copy.deepcopy(S); [c.update(R=c["Rcat"]) for k in ("clusters", "all") for c in A[k] if c.get("Rcat")]; row("authors' own distances", A)
for v in (0.05, 0.2, 0.3): mc.CEN = v; mc._K.clear(); row(f"centring error {v}", S)
