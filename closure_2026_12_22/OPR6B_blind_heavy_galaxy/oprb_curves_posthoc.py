#!/usr/bin/env python3
"""OPR6B, POST HOC and information only (thought of after A was seen): does the curves' answer hang on the added scatter between galaxies,
and on the few curves that reach far out? Reads oprb_curves_fit.json. Votes on nothing."""
import json, numpy as np
from oprb_halo import GRID, FOOTS
from oprb_curves import prepare, together
J = json.load(open("oprb_curves_fit.json")); L = []
def P(s): print(s); L.append(s)
P("POST HOC, information only. (1 - A)/s: how far the curves are from the pull of that mu_K.")
for f in FOOTS:
    _, qs, _ = prepare(f); r = {q["name"]: q["r"][-1] / q["R3"] for q in qs}; nm = J[f]["names"]; per = J[f]["per"]
    for g in (2.28, 2.58, 3.5, 5):
        j = GRID.index(g); A = np.array([x[j]["A"] for x in per]); s = np.array([x[j]["s"] for x in per]); w = 1 / s ** 2; m = (w * A).sum() / w.sum(); e = 1 / np.sqrt(w.sum()); Q = (w * (A - m) ** 2).sum(); eb = e * np.sqrt(Q / (len(A) - 1))
        far = np.array([r[n] >= 0.5 for n in nm]); mf = together(A[far], s[far]); wt = w / w.sum(); k = wt.argmax()
        P(f"{f:9s} mu_K {g:4g}: no added scatter A {m:+.2f} +- {e:.2f} ({(1 - m) / e:.1f}), error widened by the misfit +- {eb:.2f} ({(1 - m) / eb:.1f}), chi2 {Q:.0f}/{len(A) - 1}, {nm[k]} carries {100 * wt[k]:.0f} per cent | {far.sum()} curves to 0.5 R_3 or more, with scatter: {mf[0]:+.2f} +- {mf[1]:.2f} ({(1 - mf[0]) / mf[1]:.1f})")
open("oprb_curves_posthoc.out", "w").write("\n".join(L) + "\n")
