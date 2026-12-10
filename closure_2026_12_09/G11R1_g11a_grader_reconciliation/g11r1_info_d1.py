#!/usr/bin/env python3
"""G11R1 DEPARTURE D1 (post hoc, information only; no word depends on it). On chain A (W1 counts, B21, KRR1 grade,
CENTRAL), L scaling only: does ANY non-negative shell profile close G11a when (a) one inner shell 0.1-0.3 Mpc is added
to the six frozen shells, and (b) the amplitudes are free per lens mass bin (each bin's lenses and their neighbours take
that bin's amplitudes)? Bin b's 15 rows depend only on bin b's stack, so (b) is block-diagonal in the same unit responses.
    nice -n 15 python3 -I -B g11r1_info_d1.py   -> g11r1_info_d1.json / .out.   Adopts nothing."""
import json, math, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
SRC = open(os.path.join(HERE, "g11r1.py")).read(); CUT = SRC.index("# ======================================================================== 1. THE WALK")
G = {"__file__": os.path.join(HERE, "g11r1.py"), "__name__": "g11r1_lib"}
exec(compile(SRC[:CUT], G["__file__"], "exec"), G)
import numpy as np
from scipy.optimize import nnls
from scipy.stats import chi2 as CHI2
P = G["P"]; LOG = G["LOG"]; LOG.clear(); T0 = time.time()
NS, lin, model_full, g_krr, gline, gsum = G["NS"], G["lin"], G["model_full"], G["g_krr"], G["gline"], G["gsum"]
G["EDGES"] = np.array([0.1, 0.3, 0.5, 0.75, 1.1, 1.6, 2.3, 3.0]); G["NSH"] = 7; NSH = 7; EDGES = G["EDGES"]
dB21, COVB, GIDX, ALL = NS["dvec"], NS["COV"], NS["GIDX"], NS["ALLIDX"]
OUT = dict(lane="G11R1", part="D1 information", runs={})
P("G11R1 D1 (post hoc, information only): 7 shells 0.1-3 Mpc, L scaling, chain W1; shared and per-bin amplitudes")
for f in ("canonical", "alt"):
    v0 = lin(model_full(f, "W1")); cols = []
    for j in range(NSH):
        a = np.zeros(NSH); a[j] = 1.0; cols.append(lin(model_full(f, "W1", a=a, scale="L")) - v0)
    Ul = np.array(cols).T
    CA = COVB[np.ix_(ALL, ALL)]; Li = np.linalg.inv(np.linalg.cholesky(CA))
    # (a) shared amplitudes, 7 shells
    an, _ = nnls(Li @ Ul[ALL], Li @ (dB21[ALL] - v0[ALL]), maxiter=10000)
    g = g_krr(lin(model_full(f, "W1", a=an, scale="L"))); OUT["runs"][f"shared7|{f}"] = dict(a=an, grade=gsum(g))
    P(f"  [{f}] shared, 7 shells: a {np.round(an, 2).tolist()}\n      full regrade: {gline(g)}")
    # (b) per-bin amplitudes (block-diagonal: bin b's rows scale only with bin b's amplitudes)
    Ub = np.zeros((60, 4 * NSH))
    for b in range(4):
        rows = np.arange(b * 15, (b + 1) * 15); Ub[rows, b * NSH:(b + 1) * NSH] = Ul[rows]
    ab, _ = nnls(Li @ Ub[ALL], Li @ (dB21[ALL] - v0[ALL]), maxiter=20000)
    m = v0 + Ub @ ab; g = g_krr(m)
    OUT["runs"][f"perbin7|{f}"] = dict(a=ab.reshape(4, NSH), grade=gsum(g),
                                       dM_over_Mb_at_3Mpc=[float(x) for x in ab.reshape(4, NSH).sum(1)])
    P(f"  [{f}] per-bin, 7 shells (linear model, exact by block linearity): {gline(g)}")
    for b in range(4): P(f"      bin {b + 1}: a {np.round(ab.reshape(4, NSH)[b], 2).tolist()}, added M_L(<3 Mpc) = {ab.reshape(4, NSH)[b].sum():.1f} M_b")
OUT["log"] = LOG
json.dump(OUT, open(os.path.join(HERE, "g11r1_info_d1.json"), "w"), indent=1, default=G["jd"])
open(os.path.join(HERE, "g11r1_info_d1.out"), "w").write("\n".join(LOG) + "\n")
P(f"done [{time.time() - T0:.0f} s]")
