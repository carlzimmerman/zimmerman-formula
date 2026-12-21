#!/usr/bin/env python3
"""GDC1 post hoc diagnosis (DEPARTURES.md): where in radius does the raw route exceed the published gas? Net counts per annulus over the
counts predicted by the published gas (slope 2.777), and the exposure at the cluster itself.  python3 -I gdc1_annuli.py -> gdc1_annuli.out"""
import importlib.util, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); a_ = sys.argv; sys.argv = ["x", "none"]
s = importlib.util.spec_from_file_location("g", os.path.join(HERE, "gdc1_fit.py")); G = importlib.util.module_from_spec(s); s.loader.exec_module(G); sys.argv = a_; F = G.F
T = json.load(open(os.path.join(HERE, "gdc1_targets.json"))); CAT = G.catalogue(); PR = {**G.load("P"), **G.load("X")}; OUT = []
def P(s): print(s); OUT.append(s)
E = list(F.EDGES); P("ratio = net counts / counts predicted by the published gas, per annulus (Mpc); 1.0 means the raw photons agree with the published gas")
P(f"{'cluster':18s} {'Mg_pub':>8s} {'R5':>5s} {'Mg_cat':>8s} {'R5cat':>5s} {'X(<0.5Mpc)/X(bkg)':>17s} | " + " ".join(f"{E[i]:.2f}-{E[i+1]:.2f}".rjust(12) for i in range(len(E) - 1)))
for t in T:
    k = G.key(t)
    if t["set"] not in "PX" or k not in PR: continue
    p = dict(PR[k]); r = [G.rows70(x) for x in t["rows"]]; Mg, R5 = float(np.exp(np.mean([np.log(a) for a, _ in r]))), float(np.mean([b for _, b in r])); p["Mgas500"], p["R500"], p["X_sel"] = Mg, R5, p["X_m1.0"]
    K = F.model_K(p, 4.0)[0]; idx, nb = F.annuli(p, F.EDGES, (4.0, 6.0), F.EDGES[0]); C, X, M = (F.bins(np.asarray(v, float), idx, nb) for v in (p["C_m1.0"], p["X_sel"], K))
    area = np.pi * (F.EDGE[1:] ** 2 - F.EDGE[:-1] ** 2) * float(p["amin_per_mpc"]) ** 2; ex = lambda q: float(np.asarray(p["X_sel"])[q].sum() / area[q].sum()); RC = F.RC
    b = (C[-1] - M[-1]) / X[-1] if X[-1] > 0 else np.nan; c = CAT.get(t["erass"], dict(Mg=np.nan, R5=np.nan)); cells = []
    for j in range(nb - 1):
        n = C[j] - b * X[j]; e = np.sqrt(max(C[j], 1)); cells.append(f"{n / M[j]:+.2f}+-{e / M[j]:.2f}" if M[j] > 0.02 * e and X[j] > 0 else "-")
    P(f"{t['set']} {k[:16]:16s} {Mg:8.2e} {R5:5.2f} {c['Mg']:8.2e} {c['R5']:5.2f} {ex(RC < 0.5):8.1f}/{ex(idx == nb - 1):7.1f}  | " + " ".join(x.rjust(12) for x in cells))
open(os.path.join(HERE, "gdc1_annuli.out"), "w").write("\n".join(OUT) + "\n")
