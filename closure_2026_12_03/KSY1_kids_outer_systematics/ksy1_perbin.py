#!/usr/bin/env python3
"""KSY1 information (post hoc, after the main run): per mass bin, the subset / W10 ratio of the re-measured ESD summed over
G1M and over the inner group I, with patch-jackknife sigma (shape check: which bins carry T4).
  nice -n 17 python3 -I -B ksy1_perbin.py > ksy1_perbin.out
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing."""
import os, numpy as np
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); D = os.path.join(REPO, "real_research", "data", "lensing_rar")
ST = np.load(os.path.join(D, "ksy1_perlens_R.npz")); KG = float(ST["KG2SUN"]); NL = 181477; NP = 50
lm = np.load(os.path.join(D, "lr_lenses.npz"))["logM"]; EDG = [8.5, 10.3, 10.6, 10.8, 11.0]; BIN = np.full(NL, -1)
for i in range(4): BIN[(lm >= EDG[i]) & (lm < EDG[i + 1])] = i
HF = np.load(os.path.join(REPO, "closure_2026_11_19", "LTP1_late_type_lensing_prediction", "evidence", "hostfree.npz"))["dmin"] >= 230.0
FL = np.load(os.path.join(D, "cfg96_isoflags.npz")); pa = ST["patch"]
e = ST["R_edges"]; Rc = np.sqrt(e[1:] * e[:-1]); g1 = (Rc >= 0.5) & (Rc <= 1.1); inn = (Rc >= 0.08) & (Rc <= 0.45)
def prof(mask, b):
    ix = np.where(mask & (BIN == b))[0]; G = ST["WGt"][ix]; W = ST["WW"][ix]
    pg = np.zeros((NP, 15)); pw = np.zeros((NP, 15)); np.add.at(pg, pa[ix], G); np.add.at(pw, pa[ix], W)
    return G.sum(0) / W.sum(0) * KG, (G.sum(0) - pg) / (W.sum(0) - pw) * KG, len(ix)
ALL = np.ones(NL, bool)
for b in range(4):
    eW, lW, nW = prof(ALL, b)
    for tag, mk in (("f30", FL["f30"].astype(bool)), ("HF", HF)):
        eS, lS, nS = prof(mk, b)
        q = eS[g1].sum() / eW[g1].sum(); qi = eS[inn].sum() / eW[inn].sum()
        reps = np.array([lS[k][g1].sum() / lW[k][g1].sum() for k in range(NP)]); s = np.sqrt((NP - 1) / NP * ((reps - reps.mean()) ** 2).sum())
        repi = np.array([lS[k][inn].sum() / lW[k][inn].sum() for k in range(NP)]); si = np.sqrt((NP - 1) / NP * ((repi - repi.mean()) ** 2).sum())
        print(f"bin {b+1} {tag}: N {nS:6d}/{nW}; ESD ratio summed over G1M {q:.3f} +- {s:.3f}; over inner I {qi:.3f} +- {si:.3f}; W10 G1M ESD {eW[g1].round(2)}")
