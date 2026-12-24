"""WBM13: reading the weak pairs on any part of the old lists (U near, R far) and the never-used list (N), against wbm13_dress.py's skies.
Two readings, as before. FIT: WBM3's frozen fit of the pull curve. MATCHED: weak pairs (pull below a0) against their 3 most alike strong pairs (above 4 a0), WBM5's way.
Share: 0 Newton, 1 the law, from the skies read in the same way. Statistical errors of the lists are independent, the registered systematic errors fully shared (N takes the near ones, as WBM7).
Real speeds leave only through real()."""
import os, sys
import numpy as np
H13 = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(H13)); O13 = os.path.join(ROOT, "_external_data/wbm13"); W10 = os.path.join(ROOT, "closure_2026_12_24/WBM10_why_the_readings_differ"); sys.path.insert(0, W10); _cwd = os.getcwd(); os.chdir(W10)
import wbm10_lib as T10  # noqa: E402
os.chdir(_cwd); L9, M5, W, A0, FOOTS = T10.L9, T10.M5, T10.W, T10.A0, T10.FOOTS; M5.DUNIT["N"] = 50.; W.EXT["N"] = os.path.join(ROOT, "real_research/data/widebinaries/dr4cs1_shell/side/real_research/data/widebinaries/dr4_extract")
SYS = dict(L9.SYS); SYS["N"] = L9.SYS["U"]; ZO, ZN, ZA = ("U", "R"), ("N",), ("U", "R", "N"); STEPS = ("fit", "all strong", "ten nearest", "matched"); PCOL = ("MGb", "MGf", "colb", "colf", "dist", "lnerr", "ruwe", "gN", "sep", "M")
FILES = {z: np.load(os.path.join(ROOT, "_external_data", "wbm7/pairs7.npz" if z == "N" else "wbm_shared/pairs.npz")) for z in ZA}


def props():
    P = {}; W.H.models()
    for z in ZA: p = M5.props(FILES[z], z); P[z] = {k: p[k] for k in PCOL}
    return P


def real(z): return W.arr({k: FILES[z]["%s_main|%s" % (z, k)] for k in W.COLS})[1]


def sky(case, z, h, n=None):
    f = sorted(x for x in os.listdir(O13) if x.startswith("part_%s_%s_" % (case, z))); return np.concatenate([np.load(os.path.join(O13, x))[h] for x in f])[:n].astype(float)


def cut(p, k): return {a: b[k] for a, b in p.items()}


def sets(p, z, f):
    """p: the pairs kept. Weak pairs, strong pairs and the weights of the three ways of choosing partners"""
    y = p["gN"] / A0[f]; wk, st = y < 1, y > 4; b = np.flatnonzero(st); a, j, w, found = M5.match(p, wk, st, z); q = np.zeros(len(y)); np.add.at(q, j.ravel(), w.ravel()); d, j = T10.cKDTree(M5.feats(p, b, z)).query(M5.feats(p, np.flatnonzero(wk), z), k=10); t = np.zeros(len(y)); np.add.at(t, b[j.ravel()], 1.)
    return dict(all=np.flatnonzero(wk), weak=a, b=b, w3=q[b] / q.sum(), w10=t[b] / t.sum(), found=found, eff=1 / ((q[b] / q.sum()) ** 2).sum())


def wmid(R, w):
    o = np.argsort(R, 1); v = np.take_along_axis(R, o, 1); q = w[o]; c = np.cumsum(q, 1); h = c[:, -1] / 2; t = c - q / 2; i = np.clip((t < h[:, None]).sum(1), 1, R.shape[1] - 1); j = np.arange(len(R)); f = (h - t[j, i - 1]) / (t[j, i] - t[j, i - 1]); return v[j, i - 1] + f * (v[j, i] - v[j, i - 1])


def fit(p, v, f, seeds=2, k=None):
    g = p["gN"] if k is None else p["gN"][k]; u = v if k is None else v[k]; return float(np.mean([W.H.gamma_fit(g.astype(float), u.astype(float), f, np.random.default_rng([7, i]))[0] for i in range(seeds)]))


def values(p, s, V, f, dofit=True, seeds=2):
    """V: rows of scaled speeds of the kept pairs -> one number per row and step"""
    x = np.log(np.maximum(V, 1e-4)); b = x[:, s["b"]]; al = np.median(x[:, s["all"]], 1); o = {"all strong": al - np.median(b, 1), "ten nearest": al - wmid(b, s["w10"]), "matched": np.median(x[:, s["weak"]], 1) - wmid(b, s["w3"])}
    if dofit: o["fit"] = np.array([fit(p, r, f, seeds) for r in V])
    return o


def share(f, real_, N, B, step, zones):
    """real_[z]: number; N[z], B[z]: one per sky. -> share, errors from Newton and from the law, and the maker of shares for any set of skies"""
    d = {z: B[z].mean() - N[z].mean() for z in zones}; e = {z: N[z].std(ddof=1) for z in zones}; sy = {z: SYS[z][f] * (1 if step == "fit" else d[z] / (L9.GAM[f] - 1)) for z in zones}; w = {z: 1 / (e[z] ** 2 + sy[z] ** 2) for z in zones}; t = sum(w.values()); w = {z: x / t for z, x in w.items()}
    J = lambda S: sum(w[z] * S[z] for z in zones); D, Sy, n, b = J(d), J(sy), J(N), J(B); r = J(real_); A = float((r - n.mean()) / D); sN, sB = n.std(ddof=1), b.std(ddof=1)
    return dict(A=A, stat=float(max(sN, sB) / abs(D)), err=float(np.hypot(max(sN, sB), Sy) / abs(D)), zN=float((r - n.mean()) / np.hypot(sN, Sy)), zB=float((r - b.mean()) / np.hypot(sB, Sy)), skyN=(n - n.mean()) / D, skyB=(b - n.mean()) / D)


def gap(S, step="matched"):
    """matched minus fit, its error (skies of Newton or the law, the larger)"""
    a, b = S[step], S["fit"]; return a["A"] - b["A"], float(max(np.std(a[k] - b[k], ddof=1) for k in ("skyN", "skyB")))
