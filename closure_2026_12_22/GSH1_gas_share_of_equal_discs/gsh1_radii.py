#!/usr/bin/env python3
"""GSH1, after the fact, SPARC only: where in the disc does the law's miss go with gas share, and would heavier stars in gas-poor discs mend the edge without spoiling the inside? Changes no word.
python3 -B gsh1_radii.py   Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys, os; sys.dont_write_bytecode = True
import gsh1 as A, numpy as np
P = A.P; L10 = np.log10; S = P.Out(); G = []
for n, m in P.meta().items():
    fn = os.path.join(P.DATA, "sparc_data", n + "_rotmod.dat")
    if not os.path.exists(fn) or m["Q"] > 2 or m["inc"] < 30: continue
    d = np.loadtxt(fn, ndmin=2); st = 0.5 * d[:, 4] * abs(d[:, 4]) + 0.7 * d[:, 5] * abs(d[:, 5]); gs = d[:, 3] * abs(d[:, 3]); G.append(dict(n=n, r=d[:, 0], v=d[:, 1], st=st, gs=gs, Ms=0.5 * m["L"], Mg=1.33 * m["MHI"], Rd=m["Rd"], inc=m["inc"]))
Ms, Mg, inc = (np.array([g[k] for g in G]) for k in ("Ms", "Mg", "inc")); mb = L10(Ms + Mg); x = L10(Mg / Ms) - A.mid(np.clip(mb, 8.5, 11.5)); S(f"{len(G)} SPARC galaxies, quality 1 or 2, tilt 30 or more: the sample of lane GM1. Speeds, dex per factor ten in gas over stars at one mass; own level per 0.5 dex of mass")
def miss(kap, a0):
    """per galaxy: miss inside 2.2 disc lengths, median of all radii, outermost point; star masses times 10^(-kap x)"""
    o = []
    for g, xx in zip(G, x):
        b = g["st"] * 10 ** (-kap * xx) + g["gs"]; k = (b > 0) & (g["v"] > 0); y = np.full(len(b), np.nan); y[k] = L10(g["v"][k] / P.law(b[k], g["r"][k], a0)); i = k & (g["r"] <= 2.2 * g["Rd"]); o.append((np.nanmedian(y[i]) if i.sum() > 1 else np.nan, np.nanmedian(y) if k.any() else np.nan, y[-1]))
    return np.array(o).T
def slope(y, cut):
    k = np.isfinite(y) & cut; y, z, q = y[k], x[k], np.maximum(mb[k], 7); r = np.random.default_rng(1); n = len(y); return f"{A.beta(y, z, q, None, 0.5, 5):+.3f} +- {np.std([A.beta(y, z, q, np.bincount(r.integers(0, n, n), minlength=n).astype(float), 0.5, 5) for _ in range(200)]):.3f} ({n})"
for ft, a0 in P.A0.items():
    for kap in (0.0, 0.1, 0.2, 0.3, 0.4, 0.5):
        Y = miss(kap, a0)
        for lab, cut in (("all masses", mb > 0), ("above 10^9", mb > 9)): S(f"  [{ft:9s}] star masses times (gas share)^-{kap:.1f}, {lab:10s}: inside 2.2 disc lengths {slope(Y[0], cut)}, all radii {slope(Y[1], cut)}, outermost point {slope(Y[2], cut)}, outermost minus inside {slope(Y[2] - Y[0], cut)}")
open(os.path.join(A.HERE, "gsh1_radii.out"), "w").write("\n".join(S.L) + "\nAfter the fact. Adopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
