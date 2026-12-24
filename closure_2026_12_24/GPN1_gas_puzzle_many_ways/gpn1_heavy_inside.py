"""GPN1, a look with no vote: heavy stars and a small a0 against the INSIDE of discs (SPARC whole curves). python3 -W ignore -B gpn1_heavy_inside.py -> gpn1_heavy_inside.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math; sys.dont_write_bytecode = True
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); R_ = os.path.dirname(os.path.dirname(HERE)); G_ = os.path.join(R_, "closure_2026_12_22", "GSH1_gas_share_of_equal_discs"); sys.path.insert(0, G_); os.chdir(HERE); import numpy as np, gsh1 as A
P_ = A.P; L10 = np.log10; G = []; OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
for n, m in P_.meta().items():
    fn = os.path.join(P_.DATA, "sparc_data", n + "_rotmod.dat")
    if not os.path.exists(fn) or m["Q"] > 2 or m["inc"] < 30: continue
    d = np.loadtxt(fn, ndmin=2); G.append(dict(r=d[:, 0], v=d[:, 1], ev=d[:, 2], st=.5 * d[:, 4] * abs(d[:, 4]) + .7 * d[:, 5] * abs(d[:, 5]), gs=d[:, 3] * abs(d[:, 3]), Ms=.5 * m["L"], Mg=1.33 * m["MHI"], Rd=m["Rd"]))
Ms, Mg = (np.array([g[k] for g in G]) for k in ("Ms", "Mg")); mb = L10(Ms + Mg); x = L10(Mg / Ms) - A.mid(np.clip(mb, 8.5, 11.5)); W = 3.0857e13; rng = np.random.default_rng(2)
def miss(s, a):
    o, pts = [], []
    for g in G:
        b = g["st"] * 10 ** s + g["gs"]; k = (b > 0) & (g["v"] > 0); y = np.full(len(b), np.nan); y[k] = L10(g["v"][k] / P_.law(b[k], g["r"][k], a * 1e-10 * W)); i = k & (g["r"] <= 2.2 * g["Rd"]); o.append((np.nanmedian(y[i]) if i.sum() > 1 else np.nan, y[-1])); pts.append(np.nanmean(np.minimum((y / .08) ** 2, 9)) if k.any() else np.nan)
    return np.array(o).T, np.array(pts)
def slope(y, cut): k = np.isfinite(y) & cut; return A.beta(y[k], x[k], np.maximum(mb[k], 7), None, .5, 5)
big, small = mb >= 10.3, mb < 9.5; P("%d SPARC discs. log speed seen less the law's; negative inside = the law too fast there" % len(G)); P("%5s %5s | %-26s | %-26s | %-22s | %s" % ("stars", "a0", "inside 2.2 lengths: big, small", "last ring: big, small", "slope on x: edge, edge less inside", "badness of whole curves (mean, one number for all discs)"))
B = {}
for s in (0., .1, .2, .3):
    for a in (.4, .6, .8, .936, 1.131, 1.3):
        (I, E), c = miss(s, a); B[s, a] = c; P("%5.1f %5.3f | %+.3f %+.3f              | %+.3f %+.3f              | %+.3f %+.3f          | %.2f" % (s, a, np.nanmedian(I[big]), np.nanmedian(I[small]), np.nanmedian(E[big]), np.nanmedian(E[small]), slope(E, mb > 9), slope(E - I, mb > 9), np.nanmean(c)))
k = min(B, key=lambda q: np.nanmean(B[q])); P("best whole curves: stars %+.1f, a0 %.3f" % k)
for q in ((.2, .6), (.1, .8), (0., .936)):
    d = B[q] - B[k]; d = d[np.isfinite(d)]; P("  stars %+.1f, a0 %.3f worse than that by %.2f +- %.2f per disc (%.1f errors)" % (*q, d.mean(), d.std() / len(d) ** .5, d.mean() / max(d.std() / len(d) ** .5, 1e-9)))
P("GPN1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(os.path.join(HERE, "gpn1_heavy_inside.out"), "w").write("\n".join(OUT) + "\n")
