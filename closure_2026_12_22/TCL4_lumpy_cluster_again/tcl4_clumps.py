"""TCL4 D2 (DEPARTURES.md), after the fact, no vote: the largest cold clumps of every run at its last moment, wherever the heavy body stands.
For the four clumps with the most cold mass within 1 Mpc (and the body's own): cold mass within 100 kpc of the densest place against the law,
once fed by the ordinary matter there in the run, once by a full real body put there by hand.   python3 -W ignore -B tcl4_clumps.py -> tcl4_clumps.out
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import sys, glob, json, os, math; sys.dont_write_bytecode = True
import numpy as np, tcl4_lib as Q
from scipy.spatial import cKDTree
from multiprocessing import Pool
def one(p):
    n = os.path.basename(p)[:-8]; j = json.load(open(p[:-8] + ".json")); z = np.load(p); x, c, m = z["x"].astype(float), z["cold"], z["m"].astype(float); b, Mb = z["body"][:3].astype(float), float(z["body"][6]); k = j["kind"]; xc, mc, xo, mo = x[c], m[c], x[~c], m[~c]; T, TO = cKDTree(xc), cKDTree(xo); mn = mc.min()
    s = 2000 / Q.body_radius(k, j["last"][-1]["t"], Mb); u, inv = np.unique(np.floor(xc / 500).astype(int), axis=0, return_inverse=True); inv = inv.ravel(); M = np.bincount(inv, mc); out, seen = [], []; Of = Q.BODY[k]["Mt"] * float(Q.shape(k, np.array([100.]))[0])
    def at(y):
        q = T.query_ball_point(y, 100.); W = mc[q].sum(); O = mo[TO.query_ball_point(y, 100.)].sum() + Mb * Q.share_off(k, float(np.linalg.norm(y - b)), 100., s); R = {}
        for f in (Q.FT if "_nopush" in n else [j["foot"] if "foot" in j else "alt" if "_alt_" in n else "canonical"]): v = lambda o: math.log(max(Q.G * W / (Q.A0[f] * 1e4) / Q.KL(Q.G * o / (Q.A0[f] * 1e4)), 1e-3)); R[f] = (v(O) if O > 0 else float("nan"), v(Of))
        return dict(mid=np.linalg.norm(y) / 1e3, body=np.linalg.norm(y - b) / 1e3, W=W, n=len(q), heavy=mc[q][mc[q] > 2 * mn].sum() / W, M1=mc[T.query_ball_point(y, 1000.)].sum(), R=R)
    for t in np.argsort(-M)[:80]:
        i = np.flatnonzero(inv == t); w = np.array([mc[q].sum() for q in T.query_ball_point(xc[i], 100.)]); y = xc[i[int(w.argmax())]]
        if any(np.linalg.norm(y - q) < 1000 for q in seen): continue
        seen.append(y); out.append(at(y))
        if len(out) == 10: break
    out.sort(key=lambda r: -r["M1"]); return n, out[:4], at(Q.densest(x, m, c, b)[0])
if __name__ == "__main__":
    L = []; P = lambda s="": (print(s), L.append(s)); top = {}
    with Pool(6) as pool:
        for n, o, own in pool.imap(one, sorted(glob.glob(Q.RUNS + "/*_end.npz"))):
            P(n)
            for lab, r in [("clump", r) for r in o] + [("body's own", own)]:
                P("   %-10s %4.1f Mpc from the middle, %5.2f from the body: cold %.2e in 100 kpc (%d points, heavy %.2f), %.2e in 1 Mpc; ln K/K_law %s" % (lab, r["mid"], r["body"], r["W"], r["n"], r["heavy"], r["M1"], "; ".join("%s %+.2f as it is, %+.2f with a full body" % (f, *v) for f, v in r["R"].items())))
                for f, v in r["R"].items():
                    g = (f, "no push" if "_nopush" in n else "2 Gyr" if "_t2_" in n else "no loss"); d = top.setdefault(g, [[], []]); d[0].append(v[0]); d[1].append(v[1])
    P("\nhighest of all clumps read (real clusters: 1.43 and 1.86 on canonical, 1.32 and 1.73 on alt)")
    for g in sorted(top): P("   %-10s %-8s as it is %+.2f, with a full body %+.2f (%d clumps)" % (*g, np.nanmax(top[g][0]), max(top[g][1]), len(top[g][0])))
    P("\nTCL4; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(Q.HERE + "/tcl4_clumps.out", "w").write("\n".join(L) + "\n")
