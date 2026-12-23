"""CLR1 addendum 2, after the fact, no vote: the ground between the two candidates. Candidate 1 is theta 0 (one stiffness everywhere); candidate 2, soft where it is held, was run by KWH1 from theta 0.5 up. Here theta 0.4, 0.25 and 0.1: light of lone galaxies and clusters, no lone pair, no collision.
  python3 -W ignore -B addendum2_between.py table NPROC | light THETA | clusters THETA | read
Halos, light and clusters are KWH1's own programs, unchanged, with other values of theta; its store is pointed at _external_data/clr1_between, so nothing lands in KWH1's. Where no halo of the asked share exists the nearest that exists is taken with its own share, as in KWH1 (DEPARTURES 4 there). For the largest mu r_M (above about 0.9, no galaxy here) with no halo at all the table of the next smaller one stands in.
Light is scored against KWH1's reference (the better of ordinary halos and the best setting of its list, or a better one here), weakest of its seven rows. Clusters as KWH1 counts them, the same with a common error of 0.3, and by the core only (as addendum2_core_only.py). Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math; sys.dont_write_bytecode = True; H = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(H); KD = UP + "/KWH1_whole_halo_of_the_soft_clock"; MY = os.path.dirname(UP) + "/_external_data/clr1_between"; os.makedirs(MY, exist_ok=True); THS = (.4, .25, .1); L = []
END = "CLR1 addendum 2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
def P(s=""): print(s, flush=True); L.append(s)
def lib():
    sys.path.insert(0, KD); import kwh1_lib as KL; KL.STORE = MY; import kwh1_table as K; K.STORE = MY; return K
def one(a):
    th, i = a; K = lib(); import numpy as np; f = "%s/w_%g_%03d.npz" % (MY, th, i)
    if os.path.exists(f): return "theta %g, %d there" % a
    try: o, G = K.family(K.MT[i], th)
    except IndexError: return "theta %g, %d, m %.4f: NO HALO" % (th, i, K.MT[i])
    if not np.isfinite(o[:, 1]).any(): return "theta %g, %d, m %.4f: NO HALO" % (th, i, K.MT[i])
    np.savez(f + ".tmp.npz", o=o, G=G); os.replace(f + ".tmp.npz", f); return "theta %g, %d, m %.4f: %d of %d shares, farthest from the asked one by a factor %.1f" % (th, i, K.MT[i], np.isfinite(o[:, 1]).sum(), len(K.XT), np.exp(np.nanmax(abs(np.log(o[:, 6] / o[:, 0])))))
if __name__ == "__main__":
    A = sys.argv[1:]; mode = A[0]; hyp = lambda *a: math.sqrt(sum(x * x for x in a))
    if mode == "table":
        import shutil; from multiprocessing import Pool
        for th in THS: lib(); import kwh1_lib as KL; KL.outside(th)          # one outside table per theta, made once
        with Pool(int(A[1]), maxtasksperchild=6) as p:
            for t in p.imap_unordered(one, [(th, i) for th in THS for i in range(91)], chunksize=1): print(t, flush=True)
        for th in THS:
            for i in range(1, 91):
                f = "%s/w_%g_%03d.npz" % (MY, th, i)
                if not os.path.exists(f): shutil.copy("%s/w_%g_%03d.npz" % (MY, th, i - 1), f); print("theta %g, %d: table of the next smaller one stands in" % (th, i))
        print("tables ready")
    if mode == "light":
        MYTH = float(A[1]); sys.argv = ["x"]; sys.path.insert(0, KD); import kwh1_light as KL;      # reads KWH1's own store once, on import; from here on mine
        from kwh1_light import *; KL.K.STORE = MY; F5.ONE_ = One(); D = Data(); CO = CP["CO"]; c = D.c; memo = {}; J = json.load(open(KD + "/kwh1_light_real.json")); t = {}; X_ = {}
        for nm, o in ROWS(c).items():
            key = (id(o.get("sel")), o.get("src", "0.2"), o.get("scat", .15))
            if key not in memo: B = [D.bin(b, 0, o.get("sel"), key[1], key[2]) for b in range(NB)]; memo[key] = B, {(f, m): [wmodel(f, m, MYTH, B[b]["h"]) for b in range(NB)] for f in FT for m in MU7}, [model("ORD", None, None, B[b]["h"]) for b in range(NB)]
            B, M, O_ = memo[key]; r = o.get("r", V); F = Fit([x["y"] for x in B], [inv(x["C"], x["n"], r) for x in B], r, CO[o.get("co", 0)], o.get("sA", .15))
            for ft in FT:
                od = F(O_); w0 = J["rows"][nm][ft]; assert abs(od - w0["ORD"]["chi2"]) < .05, "KWH1's own number for ordinary halos does not come back: %.2f %.2f" % (od, w0["ORD"]["chi2"]); q = {m: F(M[ft, m]) for m in MU7}; best = min([od] + [v["chi2"] for v in w0["W"].values()] + list(q.values())); t.setdefault(ft, {})[nm] = {m: math.sqrt(max(v - best, 0)) for m, v in q.items()}
                if nm == "main":
                    for m in MU7: z = F(M[ft, m], True); X_["%s|%g" % (ft, m)] = dict(N=[float(x) for x in z["N"]], X=[float(tab(MYTH)[0][j]) for j in z["X"]])
            print(nm, "done", flush=True)
        R = {f: {"%g" % m: min(t[f][n][m] for n in t[f]) for m in MU7} for f in FT}; json.dump(dict(R, fits=X_), open(MY + "/light_%g.json" % MYTH, "w")); print(R); print(X_)
    if mode == "clusters":
        TH = float(A[1]); import numpy as np; sys.argv = ["x"]; sys.path.insert(0, KD); import kwh1_clusters as K; NAMES = K.NAMES; CC = {k: dict(c, core=150.) for k, c in K.load().items() if k in NAMES}; out = {}
        for f in K.A0:
            for mu in K.MU7:
                r = []
                for outer in ("R500", "core"):
                    a = np.array([K.A_of(CC[k], K.A0[f], mu, TH, outer=outer)[0] for k in NAMES]); n = []
                    for i, k in enumerate(NAMES):
                        Mm, e, q = K.plant(CC[k], K.A0[f], mu, TH); z = dict(CC[k], M=Mm); w = [K.A_of(z, K.A0[f], mu, TH, K.draws(z, np.random.default_rng([K.SEED, i, j]), 300, mo), outer=outer)[:, 0] for j, mo in enumerate(("smooth", "common"))]; n.append((max(x.mean() for x in w), max(x.std() for x in w), abs(q - 1) < .01 and 150 < e < CC[k]["R200"]))
                    off, sd, ok = (np.array([x[j] for x in n]) for j in range(3)); ok = ok.astype(bool); g = ok if ok.any() else np.ones(len(NAMES), bool); off, sd = np.where(ok, off, off[g].mean()), np.where(ok, sd, sd[g].mean()); r += [float(K.count(a[:, 0], off, sd)[0]), float(K.count(a[:, 0], off, sd, .3)[0])]
                out["%s|%g" % (f, mu)] = r + [float(np.median(a[:, 1])), int(ok.sum())]; print(f, mu, np.round(r, 2), "edge %.0f kpc, usable planted halos %d" % (np.median(a[:, 1]), ok.sum()), flush=True)
        json.dump(out, open(MY + "/clusters_%g.json" % TH, "w"))
    if mode == "read":
        import numpy as np; lib(); import kwh1_table as K; T = [p for p in open(H + "/addendum2_window.out").read().split("\n")]
        P("the ground between the two candidates: theta 0 is one stiffness everywhere, 0.5 the softest-switching clock of KWH1's list. Errors; no lone pair and no collision\n\nwhich halos exist: the widest range of shares (cold over ordinary mass) that no halo at rest has, at mu r_M 0.03, 0.08 and 0.2")
        for th in (.5,) + THS:
            g = []
            for m0 in (.03, .08, .2):
                i = int(np.argmin(abs(np.log(K.MT[:91] / m0)))); z = np.load("%s/w_%g_%03d.npz" % (MY if th != .5 else os.path.dirname(UP) + "/_external_data/kwh1", th, i))["o"]; x = np.unique(z[np.isfinite(z[:, 6]), 6]); x = x[(x > .3) & (x < 1e4)]; k = int(np.argmax(np.diff(np.log(x)))); g.append("%.1f to %.0f" % (x[k], x[k + 1]))
            P("  theta %g: %s" % (th, "; ".join(g)))
        P("\ncolumns: light of lone galaxies | clusters as KWH1 counts them (common error 0.3 in brackets), by the core only | light and clusters together, the same three ways | usable planted clusters of 12")
        for f in ("canonical", "alt"):
            P("\n" + f)
            for th in THS:
                if not (os.path.exists(MY + "/light_%g.json" % th) and os.path.exists(MY + "/clusters_%g.json" % th)): P("  theta %g: not run" % th); continue
                LI, CL = json.load(open(MY + "/light_%g.json" % th)), json.load(open(MY + "/clusters_%g.json" % th)); keep = []
                for mu in (2., 3.5, 5., 6.3, 8., 10., 16.):
                    li, r = LI[f]["%g" % mu], CL["%s|%g" % (f, mu)]; q = [hyp(li, r[i]) for i in range(3)]; keep.append((*q, mu)); P(f"  theta {th:g}, {mu:4g} per Mpc: {li:.2f} | {r[0]:.2f} ({r[1]:.2f}), {r[2]:.2f} | {q[0]:.2f} ({q[1]:.2f}), {q[2]:.2f} | {r[5]}")
                P("  theta %g, least: " % th + ", ".join("%.2f at %g" % min((k[i], k[3]) for k in keep) for i in range(3)))
        P("\n" + END); open(H + "/addendum2_between.out", "w").write("\n".join(L) + "\n")
