"""CXC3 runs and grade. FROZEN_CRITERIA.md (7357dc23f2), AMENDMENT_A1.md.
  python3 -B cxc3_grid.py run N        -> _external_data/cxc3/runs/*.json, N processes: 300 clock runs, 54 controls, then n = 3 without a vote
  python3 -B cxc3_grid.py after N      -> the rows that need runs of their own, at each cluster's kindest run
  python3 -B cxc3_grid.py grade | MUTATE  -> cxc3_grade.out / .json, cxc3_MUTATE.out (exit 1)
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, time, glob
for v in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from scipy.stats import chi2
HERE = os.path.dirname(os.path.abspath(__file__)); RUNS = os.path.dirname(os.path.dirname(HERE)) + "/_external_data/cxc3/runs"; os.makedirs(RUNS, exist_ok=True)
ML = {"even": (2.55, 2.55), "3to2": (3.5, 2.3), "5to1": (5.7, 1.2)}; RS = (.5, .3, 1., .4, .7); BS = (.3, 0., .15, .45); VS = (1., 2.2, 4.5, 1.5, 3.2)
END = "CXC3; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
nm = lambda cold, n, R, b, v, m, tag="": "%s_n%g_R%g_b%d_v%g_%s%s" % (cold, n, R, round(1000 * b), v, m, tag)
def jobs():
    J = [("clock", 1., R, b, v, m, "", {}) for R in RS for b in BS for v in VS for m in ML]; J += [("bodies", 1., R, b, v, m, "", {}) for R in (.5, .3, .7) for b in (.3, 0.) for v in (1., 1.5, 2.2) for m in ML]
    return J + [("clock", 3., R, b, v, m, "", {}) for R in (.5, 1., .75) for b in (.3, 0., .15) for v in VS for m in ML]
def one(j):
    import cxc3_lib as L
    cold, n, R, b, v, m, tag, k = j; p = RUNS + "/" + nm(cold, n, R, b, v, m, tag) + ".json"
    if os.path.exists(p): return None
    t = time.time(); o = L.run(n, R, b, v, ML[m], cold, **k); o["set"] = m; o["tag"] = tag; o["sec"] = time.time() - t; json.dump(o, open(p + ".tmp%d" % os.getpid(), "w")); os.replace(p + ".tmp%d" % os.getpid(), p); return "%s: closest %s, passing at %.0f km/s, %d looks, farthest %.0f kpc, mass %.4f, momentum %.4f, %d steps, %.0f s" % (nm(cold, n, R, b, v, m, tag), "%.0f kpc" % (1000 * o["near"]) if o["near"] is not None else "none", 1000 * o["vpass"], len(o["frames"]), 1000 * max([f[1] for f in o["frames"]] or [0]), o["mass"], o["mom"], o["steps"], o["sec"])
def pool(J, N):
    from multiprocessing import get_context
    t = time.time(); n = 0
    with get_context("spawn").Pool(N, maxtasksperchild=8) as q:
        for z in q.imap_unordered(one, J):
            n += 1
            if z: print("%d/%d %s; all %.0f s" % (n, len(J), z, time.time() - t), flush=True)
# a look: t, distance, speed apart, meeting number, way, then for each half: [gas lag, lens at 50, 100, 150] with peaks that stand out, the same with every maximum; last: mass still in the box, of the start. Looks with less than 0.99 do not count (matter flown out of the box)
def load(cold="clock", n=1., tags=("",)):
    r = []
    for p in sorted(glob.glob(RUNS + "/%s_n%g_*.json" % (cold, n))):
        o = json.load(open(p))
        if o["tag"] in tags and o["frames"]: o["F"] = np.array(o["frames"]); o["name"] = os.path.basename(p)[:-5]; r.append(o)
    return r
TILT = np.cos(np.radians(np.arange(0, 61, 5)))
def fit(o, sysd, sm=1, every=False, tilt=45, eb=1., noS=False, late=False, keep=.99):
    """smallest c of one run for one cluster: over moments, tilts and which half is which. Returns c, nu, details"""
    F = o["F"] if late else o["F"][o["F"][:, 3] < 2]; F = F[F[:, 21] > keep]; H = list(sysd["halves"].values()); D, dD = sysd["D"], sysd["dD"]; best = (9e9, len(H), None)
    if not len(F): return best
    k = 4 if every else 0; c = TILT[:tilt // 5 + 1][None, :]; near = np.abs(1000 * F[:, 1:2] * c / D - 1) <= dD
    for order in ((0, 1), (1, 0)):
        X = np.zeros(near.shape)
        for h, a in zip(H, order):
            s = 1000 * F[:, 5 + 8 * a + k][:, None] * c; x = np.maximum(1000 * F[:, 5 + 8 * a + k + 1 + sm][:, None] * c, 0); X = X + np.maximum(0, x - max(0, h["x"])) ** 2 / ((eb * h["e"]) ** 2 + 20 ** 2)
            X = X + (np.where(s >= 100, 0, 9e9) if noS else (s - h["s"]) ** 2 / ((eb * h["es"]) ** 2 + (.2 * h["s"]) ** 2))
        X = np.where(near, X, 9e9); i, j = np.unravel_index(X.argmin(), X.shape)
        if X[i, j] < best[0]: best = (float(X[i, j]), len(H), dict(run=o["name"], R=o["R"], t=float(F[i, 0]) * .97779, D=1000 * float(F[i, 1]), v=1000 * float(F[i, 2]), tilt=5 * int(j), way="out" if F[i, 4] > 0 else "back", halves=[(1000 * float(F[i, 5 + 8 * a + k]), 1000 * float(F[i, 5 + 8 * a + k + 1 + sm])) for _, a in zip(H, order)]))
    return best
def count(runs, data, pick=None, **k):
    """X, nu and each cluster's kindest run"""
    X, nu, w = 0., 0, {}
    for name, sysd in data.items(): b = min((fit(o, sysd, **k) for o in runs if pick is None or pick(o)), key=lambda z: z[0], default=(9e9, len(sysd["halves"]), None)); X += b[0]; nu += b[1]; w[name] = b
    return X, nu, w
def word(X, nu): p = chi2.sf(X, nu); return "SHUT" if p < 5.733e-7 else "WINDOW" if p > 2.70e-3 else "CANNOT TELL"
def err(X, nu):
    from scipy.stats import norm
    p = chi2.sf(X, nu); return float(norm.isf(p / 2)) if p > 1e-300 else 37.
if __name__ == "__main__":
    md = sys.argv[1]; DT = json.load(open(HERE + "/cxc3_data.json"))
    if md == "run": pool(jobs(), int(sys.argv[2])); print("runs ready"); sys.exit()
    C, B = load(), load("bodies"); LG = []; P = lambda s="": (print(s, flush=True), LG.append(s)); data = DT["count"]
    def variant(key): d = json.loads(json.dumps(data)); [d[c].__setitem__("halves", h) for c, h in DT[key].items()]; return d
    if md == "after":
        w = count(C, data)[2]; J = []
        for z in w.values():
            o = next(o for o in C if o["name"] == z[2]["run"]); a = ("clock", 1., o["R"], o["b"], o["vf"], o["set"])
            for tag, k in (("_gal1e12", dict(mg=.01)), ("_gal1e13", dict(mg=.1)), ("_gas12", dict(fgas=.12)), ("_gas22", dict(fgas=.22)), ("_finer", dict(dx=o["dx"] / 1.5))): J.append(a + (tag, k))
        J = [j for i, j in enumerate(J) if nm(*j[:7]) not in [nm(*q[:7]) for q in J[:i]]]; pool(J, int(sys.argv[2])); print("runs ready"); sys.exit()
    if md == "MUTATE":
        X, nu, w = count(B, data); P("bodies that pass through each other, graded as if they were a clock: X %.1f for %d halves, %.1f errors: %s; SHUT is refused: exit 1" % (X, nu, err(X, nu), word(X, nu))); P(END); open(HERE + "/cxc3_MUTATE.out", "w").write("\n".join(LG) + "\n"); sys.exit(1 if word(X, nu) == "WINDOW" else 0)
    bad = [o["name"] for o in C + B if o["mom"] > .01 and o["F"][-1, 21] > .99]; P("clock runs %d of 300, controls %d of 54; momentum off by more than 1 per cent in %d%s; looks left out because more than 1 per cent of the mass had flown out of the box: %d of %d" % (len(C), len(B), len(bad), ": " + ", ".join(bad[:12]) if bad else "", sum((o["F"][:, 21] <= .99).sum() for o in C), sum(len(o["F"]) for o in C))); C = [o for o in C if o["name"] not in bad]; B = [o for o in B if o["name"] not in bad]; OUT = dict(bad=bad)
    X, nu, w = count(B, data); ctl = word(X, nu); P("control, bodies that pass: X %.1f for %d halves (%.1f errors): %s; by cluster %s" % (X, nu, err(X, nu), ctl, "; ".join("%s %.1f (R %g)" % (a, z[0], z[2]["R"]) for a, z in w.items()))); OUT["control"] = dict(X=X, nu=nu, word=ctl)
    X, nu, w = count(C, data); W1 = word(X, nu); P("\nW1, THE OTHERS ALONE: X %.1f for %d halves, %.1f errors: %s" % (X, nu, err(X, nu), W1 if ctl == "WINDOW" else "NOT EVALUABLE (control)"))
    for a, z in w.items(): d = z[2]; P("   %-12s c %5.1f  %s, %s, %.0f kpc apart, %.2f Gyr after the passage, tilt %d; %s" % (a, z[0], d["run"], d["way"], d["D"], d["t"], d["tilt"], "; ".join("%s: gas lag %.0f (seen %d), lens lag %.0f (seen %d +- %d)" % (h, q[0], v["s"], q[1], v["x"], v["e"]) for (h, v), q in zip(data[a]["halves"].items(), d["halves"]))))
    W2 = {k: word(X + c, nu + 4) for k, c in (("kindest", 72.5), ("fragile reading", 49.))}; P("W2, WITH THE BULLET (CXC2, four numbers): 72.5 more: %.1f for %d, %.1f errors: %s; with its FRAGILE reading, 49.0: %.1f, %.1f errors: %s" % (X + 72.5, nu + 4, err(X + 72.5, nu + 4), W2["kindest"], X + 49, err(X + 49, nu + 4), W2["fragile reading"])); OUT.update(X=X, nu=nu, W1=W1, W2=W2, best={a: dict(c=z[0], **z[2]) for a, z in w.items()})
    P("\nrows: word of W1 (of W2, of W2 with 49.0)"); rows = {}
    def row(lab, r, vote=True): x, n = r[:2]; rows[lab] = dict(X=x, nu=n, W1=word(x, n), W2=word(x + 72.5, n + 4), W2f=word(x + 49, n + 4), vote=vote); P("   %-52s X %6.1f for %2d (%4.1f errors): %s (%s, %s)%s" % (lab, x, n, err(x, n), rows[lab]["W1"], rows[lab]["W2"], rows[lab]["W2f"], "" if vote else ", printed only"))
    row("maps smoothed by 50 kpc", count(C, data, sm=0)); row("maps smoothed by 150 kpc", count(C, data, sm=2)); row("every maximum is a peak", count(C, data, every=True)); row("tilt up to 60 degrees", count(C, data, tilt=60)); row("errors 1.5 times larger", count(C, data, eb=1.5)); row("no term in s", count(C, data, noS=True)); row("moments after the second meeting too", count(C, data, late=True)); row("looks with up to 10 per cent of the mass flown out", count(C, data, keep=.9)); row("brightest galaxy everywhere", count(C, variant("row_brightest_galaxy")))
    for a in data: row("without " + a, count(C, {b: v for b, v in data.items() if b != a}))
    for tag, lab in (("_gal1e12", "galaxies of 1e12"), ("_gal1e13", "galaxies of 1e13"), ("_gas12", "gas share 0.12"), ("_gas22", "gas share 0.22"), ("_finer", "cells 1.5 times finer")):
        Q = {o["name"][:-len(tag)]: o for o in load(tags=(tag,))}
        if Q: x = sum(min((fit(o, data[a]) for o in Q.values()), key=lambda z: z[0])[0] for a in data); row(lab + ", at the kindest runs", (x, nu))
    row("the page's formula with three distances", count(C, variant("row_three_distances")), False); row("Abell 56 N counted", count(C, variant("row_with_A56_N")), False); row("start speeds up to 2.2 only", count(C, data, pick=lambda o: o["vf"] < 2.3), False)
    P("\nby size of the clock, one R for all clusters:"); BR = {}
    for R in sorted(RS): x, n, ww = count(C, data, pick=lambda o: o["R"] == R); xb = count(B, data, pick=lambda o: o["R"] == R); BR[R] = x; P("   R %.1f: X %6.1f for %d, %4.1f errors: %s; by cluster %s; bodies of that size: %s" % (R, x, n, err(x, n), word(x, n), " ".join("%.1f" % z[0] for z in ww.values()), "%.1f (%.1f errors)" % (xb[0], err(*xb[:2])) if xb[0] < 9e8 else "not run"))
    OUT["byR"] = BR
    def lag(runs, sm=1):
        best = {}
        for o in runs:
            F = o["F"][(o["F"][:, 3] < 2) & (o["F"][:, 21] > .99)]
            for f in F:
                if f[5] >= .1 and f[13] >= .1: v = .5 * (max(0, f[6 + sm]) / f[5] + max(0, f[14 + sm]) / f[13]); best.setdefault(o["R"], []).append((v, o["name"], 1000 * f[1]))
        return best
    P("\nlens lag over gas lag, mean of the two halves, both gas lags at least 100 kpc, on the way out and back:"); g = lag(C); gb = lag(B); lo = []
    for R in sorted(g): v = np.array([z[0] for z in g[R]]); m = min(g[R]); lo.append(m); P("   clock, R %.1f: smallest %.2f (%s, %.0f kpc apart), tenth part %.2f, middle %.2f, %d looks%s" % (R, m[0], m[1], m[2], np.quantile(v, .1), np.median(v), len(v), "; bodies: smallest %.2f, middle %.2f" % (min(gb[R])[0], np.median([z[0] for z in gb[R]])) if R in gb else ""))
    m = min(lo)[0]; P("   the smallest of all, %.2f, against Harvey et al. 2015, -0.04 +- 0.07: %.1f errors; against Wittman et al. 2018, at most 0.23 to 0.29 at 95 per cent" % (m, (m + .04) / .07)); OUT["lag"] = {str(R): min(g[R]) for R in g}
    D3 = load("clock", 3.)
    if D3: x, n, ww = count(D3, data); P("\nclock with n = 3, no vote, %d runs: X %.1f for %d, %.1f errors: %s; kindest runs %s" % (len(D3), x, n, err(x, n), word(x, n), "; ".join("%s %.1f %s" % (a, z[0], z[2]["run"] if z[2] else "-") for a, z in ww.items()))); g3 = lag(D3); P("   lens lag over gas lag: " + "; ".join("R %.2f smallest %.2f, middle %.2f" % (R, min(g3[R])[0], np.median([z[0] for z in g3[R]])) for R in sorted(g3))); OUT["n3"] = dict(X=x, word=word(x, n))
    f1 = [a for a, r in rows.items() if r["vote"] and r["W1"] != W1]; f2 = [a for a, r in rows.items() if r["vote"] and r["W2"] != W2["kindest"]] + (["the Bullet's FRAGILE reading"] if W2["fragile reading"] != W2["kindest"] else []); P("\nLANE'S WORDS, both footings: W1 %s%s; W2 %s%s" % (W1 if ctl == "WINDOW" else "NOT EVALUABLE", ", FRAGILE (" + "; ".join(f1) + ")" if f1 else "", W2["kindest"] if ctl == "WINDOW" else "NOT EVALUABLE", ", FRAGILE (" + "; ".join(f2) + ")" if f2 else "")); OUT.update(rows=rows, fragile1=f1, fragile2=f2); json.dump(OUT, open(HERE + "/cxc3_grade.json", "w"), indent=0, default=float); P("\n" + END); open(HERE + "/cxc3_grade.out", "w").write("\n".join(LG) + "\n")
