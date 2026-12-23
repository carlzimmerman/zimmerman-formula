"""TCL4 D2, second part (asked for by the review; after the fact, no vote): EVERY cold point of the 16 voting runs as a centre, at the last moment.
(1) the most cold mass within 100 kpc of any place, against the cold mass that real clusters hold there: needs neither the body nor the law;
(2) the places that stand highest above the law for the ordinary matter found there, and whether the clock's limit lets them: K = cold pull / a0 against D0 = y0/(1 + y0) H/H0;
(3) the largest clumps of tcl4_clumps.py again, voting runs only.   python3 -W ignore -B tcl4_places.py -> tcl4_places.out
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import sys, os, json, math; sys.dont_write_bytecode = True
import numpy as np, tcl4_lib as Q, tcl4_grid as R, tcl4_clumps as U
from scipy.spatial import cKDTree
from multiprocessing import Pool
def path(k, f, t, s, tag=""):
    for w in range(5):
        p = R.nm(k, f, t, s, tag + ("_w%d" % w if w else ""))
        if os.path.exists(p + ".json") and json.load(open(p + ".json"))["core"]["heavy"] < .02: return p
def all_places(a):
    k, f, t, s, tag = a; p = path(*a); j = json.load(open(p + ".json")); z = np.load(p + "_end.npz"); x, c, m = z["x"].astype(float), z["cold"], z["m"].astype(float); b, Mb = z["body"][:3].astype(float), float(z["body"][6]); xc, mc, xo, mo = x[c], m[c], x[~c], m[~c]; T, TO = cKDTree(xc), cKDTree(xo); st = 2000 / Q.body_radius(k, j["last"][-1]["t"], Mb)
    q = T.query_ball_point(xc, 100., return_sorted=False); W = np.array([mc[i].sum() for i in q]); O = np.array([mo[i].sum() for i in TO.query_ball_point(xc, 100., return_sorted=False)]); d = np.sqrt(((xc - b) ** 2).sum(1)); near = np.flatnonzero(d < 2500)
    if Mb > 0 and len(near): g = np.linspace(0, 2500, 251); sh = np.array([Q.share_off(k, y, 100., st) for y in g]); O[near] += Mb * np.interp(d[near], g, sh)
    a0 = Q.A0[f] * 1e4; K = Q.G * W / a0; n = np.array([len(i) for i in q]); ok = (n >= 20) & (O > 0); r = np.where(ok, K / Q.KL(np.maximum(Q.G * O / a0, 1e-12)), 0.); i, h = int(r.argmax()), int(W.argmax()); H = Q.Hof(1 / (1 + Q.BODY[k]["z"])) / Q.H0
    return a, dict(W=float(W[h]), Wbody=float(d[h]), r=float(r[i]), Wr=float(W[i]), Or=float(O[i]), Kr=float(K[i]), nr=int(n[i]), dr=float(d[i]), D0=.08 / 1.08 * H, heavy=float(W[h] and mc[q[h]][mc[q[h]] > 2 * mc.min()].sum() / W[h]))
if __name__ == "__main__":
    LG = []; P = lambda s="": (print(s, flush=True), LG.append(s)); V = {k: json.load(open(Q.BIG + "/starts_%s.json" % k))["votes"] for k in Q.KD}; A = [(k, f, t, s, "") for f in Q.FT for t in (0, 2.) for k in Q.KD for s in V[k]]; ob = R.observed()
    with Pool(5) as pool: E = dict(pool.imap(all_places, A)); CL = pool.map(U.one, [path(*a) + "_end.npz" for a in A])
    P("(1) most cold mass within 100 kpc of any cold point, last moment, Msun; (2) the place highest above the law, at least 20 cold points in it")
    for a in A: e = E[a]; P("   %-9s %-7s %-5s start %d: (1) %.2e, %5.2f Mpc from the body, heavy share %.2f   (2) %.2f times the law: cold %.1e (%d points), ordinary %.1e, %.2f Mpc from the body; K %.3f, the clock's limit %.3f: %s" % (a[1], "2 Gyr" if a[2] else "none", a[0], a[3], e["W"], e["Wbody"] / 1e3, e["heavy"], e["r"], e["Wr"], e["nr"], e["Or"], e["dr"] / 1e3, e["Kr"], e["D0"], "below the limit, no push" if e["Kr"] <= e["D0"] else "ABOVE THE LIMIT"))
    P("   the most of all: %.2e canonical, %.2e alt" % tuple(max(E[a]["W"] for a in A if a[1] == f) for f in Q.FT))
    import tcl1_a1 as A1; T1 = ob["T1"]; O_ = T1.O; C, TC = O_.load(), O_.clash(); X = T1.X; at = lambda M: float(np.asarray(O_.at(np.atleast_2d(M), 100.)).ravel()[0]); names = sorted(k for k in TC if not any(m in k.upper().replace(" ", "") for m in O_.MERGERS))
    mx = [at(np.atleast_2d(C[n]["M"]) - np.atleast_2d(C[n]["gas"] + C[n]["star"])) for n in O_.NAMES]; mc = [at(O_.clash_fields(TC[n].copy(), Q.A0["canonical"], newton=True)[1]) for n in names]
    for lab, q in (("X-COP", mx), ("CLASH", mc)): P("   real clusters, %s: cold mass within 100 kpc, Msun: median %.1e, from %.1e to %.1e (%d clusters)" % (lab, np.median(q), min(q), max(q), len(q)))
    for f in Q.FT: P("   real clusters over the law, %s: X-COP %.1f times, CLASH %.1f times (from the mean of the ln)" % (f, *[math.exp(ob[f, 100.][i][0].mean()) for i in (0, 1)]))
    ct = [(k, s, float(max(w["dens"][1] for w in json.load(open(path(k, "canonical", 0, s, "_nopush") + ".json"))["last"])), float(json.load(open(path(k, "canonical", 0, s, "_nopush") + ".json"))["last"][-1]["dens"][1])) for k in Q.KD for s in V[k]]; P("   controls that vote, core at the last moment: " + "; ".join("%s %d %.1e" % (k, s, b) for k, s, a, b in ct)); P("   places above the clock's limit among (2): %d of 16" % sum(e["Kr"] > e["D0"] for e in E.values()))
    P("(3) the four heaviest clumps and the body's own, voting runs only: highest cold mass within 100 kpc over the law's")
    for f in Q.FT:
        for t in (0, 2.): v = [r["R"][f] for a, c in zip(A, CL) if a[1] == f and a[2] == t for r in c[1] + [c[2]]]; P("   %-9s %-5s as it is %.2f, held against a full real body %.2f (%d clumps)" % (f, "2 Gyr" if t else "none", math.exp(np.nanmax([x[0] for x in v])), math.exp(max(x[1] for x in v)), len(v)))
    P("\nTCL4; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(Q.HERE + "/tcl4_places.out", "w").write("\n".join(LG) + "\n")
