"""JLY1, question 4 (FROZEN_CRITERIA.md): does the charge that ends between 4 and 20 kpc come to rest before the disc is there? GWP14's program and law, read-only; the ordinary matter gathers slowly, 1 to 11 billion years.
  python3 -W ignore -B jly1_clock.py run [workers]     runs, snapshots every quarter of a billion years, into _external_data/jly1/clock
  python3 -W ignore -B jly1_clock.py read              the share f given way -> jly1_clock.out / .json
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, time; LANE = os.path.dirname(os.path.abspath(__file__)); ROOT_ = os.path.abspath(os.path.join(LANE, "..", "..")); OUTC = os.path.join(ROOT_, "_external_data", "jly1", "clock"); os.makedirs(OUTC, exist_ok=True)
import numpy as np
M0, GATHER, HIST_ = 7.5e10, (6., 10.), ((20., .5), (20., 1.), (60., .5), (60., 1.)); LAW_ = dict(k=75., wb=900., graze=.15); RATE = 500 * 200e5 * 3.156e16 * 1.989e33 / 3.0857e21 ** 3; SLOWEST = 30.      # meetings per Gyr for 1 Msun/kpc^3; km/s
def share(t, tc=GATHER[0], dt=GATHER[1]): return 0. if t < tc - dt / 2 else 1. if t > tc + dt / 2 else .5 * (1 - math.cos(math.pi * (t - tc + dt / 2) / dt))
def run(a):
    foot, k, gather, tag = a; p = os.path.join(OUTC, "%s_%d%s.npz" % (foot, k, tag)); t0 = time.time()
    if os.path.exists(p): return a, 0., None
    sys.path.insert(0, os.path.join(ROOT_, "closure_2026_12_23", "GWP14_drag_and_breaking")); import gwp14_lib as W; Q = W.Q; Q.RH.update({M0: 8 * (M0 / 1e11) ** .3}); fol, gro = Q.follow, Q.grown; S_ = []
    def grown(f, M, lim, hist, *z, **y): return gro(f, M, lim, (HIST_[k][0], HIST_[k][1], gather), *z, **y)
    def follow(s, t, *z, **y):
        go0 = s.go; n = len(s.R); g_ = W.NEW[1]
        def snap(t): S_.append((t * Q.TU, s.R.astype("f4"), s.v.astype("f4"), (np.sqrt(np.maximum(s.L2, 0)) / s.R).astype("f4"), np.ctypeslib.as_array(g_.warm(), (n,)).astype("f4").copy())); S_[-1] = S_[-1] + (s.m.copy(),) if len(S_) == 1 else S_[-1]
        def go(ta, tb):
            e = np.linspace(ta, tb, max(1, int(math.ceil((tb - ta) * Q.TU / .25 - 1e-6))) + 1)
            for x, y_ in zip(e[:-1], e[1:]): go0(x, y_); snap(y_)
        s.go = go; go0(t, t + 1e-6); snap(t); return fol(s, t, *z, **y)
    Q.follow, Q.grown = follow, grown
    try: o = W.galaxy(foot, M0, 0, equal=1, **LAW_)
    finally: Q.follow, Q.grown = fol, gro
    np.savez(p + ".tmp.npz", t=np.array([x[0] for x in S_]), R=np.array([x[1] for x in S_]), v=np.array([x[2] for x in S_]), vt=np.array([x[3] for x in S_]), u=np.array([x[4] for x in S_]), m=S_[0][5], on=o["on"], worst=o["worst"], gather=np.array(gather)); os.replace(p + ".tmp.npz", p); return a, time.time() - t0, (o["on"], round(o["worst"], 3))
def give_way(d, lo=4., hi=20., rate=RATE, slow=SLOWEST, floor=0.):
    """df/dt = Gamma (w - f); f = w while the charge moves itself. Returns the mean f of the calm charge between lo and hi, its spread, and the age at which half of it had come to rest for good"""
    t, R, m = d["t"], np.maximum(d["R"], 1e-3), d["m"]; sp = np.sqrt(d["v"] ** 2 + d["vt"] ** 2)      # the warmth u is energy kept inside the charge by GWP14's law, not motion
    end = (R[-1] > lo) & (R[-1] < hi) & (sp[-1] < slow); e = np.geomspace(.3, 3000, 121); vol = 4 * math.pi / 3 * np.diff(e ** 3); g = d["gather"]; f = np.zeros(R.shape[1]); last = np.zeros(R.shape[1]); N = np.zeros(R.shape[1]); half = None
    for k in range(1, len(t)):
        mov = sp[k] > slow; rho = np.histogram(R[k][mov], e, weights=m[mov])[0] / vol; G_ = floor + rate * rho[np.clip(np.searchsorted(e, R[k]) - 1, 0, len(vol) - 1)]; w = share(t[k], *g); dt = t[k] - t[k - 1]; f = np.where(mov, w, f + (1 - np.exp(-G_ * dt)) * (w - f)); last = np.where(mov, t[k], last); N += np.where(share(t[k], *g) > .5, G_ * dt, 0)
    q = lambda x: float((x * m)[end].sum() / m[end].sum()); o = np.argsort(last[end]); c = np.cumsum(m[end][o]); return dict(f=q(f), n=int(end.sum()), rest=float(last[end][o][np.searchsorted(c, .5 * c[-1])]), rest90=float(last[end][o][np.searchsorted(c, .9 * c[-1])]), met=q(N), calm=float(m[end].sum() / m[(R[-1] > lo) & (R[-1] < hi)].sum()))
if __name__ == "__main__":
    J = [(f, k, GATHER, "") for f in ("canonical", "alt") for k in range(4)]
    if sys.argv[1] == "run":
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(int(sys.argv[2]) if len(sys.argv) > 2 else 8) as ex:
            for a, s, o in ex.map(run, J): print(a[:2], "%.0f s" % s, o, flush=True)
        sys.exit()
    LOG = []; OUT = {}
    def P(s): print(s, flush=True); LOG.append(s)
    P("JLY1, question 4: ordinary matter gathers from %g to %g billion years; charge that ends between 4 and 20 kpc" % (GATHER[0] - GATHER[1] / 2, GATHER[0] + GATHER[1] / 2)); ok = []
    for f in ("canonical", "alt"):
        F = []
        for k in range(4):
            d = dict(np.load(os.path.join(OUTC, "%s_%d.npz" % (f, k)))); r = give_way(d); F.append(r["f"]); a, b = give_way(d, rate=0.), give_way(d, floor=1e9); ok += [a["f"] <= r["f"] + 1e-9, b["f"] > .99]; dd = [give_way(d, x, y)["f"] for x, y in ((4., 7.), (7., 10.), (10., 14.), (14., 20.))]
            P("  %-9s supply %2.0f, growth %.1f: f %.3f (inner to outer quarter %s); half of it at rest for good at %.1f, nine tenths at %.1f billion years; meetings with moving streams after half the disc is there: %.2f; calm %.3f of all charge there; %d shells; run %s the law (%+.2f)" % (f, *HIST_[k], r["f"], " ".join("%.2f" % x for x in dd), r["rest"], r["rest90"], r["met"], r["calm"], r["n"], "on" if d["on"] else "off", d["worst"]))
        OUT[f] = float(np.mean(F)); P("  %-9s mean f %.3f (%.3f to %.3f)" % (f, OUT[f], min(F), max(F)))
    P("  %s  5 no meetings: f never larger; meetings without end: f = 1" % ("PASS" if all(ok) else "FAIL")); P("JLY1; information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled"); open(os.path.join(LANE, "jly1_clock.out"), "w").write("\n".join(LOG) + "\n"); json.dump(OUT, open(os.path.join(LANE, "jly1_clock.json"), "w"))
