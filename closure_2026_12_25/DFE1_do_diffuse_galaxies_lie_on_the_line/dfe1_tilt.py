"""DFE1 after the word, no votes: can tilt alone put the listed diffuse galaxies on the law, if the list prefers face-on discs as strongly as it likes and axis ratios are as poor as they like?
python3 -W ignore -B dfe1_tilt.py canonical|alt      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import dfe1 as D, numpy as np; from scipy.optimize import minimize; ft = sys.argv[1]; P = lambda s="": print(s, flush=True); t = D.load(ft); U, O, OS = D.groups(t); O_ = {}
def best(G, lev, lo, hi, free=True, seed=1):
    """highest posterior over the nuisances, at a fixed or a free level"""
    rg = np.random.default_rng(seed); lo, hi = np.array(lo, float), np.array(hi, float); b = (None, -1e99)
    def f(p):
        th = p[1:] if free else p; l = p[0] if free else lev
        if np.any(th < lo) or np.any(th > hi) or abs(l) > 1: return 1e9
        return -(D.loglike(G, np.array([l]), th, {}) - .5 * ((th[2] - 8) / 1.5) ** 2 - .5 * (th[0] / .1) ** 2)
    for k in range(7):
        x0 = np.clip(np.array([.1, .7, 8, .25, [1, 5, 10, 2, 0, 7, 3][k], [.1, .2, .3, .15, .08, .25, .18][k], .02]) * (1 + .1 * rg.normal(size=7)), lo + 1e-4, hi - 1e-4); x0 = np.r_[-.1, x0] if free else x0; r = minimize(f, x0, method="Nelder-Mead", options=dict(maxiter=2600, maxfev=2600, xatol=1e-3, fatol=1e-2, adaptive=True)); r = minimize(f, r.x, method="Nelder-Mead", options=dict(maxiter=1500, maxfev=1500, xatol=1e-3, fatol=1e-2, adaptive=True))
        if -r.fun > b[1]: b = (r.x, -r.fun)
    return b
lo = D.LO.copy(); hi = D.HI.copy(); wide = hi.copy(); wide[4], wide[5] = 12, .45; true = hi.copy(); true[4], true[5] = 12, .12
P(f"== {ft}: listed diffuse, n {U.sum()}; ln of the highest posterior, level free against level held on the others' line")
line = {"canonical": -.021, "alt": -.044}[ft]
for lab, ba in (("SDSS axis ratios", t["ba"]), ("axis ratios from own images", t["ba2"])):
    k = U & np.isfinite(ba); G = D.Group(t, k, [], ba=ba)
    for nm, h in (("as ruled (preference for round to 3, shape error to 0.2)", hi), ("any preference to 12, shape error to 0.45", wide), ("any preference to 12, shape error to 0.12", true)):
        a, c = best(G, 0, lo, h, True), best(G, line, lo, h, False); P(f"   {lab}, {nm}: free level {a[0][0]:+.3f}, ln {a[1]:.1f} (preference {a[0][5]:.1f}, shape error {a[0][6]:.2f}, follow {a[0][2]:.2f}); on the line ln {c[1]:.1f} (preference {c[0][4]:.1f}, shape error {c[0][5]:.2f}, follow {c[0][1]:.2f}, thickness {c[0][3]:.2f}, spread {c[0][0]:.2f}, strays {c[0][6]:.2f}); loss {a[1] - c[1]:.1f}, {np.sqrt(max(2 * (a[1] - c[1]), 0)):.1f} errors")
P(D.END)
