#!/usr/bin/env python3
"""BRK1 D5: the same fit without a grid in o and h (the grid's steps of 0.1 dex made the curve of f jump by tens). For every f the best o and h are found by least squares between the frozen limits; errors that scale with the model are found again until they settle.
 python3 -W ignore -B brk1_fine.py mock <case> | row <number ...> | words. Option free=1: one more number, how many more companions there are if THEIR halos are lighter too (post hoc). Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled, none enters."""
import os, sys, json; sys.dont_write_bytecode = True; import numpy as np; from scipy.optimize import least_squares; from scipy.interpolate import CubicSpline
import brk1_model as B, brk1_fit as F, brk1_real as R
FG, HG = F.FG, F.HG
def prep(T): return [CubicSpline(HG, np.log(np.maximum(T[:, :, q], 1e-7)), axis=1) for q in (0, 1)]
def model(Sp, w, cl, ok, o, h):
    c = [np.exp(np.stack([sp(hh)[w][:, i] for i, hh in enumerate(h)], 1)) for sp in Sp]; return (c[0] + o * c[1])[ok]
def fit(T, N, e, eb, floor=.10, corr=.07, use=None, hfix=None, ofix=None, amp=False, olim=(0., 1.), hlim=(-.5, .1), light=None):
    n1 = T[list(FG).index(1.), list(HG).index(0.)].sum(0); ok = (n1 > 4 * e) & (e > 0) & np.array([[[[b >= F.LCB[S]] * 5 for b in range(B.NC)]] * 3 for S in B.SM])
    if use is not None: ok &= use
    ix = np.argwhere(ok); d = N[ok]; e2 = e[ok] ** 2; er = np.minimum(eb, 1)[ok]; n = len(d); cl = ix[:, 1]
    K = np.diag(er ** 2 + floor ** 2) + corr ** 2 * ((ix[:, None, 0] == ix[None, :, 0]) & (ix[:, None, 2] == ix[None, :, 2])) + corr ** 2 * (ix[:, None, 3] == ix[None, :, 3]); G = np.log(np.maximum(T[:, :, :][:, :, :, ok], 1e-7)); sp = CubicSpline(HG, G, axis=1); P = []
    pres = [c for c in range(3) if (cl == c).any()]
    def mod(w, p):
        o = p[0] if ofix is None else ofix; h = np.zeros(3)
        if hfix is None: h[pres] = p[1:1 + len(pres)]
        else: h[:] = hfix
        m = np.empty(n)
        for c in pres: g = np.exp(sp(h[c])[w][:, cl == c]) if False else np.exp(SPW[w](h[c])[:, cl == c]); m[cl == c] = g[0] + o * g[1]
        return m * (np.exp(p[-1]) if amp else 1.)
    LL = np.linalg.inv(np.linalg.cholesky(light[1])) if light is not None else None
    SPW = [CubicSpline(HG, G[w], axis=0) for w in range(T.shape[0])]; lo = [olim[0]] + ([hlim[0]] * len(pres) if hfix is None else []) + ([-1.] if amp else []); hi = [olim[1]] + ([hlim[1]] * len(pres) if hfix is None else []) + ([1.5] if amp else [])
    for w in range(T.shape[0]):
        best = None
        for s0 in ((.5, -.05, 0.), (.9, .05, 0.), (.1, -.3, .3)):
            p = np.array([s0[0]] + ([s0[1]] * len(pres) if hfix is None else []) + ([s0[2]] if amp else [])); ref = mod(w, p); last = 1e99
            for it in range(12):
                c = np.linalg.cholesky(np.diag(e2) + K * np.outer(ref, ref)); L = np.linalg.inv(c); r = least_squares(lambda q: np.concatenate([L @ (d - mod(w, q)), LL @ (q[1:4] - light[0])]) if light is not None else L @ (d - mod(w, q)), p, bounds=(lo, hi), x_scale=.1, xtol=1e-6, ftol=1e-7); p = r.x; new = mod(w, p); done = np.abs(np.log(new / ref)).max() < 2e-3; ref = new
                if done: break
            c = np.linalg.cholesky(np.diag(e2) + K * np.outer(ref, ref)); x = np.linalg.solve(c, d - ref); pr = float(((LL @ (p[1:4] - light[0])) ** 2).sum()) if light is not None else 0.; v = float(x @ x + 2 * np.log(np.diag(c)).sum()) + pr
            if best is None or v < best[0]: best = (v, float(x @ x), p.tolist(), pr)
        P.append(best)
    x = np.array([p[0] for p in P]); m = len(FG); u = np.arcsinh(FG / .1); g = np.linspace(u[0], u[-1], 2001); y = np.interp(g, u, x[:m]); low = y.min(); f = np.sinh(g) * .1; iv = lambda t: [float(f[y < low + t].min()), float(f[y < low + t].max())]; k = int(x[:m].argmin()); p = P[k][2]
    return dict(f=float(f[y.argmin()]), one=iv(1), two=iv(4), three=iv(9), chi2=P[k][1], cells=n, low=float(low), o=p[0] if ofix is None else ofix, h=p[1:1 + len(pres)] if hfix is None else list(hfix), amp=p[-1] if amp else 0., curve={f"{a:g}": round(float(b - low), 1) for a, b in zip(FG, x[:m])}, zero=float(x[0] - low), stars=float(x[m] - low), stars10=float(x[m + 1] - low), at1=float(x[list(FG).index(1.)] - low), p0=P[0][2], chi0=P[0][1], prior=P[k][3], prior0=P[0][3])
def line(r): return f"f {r['f']:.2f}, 1 error {r['one'][0]:.2f}-{r['one'][1]:.2f}, 2 {r['two'][0]:.2f}-{r['two'][1]:.2f}, 3 {r['three'][0]:.2f}-{r['three'][1]:.2f}; chi2 {r['chi2']:.0f}/{r['cells']}; orphans {r['o']:.2f}, halos {[round(a, 2) for a in r['h']]}" + (f", companions x{np.exp(r['amp']):.2f}" if r["amp"] else "") + f"; worse by {r['zero']:.0f} none, {r['stars']:.0f} stars, {r['stars10']:.0f} stars x10, {r['at1']:.0f} f=1"
CASES = [(0., .5, (-.33, -.27, -.38)), (0., .33, (-.05, .03, -.12)), (.35, .7, (-.24, -.17, -.33)), (1., .45, (.04, .05, -.05)), (1., .25, (-.14, -.08, -.26)), (1.7, .9, (.05, .06, -.06)), (2.5, .5, (.03, -.04, -.13))]
def data(o):
    box = B.Box(o.get("box", "um"), o.get("tag", "")); box.fy = o.get("fy", .63); N, e, mix, nh = R.skycounts(o); hw = {}
    for s in B.SM: i = np.clip(np.digitize(box.P[s]["lm"], R.LB) - 1, 0, len(R.LB) - 2); n = np.bincount(i, minlength=len(R.LB) - 1); hw[s] = (mix[s] / np.maximum(n, 1) * len(i) / max(mix[s].sum(), 1e-9))[i]
    use = np.ones(N.shape, bool)
    if "r0" in o: use[..., :o["r0"]] = False
    if "r1" in o: use[..., o["r1"]:] = False
    if "cmax" in o: use[..., o["cmax"]:, :] = False
    if "use" in o: use[[i for i in range(3) if i != o["use"]]] = False
    if "cls" in o: use[:, [i for i in range(3) if i != o["cls"]]] = False
    return F.grid(box, hw), N, e, F.boxerr(box, hw), use
def run(i, amp=False, extra={}):
    from scipy.stats import chi2; nm, o = R.ROWS[i]; o = {**o, **extra}; T, N, e, eb, use = data(o)
    for fl in (.10, .15, .20, .30):
        r = fit(T, N, e, eb, floor=fl, corr=o.get("corr", .07), use=use, ofix=o.get("o"), amp=amp); r["floor"] = fl; r["chance"] = float(chi2.sf(r["chi2"], max(r["cells"] - 5 - amp, 1)))
        if r["chance"] >= .01: break
    l = fit(T, N, e, eb, floor=r["floor"], corr=o.get("corr", .07), use=use, ofix=o.get("o"), hfix=R.LIGHT, amp=amp); r["light"] = dict(f=l["f"], two=l["two"], worse=l["low"] - r["low"], o=l["o"], amp=l["amp"], chi2=l["chi2"], curve=l["curve"]); r["name"] = nm; return r
if __name__ == "__main__" and sys.argv[1] == "mock":
    c = int(sys.argv[2]); f, o, h = CASES[c]; T, N, e, eb, use = data({}); u = np.arcsinh(FG / .1); G = CubicSpline(HG, np.log(np.maximum(T[:len(FG)], 1e-7)), axis=1); M = np.zeros(N.shape)
    for k in range(3): g = np.exp(G(h[k])[:, :, :, k]); g = g[:, 0] + o * g[:, 1]; M[:, k] = np.array([np.interp(np.arcsinh(f / .1), u, y) for y in g.reshape(len(FG), -1).T]).reshape(g.shape[1:])
    rng = np.random.default_rng(100 + c)
    for t in range(4): X = M * np.exp(.07 * rng.standard_normal((3, 1, B.NC, 1)) + .07 * rng.standard_normal((1, 1, 1, 5)) + np.sqrt(.01 + np.minimum(eb, 1) ** 2) * rng.standard_normal(M.shape)) + e * rng.standard_normal(M.shape); print(f"planted f {f}, orphans {o}, halos {list(h)}: " + line(fit(T, X, e, eb)), flush=True)
if __name__ == "__main__" and sys.argv[1] == "row":
    for i in sys.argv[2:]: r = run(int(i)); json.dump(r, open(os.path.join(B.X, f"fine_{int(i):02d}.json"), "w")); print(f"row {i} {r['name']}: {line(r)} | light's halos worse by {r['light']['worse']:.0f}, f {r['light']['f']:.2f}, orphans {r['light']['o']:.2f}", flush=True)
if __name__ == "__main__" and sys.argv[1] == "free":
    for i in sys.argv[2:]: r = run(int(i), amp=True); print(f"free {i} {r['name']}: {line(r)} | light's halos worse by {r['light']['worse']:.0f}, f {r['light']['f']:.2f}, companions x{np.exp(r['light']['amp']):.2f}, orphans {r['light']['o']:.2f}\n   curve {json.dumps(r['curve'])}\n   light curve {json.dumps(r['light']['curve'])}", flush=True)
