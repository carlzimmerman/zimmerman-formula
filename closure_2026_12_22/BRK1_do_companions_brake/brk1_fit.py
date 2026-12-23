#!/usr/bin/env python3
"""BRK1 step 4: braking f from companions by mass and ring. Free: f (one number), share o of the doubtful companions (orphans) that is real, and one factor h per host class for how heavy the halos are at equal star mass.
 python3 -W ignore -B brk1_fit.py mock f o h1,h2,h3 [seed] | real <desi> [row] . Works in net companions per host, cells chosen by the simulation's number against the sky's error. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, json, pickle, itertools; sys.dont_write_bytecode = True; import numpy as np; import brk1_model as B
FG = np.array([0., .05, .1, .15, .2, .27, .35, .42, .5, .6, .7, .85, 1., 1.2, 1.4, 1.7, 2., 2.5, 3., 4., 5.5]); OG = np.linspace(0, 1, 6); HG = np.array([-.5, -.4, -.3, -.2, -.1, 0., .1]); LCB = dict(near=0, far=1, deep=2)
def grid(box, hw, which="um"):
    """ln-ready counts: worlds (f grid, then stars, stars x10) x halo factor x (without orphans, orphans only) x sample x class x companion bin x ring"""
    W = [(f, None) for f in FG] + [(0., "0.0|1.0"), (0., "0.0|10.0")]; T = np.zeros((len(W), len(HG), 2, 3, 3, B.NC, 5))
    for si, S in enumerate(B.SM):
        p = box.P[S]; k = p["k"]; ok = p["rg"] >= 0; key = p["cl"][k] * B.NC * 6 + p["c"] * 6 + p["rg"]; ex = [np.exp(box.lnw(S, f, st)) if st is None else np.exp(box.raw(S, 0., st) - (box.raw(S, box.fy) if box.fy != 1. else 0.)) for f, st in W]
        for hi, h in enumerate(HG):
            w = box.tilt(S, 10. ** h) * hw[S]; H = np.bincount(p["cl"], w, 3)
            for wi, e in enumerate(ex):
                for oi, q in enumerate((~p["orph"], p["orph"])): N = np.bincount(key, w[k] * e * q / .804, 3 * B.NC * 6).reshape(3, B.NC, 6); T[wi, hi, oi, si] = (N[..., :5] - N[..., 5:] * B.AR) / H[:, None, None]
    return T
def boxerr(box, hw):                                                     # relative error of the simulation's counts from its 27 parts
    E = np.zeros((3, 3, B.NC, 5))
    for si, S in enumerate(B.SM):
        p = box.P[S]; k = p["k"]; J = []
        for a in range(27): q = p["cell"] != a; w = hw[S] * q; N = np.bincount(p["cl"][k] * B.NC * 6 + p["c"] * 6 + p["rg"], w[k] / .804, 3 * B.NC * 6).reshape(3, B.NC, 6); J.append((N[..., :5] - N[..., 5:] * B.AR) / np.bincount(p["cl"], w, 3)[:, None, None])
        J = np.array(J); E[si] = np.sqrt(26 / 27 * ((J - J.mean(0)) ** 2).sum(0)) / np.maximum(J.mean(0), 1e-9)
    return E
def fit(T, N, e, eb, floor=.10, corr=.07, hfix=None, ofix=None, use=None):
    """N, e: sky counts and errors [3, 3, NC, 5]"""
    n1 = T[list(FG).index(1.), list(HG).index(0.)].sum(0); ok = (n1 > 4 * e) & (e > 0) & np.array([[[[b >= LCB[S]] * 5 for b in range(B.NC)]] * 3 for S in B.SM])
    if use is not None: ok &= use
    ix = np.argwhere(ok); d = N[ok]; e2 = e[ok] ** 2; er = np.minimum(eb, 1)[ok]; K = np.diag(er ** 2 + floor ** 2) + corr ** 2 * ((ix[:, None, 0] == ix[None, :, 0]) & (ix[:, None, 2] == ix[None, :, 2])) + corr ** 2 * (ix[:, None, 3] == ix[None, :, 3]); cl = ix[:, 1]; P = []
    for w in range(T.shape[0]):                                          # counts, not their logarithms: the model's own size sets the errors that scale with it, found in four rounds
        X = np.maximum(T[w][:, :, ok], 1e-9); ref = X[list(HG).index(0.), 0] + .5 * X[list(HG).index(0.), 1]; best = None
        for it in range(4):
            C = np.diag(e2) + K * np.outer(ref, ref); c = np.linalg.cholesky(C); L = np.linalg.inv(c); ld = 2 * np.log(np.diag(c)).sum(); A = L @ d; now = (1e99,)
            for o in (OG if ofix is None else [ofix]):
                M = X[:, 0] + o * X[:, 1]
                if hfix is not None: M = np.array([[np.interp(hfix[k], HG, M[:, i]) for i, k in enumerate(cl)]])
                R = [np.array([L[:, cl == k] @ m[cl == k] for m in M]) for k in range(3)]; S = A[None, None, None] - R[0][:, None, None] - R[1][None, :, None] - R[2][None, None, :] if hfix is None else (A - R[0][0] - R[1][0] - R[2][0])[None, None, None]
                x = (S ** 2).sum(-1); i = np.unravel_index(x.argmin(), x.shape)
                if x[i] < now[0]: now = (float(x[i]), float(o), [float(HG[j]) for j in i] if hfix is None else list(hfix)); mb = np.concatenate([M[i[k]][cl == k] if hfix is None else M[0][cl == k] for k in range(3)]); od = np.concatenate([np.flatnonzero(cl == k) for k in range(3)])
            ref = np.empty(len(d)); ref[od] = mb; best = (now[0] + ld,) + now[1:] + (now[0],)
        P.append(best)
    x = np.array([p[0] for p in P]); n = len(FG); u = np.arcsinh(FG / .1); g = np.linspace(u[0], u[-1], 2001); y = np.interp(g, u, x[:n]); lo = y.min(); F = np.sinh(g) * .1; iv = lambda t: [float(F[y < lo + t].min()), float(F[y < lo + t].max())]
    return dict(f=float(F[y.argmin()]), one=iv(1), two=iv(4), three=iv(9), chi2=float(P[int(x[:n].argmin())][3]), cells=int(ok.sum()), best=P[int(x[:n].argmin())][1:3], chi2_f=dict(zip([f"{f:g}" for f in FG], [round(float(a - x[:n].min()), 1) for a in x[:n]])), stars=float(x[n] - x[:n].min()), stars10=float(x[n + 1] - x[:n].min()), zero=float(x[0] - x[:n].min()), at1=float(x[list(FG).index(1.)] - x[:n].min()), low=float(x[:n].min())), ok
def show(r, t): print(f"{t}: f = {r['f']:.2f}, 1 error {r['one'][0]:.2f} to {r['one'][1]:.2f}, 2 errors {r['two'][0]:.2f} to {r['two'][1]:.2f}, 3 errors {r['three'][0]:.2f} to {r['three'][1]:.2f}; chi-square {r['chi2']:.1f} for {r['cells']} cells; orphans kept {r['best'][0]:.1f}, halos {r['best'][1]} dex; worse by {r['zero']:.0f} with no braking, {r['stars']:.0f} with stars only, {r['stars10']:.0f} stars x10, {r['at1']:.1f} at f = 1", flush=True)
if __name__ == "__main__" and sys.argv[1] == "mock":
    fy = float(os.environ.get("BRK1_FY", "1")); box = B.Box("um", os.environ.get("BRK1_TAG", "")); box.fy = fy; hw = {S: np.ones(len(box.P[S]["lm"])) for S in B.SM}; T = grid(box, hw); eb = boxerr(box, hw); NH = json.load(open(os.path.join(B.X, "sky_hosts.json"))) if os.path.exists(os.path.join(B.X, "sky_hosts.json")) else dict(near=[9000, 6000, 1700], far=[12000, 12000, 5000], deep=[6000, 8000, 4500])
    n1 = T[list(FG).index(1.), list(HG).index(0.)].sum(0); bg = np.array([np.bincount(box.P[S]["cl"][box.P[S]["k"]] * B.NC * 6 + box.P[S]["c"] * 6 + box.P[S]["rg"], minlength=3 * B.NC * 6).reshape(3, B.NC, 6)[..., 5:] / np.bincount(box.P[S]["cl"])[:, None, None] * B.AR for S in B.SM]); e = np.sqrt((np.maximum(n1, 0) + bg) * 1.5 / np.array([NH[S] for S in B.SM])[:, :, None, None]); print("cells' errors, near sample, heavy hosts:", (e[0, 2] / n1[0, 2]).round(2).tolist())
    rng = np.random.default_rng(int(sys.argv[5]) if len(sys.argv) > 5 else 1)
    for a in sys.argv[2:5:3] if len(sys.argv) < 5 else [sys.argv[2]]:
        f, o, h = float(sys.argv[2]), float(sys.argv[3]), [float(x) for x in sys.argv[4].split(",")]
        N0 = np.zeros_like(n1); g = lambda H: np.array([[np.interp(np.arcsinh(f / .1), np.arcsinh(FG / .1), T[:len(FG), hi, oi].reshape(len(FG), -1)[:, j]) for j in range(n1.size)] for hi in H for oi in (0, 1)]).reshape(len(H), 2, *n1.shape)
        G = g(range(len(HG))); N0 = np.array([[[[np.interp(h[c], HG, G[:, 0, s, c, b, r] + o * G[:, 1, s, c, b, r]) for r in range(5)] for b in range(B.NC)] for c in range(3)] for s in range(3)])
        for t in range(3): N = N0 * np.exp(.07 * rng.standard_normal((3, 1, B.NC, 1)) + .07 * rng.standard_normal((1, 1, 1, 5)) + .1 * rng.standard_normal(n1.shape)) + e * rng.standard_normal(n1.shape); r, _ = fit(T, N, e, eb); show(r, f"planted f {f}, orphans {o}, halos {h}")
