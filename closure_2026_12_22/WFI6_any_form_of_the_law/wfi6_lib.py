"""WFI6 library: speeds of companions per colour, star-mass bin and ring; number profile; Jeans equation for any pull. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing."""
import os, sys, pickle
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
sys.dont_write_bytecode = True
import numpy as np
from scipy.special import erf
HERE = os.path.dirname(os.path.abspath(__file__)); TMP = os.environ.get("WFI6_TMP", HERE); G = 4.30091e-6; A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; KU = 1e6 / 3.0857e19      # KU: (km/s)^2/kpc in m/s^2
SM = ("near", "far", "deep"); CL = np.array([10.6, 10.9, 11.2, 11.7]); FB = np.array([10.6, 10.75, 10.9, 11.05, 11.25, 11.7]); RG = np.array([30, 70, 130, 200, 300, 400, 500.]); NR = 4; NA = 6
BASE = dict(margin=.15, W=1500., floor="flat", vote=False, wt=True, pure=False, qonly=False, samples=SM, few=None)
def edges(W): return np.r_[np.arange(0, 600, 20.), np.arange(600, 1000, 50.), np.arange(1000, W + 1, 100.)]
GS = np.exp(np.linspace(np.log(45), np.log(900), 49))
def fit(H, e, U=None):
    """rows of histograms of |dv|: best width and share of a Gaussian over a floor (flat, or rows U)"""
    H = np.asarray(H, float); n = len(H); W = e[-1]; g = np.diff(erf(e[None] / GS[:, None] / np.sqrt(2)), axis=1) / erf(W / GS / np.sqrt(2))[:, None]; u = np.tile(np.diff(e) / W, (n, 1)) if U is None else U; so, fo = np.zeros(n), np.zeros(n)
    for a in range(0, n, 400):
        h, v = H[a:a + 400, None, :], u[a:a + 400, None, :]; lo, hi = np.full((h.shape[0], len(GS)), 1e-4), np.full((h.shape[0], len(GS)), 1 - 1e-4); d = g[None] - v
        for _ in range(16): f = .5 * (lo + hi); p = (h * d / (v + f[..., None] * d)).sum(-1) > 0; lo, hi = np.where(p, f, lo), np.where(p, hi, f)
        L = (h * np.log(np.maximum(v + f[..., None] * d, 1e-300))).sum(-1); j = np.clip(L.argmax(1), 1, len(GS) - 2); r = np.arange(len(L)); y0, y1, y2 = L[r, j - 1], L[r, j], L[r, j + 1]; q = y0 - 2 * y1 + y2; t = np.clip(.5 * (y0 - y2) / np.where(q < 0, q, -1), -1, 1); so[a:a + 400] = np.exp(np.log(GS[j]) + t * np.log(GS[1] / GS[0])); fo[a:a + 400] = f[r, j]
    return so, fo
# ------------------------------------------------------------------ hosts and pairs, one list per sample
def sky(o=BASE, shift=0):
    Z = np.load(os.path.join(TMP, f"sky_{shift}.npz")); P = []
    for s in o["samples"]:
        g = lambda k: Z[f"{s}_{k}"]; ok = (g("dmax") < -o["margin"]) & ~g("bad") & (g("lm") >= CL[0]) & (g("lm") < CL[-1]); bl = g("blue")
        if o["pure"]: ok &= np.where(bl, g("gr") < .80, g("gr") > .85)
        I, R, dv = g("I"), g("R"), g("dv"); k = ok[I] & (R > 30) & (R < 1000) & (np.abs(dv) < o["W"])
        if o["qonly"]: k &= g("qj") == 1
        P.append(dict(s=s, ok=ok, lm=g("lm"), blue=bl, hw=g("hw") if o["wt"] else np.ones(len(ok)), I=I[k], R=R[k], dv=dv[k], w=g("w")[k] if o["wt"] else np.ones(k.sum()), lmj=g("lmj")[k], ra=g("ra"), de=g("de")))
    return P
def company(P, lo, hi):
    """keep hosts whose own number of companions within 500 kpc (net of the floor beyond 700) is in [lo, hi)"""
    for p in P: n = len(p["ok"]); a = np.bincount(p["I"][p["R"] < 500], minlength=n); p["ok"] = p["ok"] & (a >= lo) & (a < hi); k = p["ok"][p["I"]]; [p.__setitem__(q, p[q][k]) for q in ("I", "R", "dv", "w", "lmj")]
    return P
def draws(P, B, seed=1): r = np.random.default_rng(seed); return [np.vstack([np.ones(len(p["ok"]), "f4"), r.poisson(1., (B, len(p["ok"]))).astype("f4")]) for p in P]
def measure(P, ed, M, o=BASE, match=True, blue=None):
    """s2, share, gauss counts [draw, colour (0 red, 1 blue), bin, ring]; mean log star mass and companions' stars from the first draw"""
    nb, B = len(ed) - 1, len(M[0]); e = edges(o["W"]); ne = len(e) - 1; H = np.zeros((B, 2 * nb * NA * ne)); Hf = np.zeros((B, 2 * nb * ne)); lx, lw, cs, hn = np.zeros((4, 2 * nb * NA)); hh, h2 = np.zeros((2, 2 * nb))
    for ip, (p, m) in enumerate(zip(P, M)):
        bl = p["blue"] if blue is None else blue[ip]; ib = np.searchsorted(ed, p["lm"], "right") - 1; ib = np.where(p["ok"] & (ib >= 0) & (ib < nb), ib, -1); c = np.where(ib >= 0, bl * nb + ib, -1); fine = np.clip(((p["lm"] - 10.6) / .05 + 1e-9).astype(int), 0, 21); I = p["I"]; k0 = c[I] >= 0; n1 = np.bincount(I[k0 & (p["R"] < 300)], minlength=len(c)); vt = 1 / np.maximum(n1, 1) if o["vote"] else np.ones(len(c))
        ring = np.searchsorted(RG, p["R"], "right") - 1; k = np.flatnonzero(k0 & (ring < NA)); kf = np.flatnonzero(k0 & (p["R"] > 500)); b = np.clip(np.searchsorted(e, np.abs(p["dv"]), "right") - 1, 0, ne - 1); ix = (c[I[k]] * NA + ring[k]) * ne + b[k]; ixf = c[I[kf]] * ne + b[kf]
        for d in range(B):
            w = p["hw"] * m[d]
            if match:
                u = c >= 0; q = [np.bincount(fine[u & (bl == z)], w[u & (bl == z)], 22) for z in (False, True)]; t = q[0] * q[1] / np.maximum(q[0] + q[1], 1e-9); w = w * np.where(bl, np.divide(t, q[1], out=np.zeros(22), where=q[1] > 0)[fine], np.divide(t, q[0], out=np.zeros(22), where=q[0] > 0)[fine])
            w = w * vt; pw = w[I[k]] * p["w"][k]; H[d] += np.bincount(ix, pw, H.shape[1])
            if o["floor"] != "flat": Hf[d] += np.bincount(ixf, w[I[kf]] * p["w"][kf], Hf.shape[1])
            if d == 0: z = c[I[k]] * NA + ring[k]; lx += np.bincount(z, pw * p["lm"][I[k]], 2 * nb * NA); lw += np.bincount(z, pw, 2 * nb * NA); hn += np.bincount(z, minlength=2 * nb * NA); hh += np.bincount(c[c >= 0], w[c >= 0], 2 * nb); h2 += np.bincount(c[c >= 0], w[c >= 0], 2 * nb) * (p["s"] != "deep"); cs += np.bincount(z, pw * 10. ** (p["lmj"][k] - p["lm"][I[k]]), 2 * nb * NA) * (p["s"] != "deep")
    U = None if o["floor"] == "flat" else np.repeat((Hf + 1) / (Hf + 1).reshape(B, 2 * nb, ne).sum(-1).repeat(ne, 1).reshape(B, -1), NA, 0).reshape(B, NA, 2 * nb, ne).transpose(0, 2, 1, 3).reshape(-1, ne)
    s, f = fit(H.reshape(-1, ne), e, U); sh = (B, 2, nb, NA); N = H.reshape(B, 2, nb, NA, ne).sum(-1) * f.reshape(sh); return dict(s2=s.reshape(sh) ** 2, f=f.reshape(sh), N=N, lm=(lx / np.maximum(lw, 1e-9)).reshape(sh[1:]), n=hn.reshape(sh[1:]), hosts=hh.reshape(2, nb), cs=(cs * f.reshape(sh)[0].ravel()).reshape(sh[1:]) / np.maximum(h2, 1e-9).reshape(2, nb)[..., None])
# ------------------------------------------------------------------ Jeans: n(r) = r^-a / (1 + (r/b)^2)
LR = np.linspace(np.log(20), np.log(3000), 260); RR = np.exp(LR); DL = LR[1] - LR[0]
def _mu(R): return np.sqrt(np.clip(1 - (R / RR) ** 2, 0, None))
MU1, MU2 = np.array([_mu(x) for x in RG[:-1]]), np.array([_mu(x) for x in RG[1:]]); PRO = (MU1 - MU2) * RR ** 3 * DL; S2 = 1 - (MU1 ** 2 + MU1 * MU2 + MU2 ** 2) / 3      # shell volume seen in a ring; mean (R/r)^2 there
AG = np.linspace(.8, 4., 33); BGR = np.array([120., 200., 300., 450., 700., 1200., 3000., 1e5])
def dens(a, b): return RR ** -a / (1 + (RR / b) ** 2)
def profile(N, bare=False):
    """best (a, b) of the number profile for rows of six ring counts"""
    q = np.array([[PRO @ dens(a, b) for b in (BGR[-1:] if bare else BGR)] for a in AG]); q = q / q.sum(-1, keepdims=True); N = np.maximum(N, 1e-3); L = np.einsum("...k,abk->...ab", N, np.log(q)); s = L.shape; j = L.reshape(s[:-2] + (-1,)).argmax(-1); ia, ib = np.unravel_index(j, s[-2:]); return AG[ia], (BGR[-1:] if bare else BGR)[ib]
def s2ring(g, a, b, beta=0.):
    """line-of-sight speed squared in every ring for the pull g(r) on RR (leading axes free)"""
    n = dens(a, b); y = n * g * RR ** (2 * beta) * RR * DL; I = np.cumsum(y[..., ::-1], -1)[..., ::-1] - .5 * y; sr = I * RR ** (-2 * beta); return np.einsum("kr,...r->...k", PRO * (1 - beta * S2), sr) / (PRO @ n)
_K = {}
def Kflat(a, b, beta=0.):
    """the same for a level speed of 1 km/s"""
    k = (float(a), float(b), beta)
    if k not in _K: _K[k] = s2ring(1 / RR, a, b, beta)
    return _K[k]
def law(M, r, foot):
    """g^2 / (a0 + g) = gN, in (km/s)^2/kpc"""
    n = G * M / r ** 2; a = A0[foot] / KU; return n / 2 + np.sqrt(n * n / 4 + n * a)
def gls(y, C, X=None):
    X = np.ones((len(y), 1)) if X is None else X; W = np.linalg.inv(C); V = np.linalg.inv(X.T @ W @ X); m = V @ X.T @ W @ y; r = y - X @ m; return m, np.sqrt(np.diag(V)), float(r @ W @ r), V
def shrink(D):
    """covariance of draws (rows), correlations pulled a tenth towards none"""
    C = np.cov(D.T); return .9 * C + .1 * np.diag(np.diag(C))
def block(C, lab): return np.where(lab[:, None] == lab[None], C, 0.)
def pullratio(m, beta=(0., 0.), bare=False):
    """ln pull of blue over red, draws x classes x four rings: speeds squared over the level-speed Jeans factor of each colour's own number profile; and that factor's part alone"""
    a, b = profile(m["N"], bare); K = np.array([[[Kflat(a[d, c, i], b[d, c, i], beta[c]) for i in range(a.shape[2])] for c in (0, 1)] for d in range(len(a))]); y = np.log(m["s2"] / K)[..., :NR]; k = np.log(K)[..., :NR]; return y[:, 1] - y[:, 0], k[0, 1] - k[0, 0]
def mean_ln(y, use=None):
    """GLS mean over classes and rings with covariance from the draws (classes independent)"""
    n, r = y.shape[1:]; lab = np.repeat(np.arange(n), r); C = block(shrink(y[1:].reshape(len(y) - 1, -1)), lab); v = y[0].ravel(); u = np.ones(len(v), bool) if use is None else use; m, e, c, _ = gls(v[u], C[np.ix_(u, u)]); return m[0], e[0], c, int(u.sum()) - 1
