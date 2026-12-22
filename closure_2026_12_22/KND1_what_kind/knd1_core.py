"""KND1 core (FROZEN_CRITERIA.md, 5f2a1a67c0): the companions' speeds as a function of colour and of the hosts' central speed S. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json; sys.dont_write_bytecode = True; HERE_ = os.path.dirname(os.path.abspath(__file__)); REPO_ = os.path.dirname(os.path.dirname(HERE_)); C22 = os.path.join(REPO_, "closure_2026_12_22"); X_ = os.path.join(REPO_, "_external_data", "knd1")
for d in ("RBS1_red_blue_satellite_speeds", "LVM1_light_and_motion"): sys.path.insert(0, os.path.join(C22, d))
from lvm1_motion import *; HERE_ = os.path.dirname(os.path.abspath(__file__)); FEET = ("canonical", "alt"); X_ = os.path.join(REPO_, "_external_data", "knd1"); PR = dict(np.load(os.path.join(X_, "prep.npz"))); EG = np.linspace(-1.5, 3.5, 11); LN10 = np.log(10)
def cells(S, m, sv=None):
    """red hosts weighted to blue in mass (0.1) and z (0.02) cells; with sv also in S (0.05 dex), cells without both colours dropped"""
    if sv is None: return cellw(S, m)
    has = np.zeros(len(S["ok"]), bool); has[S["i"]] = True; m = has * m; ce = (np.clip(((S["lm"] - 10.6) / .1 + 1e-9).astype(int), 0, 9) * 20 + np.clip((S["z"] / .02).astype(int), 0, 19)) * 30 + np.clip(((np.nan_to_num(sv) - 1.6) / .05).astype(int), 0, 29); nb = np.bincount(ce, m * ~S["red"], 6000); nr = np.bincount(ce, m * S["red"], 6000); return np.where(S["red"], np.divide(nb, nr, out=np.zeros(6000), where=nr > 0)[ce], (nr > 0)[ce].astype(float)) * m
def take(c, p, S_, keep=None, lmw=False, col="q", lone=True, R=(30., 450.), zr=(.02, .16)):
    """LVM1's sample, hosts with a central speed only"""
    k = np.isfinite(S_) if keep is None else np.isfinite(S_) & keep; h = p["h"]
    if lmw: c = dict(c, lm=c["lm"].copy()); c["lm"][h] = np.where(np.isfinite(PR["lmw"]), PR["lmw"], 0.)
    s = sample(c, p, R=R, lone=lone, keep=k, col=col, zr=zr); s["rg"] = ED; s["S"] = S_; return s
def _lik(a): V, dv, w, rk, sg = a; return profile(ratios(dv / V, V, 2000., sg), w, rk, 4)[0]
def widths(S, CW, S0, dv=None, eg=EG, pair=False, rmax=300., rmin=30., cov=None):
    """per colour: ln-likelihood (draws, e) maximised over the width, and ln width at S0 (draws, e)"""
    dv = S["dv"] if dv is None else dv; nh = np.bincount(S["i"], minlength=len(S["ok"])); sv = S["S"] if cov is None else cov; o = {}
    for q, c in (("red", True), ("blue", False)):
        k = (S["red"][S["i"]] == c) & (S["R"] < rmax) & (S["R"] >= rmin) & (CW[0][S["i"]] > 0); i = S["i"][k]; w = CW[:, i] / (1 if pair else nh[i]); w = w * (len(i) / w.sum(1, keepdims=True)); V = Vh(S["lm"][i], "canonical"); rk = np.clip(np.searchsorted(RG, S["R"][k], side="right") - 1, 0, 3); L, Y = [], []
        for e in eg:
            Ve = V * 10 ** (e * (sv[i] - S0)); g = _lik((Ve, dv[k], w[:1], rk, GRID[::3]))[0]; j = int(np.clip(g.argmax(), 1, len(g) - 2)); sg = GRID[::3][j] * np.exp(np.linspace(-.45, .45, 13)); A = np.concatenate([_lik((Ve, dv[k], w[a:a + 60], rk, sg)) for a in range(0, len(w), 60)]); t = np.clip(A.argmax(1), 1, 11); r = np.arange(len(A)); y0, y1, y2 = A[r, t - 1], A[r, t], A[r, t + 1]; d = np.clip(.5 * (y0 - y2) / (y0 - 2 * y1 + y2), -1, 1); L.append(y1 - .25 * (y0 - y2) * d); Y.append(np.log(sg[t]) + d * .075)
        o[q] = (np.array(L).T, np.array(Y).T)
    return o
def peak(L, eg=EG):
    """e at the maximum (parabola through three points) for each draw"""
    t = np.clip(L.argmax(1), 1, len(eg) - 2); r = np.arange(len(L)); y0, y1, y2 = L[r, t - 1], L[r, t], L[r, t + 1]; return eg[t] + np.clip(.5 * (y0 - y2) / (y0 - 2 * y1 + y2), -1, 1) * (eg[1] - eg[0])
at = lambda Y, e, eg=EG: np.array([np.interp(v, eg, y) for v, y in zip(e, Y)])
def counts(S, w, rmax=450.):
    """number of true companions in LVM1's ten rings (floor taken off), one weight row"""
    nh = np.bincount(S["i"], minlength=len(S["ok"])); o = {}
    for q, c in (("red", True), ("blue", False)):
        k = (S["red"][S["i"]] == c) & (w[S["i"]] > 0); i = S["i"][k]; ww = w[i] / nh[i]; ww = (ww * len(i) / ww.sum())[None]; V = Vh(S["lm"][i], "canonical"); r = np.clip(np.searchsorted(ED, S["R"][k], side="right") - 1, 0, 9); dv = S["dv"][k]; o[q] = np.array([ww[0, r == t].sum() * (1 - fit(dv[r == t] / V[r == t], V[r == t], 2000., ww[:, r == t], np.zeros((r == t).sum(), int), 1)[1][0, 0]) for t in range(10)])
    return o
def lawtab(a):
    """ln width that the law gives for each N of NS_, both footings"""
    n, R, lm, w, beta = a; npf = nprof(n, ED); il = np.clip(np.searchsorted(.5 * (LMs[1:] + LMs[:-1]), lm), 0, 3); o = []
    for f in FEET:
        sl = []
        for x in NS_:
            v = np.zeros(len(R))
            for t in range(4): q = il == t; v[q] = np.interp(np.log(R[q]), np.log(SX), slos(a_law(x * 10 ** LMs[t], 0., A0[f]), npf, beta)) / Vh(LMs[t], "canonical")
            sl.append(.5 * np.log(np.average(v ** 2, weights=w)))
        o.append(sl)
    return np.array(o)
def tables(S, w, rmax=300., rmin=30., beta=(0., 0.)):
    n = counts(S, w); nh = np.bincount(S["i"], minlength=len(S["ok"])); o = {}
    for q, c, b in (("red", True, beta[0]), ("blue", False, beta[1])): k = (S["red"][S["i"]] == c) & (S["R"] < rmax) & (S["R"] >= rmin) & (w[S["i"]] > 0); i = S["i"][k]; o[q] = lawtab((n[q], S["R"][k], S["lm"][i], w[i] / nh[i], b))
    return o
lnN = lambda y, tab: np.interp(y, tab, np.log(NS_))
def words(l0, lS, s=None):
    """word from ln X0, ln X_S (row 0 the sample, the rest draws)"""
    eS, eD = (lS[1:].std(), (l0 - lS)[1:].std()) if s is None else s; a, b = lS[0] - 2 * eS > 0, l0[0] - lS[0] - 2 * eD > 0; return "SHARED" if a and b else "COLOUR KEEPS IT" if a else "CENTRAL SPEED CARRIES IT" if b and abs(lS[0]) <= 2 * eS else "CANNOT TELL"
def zero(S, w): b = ~S["red"] & (w > 0); return float(np.average(S["S"][b], weights=w[b]))
def meanS(S, w, c): b = (S["red"] == c) & (w > 0); return float(np.average(S["S"][b], weights=w[b]))
