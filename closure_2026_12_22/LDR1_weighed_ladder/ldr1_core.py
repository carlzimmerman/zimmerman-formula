"""LDR1 core (FROZEN_CRITERIA.md d5b80bedbf, AMENDMENT_A1.md a85278af50): need N, weighed stars W, companions C, gas G per bin of star mass. Speed fit, Jeans step and weighing are RBS1's, LVM1's and KND1's (imported, not changed). kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True; HL = os.path.dirname(os.path.abspath(__file__)); RL = os.path.dirname(os.path.dirname(HL)); X1 = os.path.join(RL, "_external_data", "ldr1"); sys.path.insert(0, os.path.join(RL, "closure_2026_12_22", "KND1_what_kind"))
from knd1_core import *; from knd1_weigh import baryons; HL = os.path.dirname(os.path.abspath(__file__)); X1 = os.path.join(RL, "_external_data", "ldr1"); BINS = np.array([10.3, 10.6, 10.9, 11.1, 11.3, 11.5, 11.8]); NBIN = 6; FT = ("canonical", "alt"); NB = 200
NS_ = np.exp(np.linspace(np.log(.25), np.log(40), 16))      # LVM1 stops at 16, too low for ordinary halos in the top bin
def data(shift=False, wis=False):
    """catalogue with one star-mass scale (A1), pairs, host table"""
    c = load(); h = dict(np.load(os.path.join(X1, "hosts.npz"))); p = {k: v for k, v in np.load(os.path.join(X1, "shift.npz" if shift else "pairs.npz")).items()}; c = dict(c, lm=h["lmD"].copy())
    if wis: c["lm"][p["h"]] = np.where(np.isfinite(h["lmw"]), h["lmw"], 0.)
    p["dl"] = c["lm"][p["j"]] - c["lm"][p["h"][p["i"]]]; return c, p, h
def pick(c, p, h, speed=True, by="mag", zr=(.02, .16), lone=True, R=(30., 450.), col="q", f0=False, pb=None):
    keep = np.isfinite(h["S"]) if speed else np.ones(len(p["h"]), bool); keep = keep & h["f0"] if f0 else keep
    S = sample(c, p, R=R, mass=(BINS[0], BINS[-1]), zr=zr, lone=lone, by=by, iso=1., keep=keep, col=col, pb=pb); S["S"] = h["S"]; return S
def law(a):
    """ln width the law gives for each N of NS_, both footings, in units of Vh of each host; masses in four steps of the bin's own hosts"""
    n, R, lm, w, beta, ext = a; npf = nprof(n, ED); q = np.quantile(lm, [0, .25, .5, .75, 1.]); il = np.clip(np.searchsorted(q[1:-1], lm), 0, 3); o = []; ms = [float(lm[il == t].mean()) if (il == t).any() else 11. for t in range(4)]
    for f in FT:
        sl = []
        for x in NS_:
            v = np.zeros(len(R))
            for t in range(4):
                k = il == t
                if k.any(): v[k] = np.interp(np.log(R[k]), np.log(SX), slos(a_law(x * 10 ** ms[t], ext, A0[f]), npf, beta)) / Vh(ms[t], "canonical")
            sl.append(.5 * np.log(np.average(v ** 2, weights=w)))
        o.append(sl)
    return np.array(o)
def need(S, sel, seed=11, pairw=False, rmax=300., rmin=30., beta=0., two=False, ext=0., nb=NB, full=True, dv=None, W=2000., pool=None, hw=None):
    """star masses needed by the companions of the hosts in sel. Returns N (draws, footing), width in km/s, companions' stars, shares of the floor"""
    k = sel[S["i"]]; i, R, dv, dl = S["i"][k], S["R"][k], (S["dv"] if dv is None else dv)[k], S["dl"][k]; lm = S["lm"][i]; V = Vh(lm, "canonical"); H = np.unique(i); pos = np.searchsorted(H, i); nh = np.bincount(pos); rng = np.random.default_rng(seed); M = np.ones((nb + 1, len(H)))
    for b in range(nb): M[b + 1] = np.bincount(rng.integers(0, len(H), len(H)), minlength=len(H))
    M = M if hw is None else M * hw[H]
    w = M[:, pos] / (1 if pairw else nh[pos]); w = w * (len(i) / w.sum(1, keepdims=True)); a = (R < rmax) & (R >= rmin); s, f = fit(dv[a] / V[a], V[a], W, w[:, a], np.clip(np.searchsorted(RG, R[a], side="right") - 1, 0, 3), 4); r = np.clip(np.searchsorted(ED, R, side="right") - 1, 0, 9); n = np.zeros((nb + 1, 10)); F = np.zeros((nb + 1, 10))
    for t in range(10):
        u = r == t
        if u.sum() > 20: F[:, t] = fit(dv[u] / V[u], V[u], W, w[:, u], np.zeros(u.sum(), int), 1)[1][:, 0]; n[:, t] = w[:, u].sum(1) * (1 - F[:, t])
    if two: s = s / np.sqrt(twobody(float(np.average(10 ** dl, weights=w[0]))))
    jobs = [(n[b], R[a], lm[a], w[0, a] * np.maximum(1 - F[b, r[a]], .02), beta, ext) for b in (range(nb + 1) if full else (0,))]; T = list((pool.map(law, jobs, chunksize=8) if pool and full else map(law, jobs))); T = T if full else T * (nb + 1)
    N = np.array([[np.exp(np.interp(np.log(s[b]), T[b][g], np.log(NS_))) for g in (0, 1)] for b in range(nb + 1)]); q = R < 150; C = (np.where(q, 10 ** dl, 0)[None] * M[:, pos] * (1 - F[:, r])).sum(1) / M.sum(1); kms = s * np.sqrt(np.average(V[a] ** 2, weights=w[0, a])); return dict(N=N, s=s, kms=kms, C=C, f=f, n=n, hosts=len(H), pairs=int(a.sum()), H=H, T=T[0], lm=float(np.average(S["lm"][H])))
def table_w(tb=4, wis=False, f0=False):
    from astropy.io import fits
    J = fits.open(os.path.join(RL, "_external_data", "lam1_dynpop_2026_11_03", "SDSSDR17_MaNGA_JAM_v2.fits")); h = dict(np.load(os.path.join(X1, "hosts.npz"))); m = h["mi"]; j, t = J[1].data[m], J[tb].data[m]; r = np.array(t["rhalf_arcsec"], float) / 206265 * np.array(j["DA"], float) * 1e3; Mt = 10 ** np.array(t["log_Mt_rhalf"], float); lm = h["mlw"] if wis else h["mlm"]; return dict(Mt=Mt, r=r, lm=lm, red=h["mred"], S=h["mS"], mlw=h["mlw"], ok=np.isfinite(Mt) & (Mt > 1e8) & (r > 0) & np.isfinite(lm) & (h["mf0"] if f0 else True))
def weighed(foot, S, H, red=True, tb=4, wis=False, corr=True, own=False, f0=False, nb=NB, seed=5, lw=None):
    """W of each set of hosts in the list H (indices), draws in rows. own: the bin's own MaNGA galaxies, no central speed. corr: star-mass scale of hosts less MaNGA galaxies, each against Wisconsin's"""
    d = table_w(tb, wis, f0); g = np.flatnonzero(d["ok"] & (d["red"] == red)); y = np.log(2 * baryons(d["Mt"][g], d["r"][g], A0[foot]) / 10 ** d["lm"][g]); Sg, mg = d["S"][g] - 2.25, d["lm"][g] - 11.1; X = lambda s, m: np.c_[np.ones(len(s)), s, m, s * s, m * m, s * m]; rng = np.random.default_rng(seed); o = np.zeros((nb + 1, len(H))); A = X(Sg, mg); ho = [X(S["S"][u] - 2.25, S["lm"][u] - 11.1) for u in H]; dm = d["lm"][g] - d["mlw"][g]
    for b in range(nb + 1):
        i = np.arange(len(g)) if b == 0 else rng.integers(0, len(g), len(g))
        if not own:
            B = np.linalg.lstsq(A[i], y[i], rcond=None)[0]; e = y[i] - A[i] @ B; cl = np.abs(e - np.median(e)) < 4 * 1.48 * np.median(np.abs(e - np.median(e))); B = np.linalg.lstsq(A[i][cl], y[i][cl], rcond=None)[0]; sd = (y[i][cl] - A[i][cl] @ B).std()
        for a, u in enumerate(H):
            lo, hi = S["lm"][u].min(), S["lm"][u].max(); k = (d["lm"][g][i] >= lo - .02) & (d["lm"][g][i] <= hi + .02)
            if own: v = y[i][k]; W = np.mean(np.exp(.5 * v)) ** 2 if k.sum() > 4 else np.nan
            else: W = np.mean(np.exp(.5 * (ho[a] @ B))) ** 2 * np.exp(sd * sd / 4)
            if corr and not wis: x = dm[i][k]; x = x[np.isfinite(x)]; W *= 10 ** -(np.median(S["lm"][u] - lw[u]) - (np.median(x) if len(x) > 4 else np.nan))
            o[b, a] = W
    return o
def gas(nb=NB, seed=21, g0=.9, slope=0.): rng = np.random.default_rng(seed); e = .3 * rng.standard_normal((nb + 1, 1)) + .3 * rng.standard_normal((nb + 1, NBIN)); e[0] = 0; return g0 + slope * np.linspace(-1, 1, NBIN) + e
MAXG = np.array([1.5] * 5 + [2.0])
def word1(N, W, C):
    R = N - W - C; r, e = R[0], np.nanstd(R[1:], 0); k = np.where(r - 2 * e > MAXG, "SHORT", np.where(r + 2 * e < 0, "TOO HEAVY", np.where(e < .75, "COVERED", "OPEN"))).tolist(); lab = "CANNOT TELL"
    if all(x in ("COVERED", "OPEN") for x in k) and k.count("OPEN") <= 1: lab = "COVERED ALL THE WAY"
    elif k[0] == "SHORT" or any("COVERED" in k[i + 1:] and sum(x in ("SHORT", "TOO HEAVY") for x in k[:i + 1]) >= 2 for i in range(NBIN)): lab = "NOT COVERED"
    else:
        for m in range(NBIN - 1, 0, -1):
            if all(x == "SHORT" for x in k[m:]) and all(x in ("COVERED", "OPEN") for x in k[:m]) and k[:m].count("OPEN") <= 2: lab = f"COVERED UP TO {BINS[m]:.1f}"
    return lab, k, r, e
def line(lN, lH, lm, wt=None):
    """ln(N M) = a + b ln(H M); rows are draws; weights from the first row's scatter. a at the middle"""
    y, x = lN + lm * LN10, lH + lm * LN10; x0 = x[0].mean(); wt = 1 / np.nanvar((y - x)[1:], 0) if wt is None else wt; X = x - x0; sw = wt.sum(); xm, ym = (X * wt).sum(1) / sw, (y * wt).sum(1) / sw; b = ((X - xm[:, None]) * (y - ym[:, None]) * wt).sum(1) / ((X - xm[:, None]) ** 2 * wt).sum(1); return ym - b * xm - x0, b, wt
def word2(a, b, bh=1.65, sa=None, sb=None):
    sb = b[1:].std() if sb is None else sb; sa = np.hypot(a[1:].std() if sa is None else sa, .10); d = b[0] - 1
    return ("CANNOT TELL" if 3 * sb > abs(bh - 1) else "NEED OUTRUNS" if d > 2 * sb else "NEED LAGS" if d < -2 * sb else "IN STEP" if abs(a[0]) <= 2 * sa else "IN STEP, WRONG LEVEL"), float(sa), float(sb)
def word3(lN, lH, NH):
    """chi-square of the needs against the held baryons and against ordinary halos (AMENDMENT_A2.md)"""
    from scipy.stats import chi2; cv = np.cov((lN - lH)[1:].T) + .01; ch = np.cov(lN[1:].T) + .01 + np.eye(NBIN) * .15 ** 2; x, y = lN[0] - lH[0], lN[0] - np.log(NH); a, b = float(x @ np.linalg.solve(cv, x)), float(y @ np.linalg.solve(ch, y)); pa, pb = float(chi2.sf(a, NBIN)), float(chi2.sf(b, NBIN)); d = a - b
    return ("CANNOT TELL" if abs(d) < 9 else ("LAW'S LADDER" if pa > .01 else "NEITHER FITS") if d < 0 else ("ORDINARY HALOS' LADDER" if pb > .01 else "NEITHER FITS")), a, b, pa, pb
bins = lambda S, red=True: [S["ok"] & (S["red"] == red) & (S["lm"] >= BINS[b]) & (S["lm"] < BINS[b + 1]) for b in range(NBIN)]
