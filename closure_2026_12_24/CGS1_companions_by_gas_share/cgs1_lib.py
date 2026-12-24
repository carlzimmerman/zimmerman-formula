"""CGS1 library: gas-rich and gas-poor discs of equal ordinary mass, weighed by the speeds of their small companions. Hosts, companions, the models' speeds, the fit.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, csv, glob, math; sys.dont_write_bytecode = True
for k_ in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(k_, "1")
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); E_ = os.path.join(REPO, "_external_data"); S_ = os.path.join(E_, "cgs1"); os.makedirs(S_, exist_ok=True); D22, D23 = (os.path.join(REPO, "closure_2026_12_%d" % d) for d in (22, 23)); import numpy as np
from scipy.spatial import cKDTree
C, G, X5, HE = 299792.458, 4.30091e-6, 5.41, math.log10(1.33); A0 = dict(canonical=2888.307771, alt=3490.54384); FT = ("canonical", "alt"); L10 = np.log10; END = "CGS1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
MID = np.poly1d(json.load(open(os.path.join(D22, "GSH1_gas_share_of_equal_discs", "gsh1_width.json")))["mid"]); xyz = lambda ra, de: np.stack([np.cos(np.radians(de)) * np.cos(np.radians(ra)), np.cos(np.radians(de)) * np.sin(np.radians(ra)), np.sin(np.radians(de))], 1); arc = lambda a, b: 2 * np.arcsin(np.clip(np.linalg.norm(a - b, axis=-1) / 2, 0, 1)) * 206264.8
share = lambda ms, mg: mg - ms - MID(np.clip(L10(10 ** ms + 10 ** mg), 8.5, 11.5))
# ---------------------------------------------------------------- the sky
def hosts():
    """every hydrogen source of FASHI and ALFALFA with star mass from the atlas (GSH1's scale), at the atlas's place; one entry per atlas galaxy, FASHI first"""
    sys.path[:0] = [os.path.join(D22, d) for d in ("APF1_apertif_fresh_outer_speeds", "DSC2_line_width_ladder")]; import apf1_light as LI
    A = [LI.light(x) for x in csv.DictReader(open(LI.SGA))]; a = {k: np.array([q[k] for q in A], float) for k in ("ra", "dec", "d26", "z", "gr")}; F = np.load(os.path.join(E_, "gsh1", "fashi.npz")); g = F["sga"]
    H = dict(ra=a["ra"][g], dec=a["dec"][g], cz=F["cz"], ms=F["msS"], mg=F["mhi"] + HE, snr=F["snr"], r26=a["d26"][g] * 30, eg=np.hypot(np.clip(np.nan_to_num(F["emhi"], nan=.05), 0, .3), .05), D=F["D"], gr=a["gr"][g], src=np.zeros(len(g)))
    J = json.load(open(os.path.join(E_, "dsc2", "discs.json"))); J = {k: np.array(J[k], float) for k in ("ra", "dec", "cz", "mhi", "msS", "snr", "D")}; t = cKDTree(xyz(np.nan_to_num(a["ra"]), np.nan_to_num(a["dec"]))); s, i = t.query(xyz(J["ra"], J["dec"])); new = np.isfinite(J["msS"]) & (s < 20 / 206265) & ~np.isin(i, g)
    B = dict(ra=a["ra"][i], dec=a["dec"][i], cz=J["cz"], ms=J["msS"], mg=J["mhi"] + HE, snr=J["snr"], r26=a["d26"][i] * 30, eg=np.full(len(i), .06), D=J["D"], gr=a["gr"][i], src=np.ones(len(i))); H = {k: np.r_[H[k], B[k][new]] for k in H}; g = np.r_[g, i[new]]; _, u = np.unique(g, return_index=True); H = {k: v[u] for k, v in H.items()}; H["mb"] = L10(10 ** H["ms"] + 10 ** H["mg"]); H["x"] = share(H["ms"], H["mg"]); return H
def neighbours():
    """galaxies with a measured redshift, once each: DESI (group catalogue, then all of DR1), SDSS, the atlas, 2MRS. lm: star mass on the atlas's scale or nan"""
    p = os.path.join(S_, "near.npz")
    if os.path.exists(p): z = np.load(p); return {k: z[k] for k in z.files}
    import pandas as pd; N = np.load(os.path.join(E_, "lsp1", "near.npz")); Z = np.load(os.path.join(E_, "cnl1", "zpix.npz")); d = pd.concat([pd.read_csv(f, comment="#") for f in sorted(glob.glob(os.path.join(E_, "lam1_sdss_specobj_2026_11_03", "*.csv")))]); q = (d.z > .002) & (d.z < .1); w = Z["z"] < .1; j = N["cz"] < 30000; o = {1: 0, 0: 3, 2: 4}
    u = np.r_[N["u"][j], xyz(Z["ra"][w], Z["de"][w]), xyz(d.ra.values[q], d.dec.values[q])]; cz = np.r_[N["cz"][j], Z["z"][w] * C, d.z.values[q] * C]; lm = np.r_[N["lm"][j], np.full(w.sum() + q.sum(), np.nan)]; src = np.r_[[o[int(v)] for v in N["src"][j]], np.full(w.sum(), 1), np.full(q.sum(), 2)]
    s = np.argsort(src, kind="stable"); u, cz, lm, src = u[s], cz[s], lm[s], src[s]; t = cKDTree(u); keep = np.ones(len(u), bool); P = t.query_pairs(8 / 206265, output_type="ndarray"); P = P[np.abs(cz[P[:, 0]] - cz[P[:, 1]]) < 500]; P.sort(1); P = P[np.argsort(P[:, 0], kind="stable")]
    for a, b in P:
        if keep[a]: keep[b] = False; lm[a] = lm[b] if np.isnan(lm[a]) else lm[a]
    O = dict(u=u[keep], cz=cz[keep], lm=lm[keep], src=src[keep]); np.savez(p, **O); return O
BASE = dict(mb=(9.7, 11.3), cz=(2100., 21000.), snr=6.5, W=1000., R=(30., 300.), iso=500., small=.5, own=1.2, beam=180., opt=True, src=None)
def sample(**o):
    """hosts i with companions; positions, and dv (km/s). Isolation is set by the host's ORDINARY mass, so that it is the same for gas-rich and gas-poor"""
    o = {**BASE, **o}; H, N = hosts(), neighbours(); k = np.isfinite(H["mb"]) & np.isfinite(H["ms"]) & (H["mb"] >= o["mb"][0]) & (H["mb"] < o["mb"][1]) & (H["cz"] > o["cz"][0]) & (H["cz"] < o["cz"][1]) & (H["snr"] >= o["snr"]) & np.isfinite(H["r26"]) & ((H["src"] == o["src"]) if o["src"] is not None else True); H = {a: b[k] for a, b in H.items()}; u = xyz(H["ra"], H["dec"]); t = cKDTree(N["u"]); D = H["cz"] / 70 / (1 + .775 * H["cz"] / C) ; D = D / (1 + H["cz"] / C)
    nb = t.query_ball_point(u, 2 * np.sin(np.minimum(max(o["iso"], o["R"][1]) / 1e3 / D, .6) / 2), workers=4); n = np.array([len(a) for a in nb]); i = np.repeat(np.arange(len(u)), n); j = np.concatenate([np.array(a, int) for a in nb]); s = arc(u[i], N["u"][j]); raw = N["cz"][j] - H["cz"][i]; cz = H["cz"].copy(); me = (s < 5) & (np.abs(raw) < 300)
    own = np.full(len(u), -1); own[i[me][::-1]] = j[me][::-1]; has = own >= 0
    if o["opt"]: cz = np.where(has, N["cz"][own], cz)
    R = s * D[i] * 1e3 / 206264.8; dv = (N["cz"][j] - cz[i]) / (1 + cz[i] / C); mine = (j == own[i]) | (s < np.maximum(o["own"] * H["r26"][i], 8)) & (np.abs(dv) < 500); big = ~mine & (np.abs(dv) < 1000) & (N["lm"][j] > H["mb"][i] - o["small"]) & (R < o["iso"]); lone = np.ones(len(u), bool); lone[i[big]] = False
    c = lone[i] & ~mine & (np.abs(dv) < o["W"]) & (R >= o["R"][0]) & (R < o["R"][1]) & (s > o["beam"]); H.update(Dm=D, lone=lone, has=has); return H, dict(i=i[c], R=R[c], dv=dv[c], src=N["src"][j[c]], lm=N["lm"][j[c]], s=s[c]), o
# ---------------------------------------------------------------- the models: V^2 at radius r (kpc) round a host
RR = np.geomspace(5, 1500, 110)
_h = {}
def recipes():
    if not _h: sys.path[:0] = [os.path.join(D22, d) for d in ("APF1_apertif_fresh_outer_speeds", "DSC1_disc_ladder_fair_halos")]; import dsc1 as D1; _h.update(TAB=D1.TAB, CC=D1.Q.CC[D1.CONC], RHOC=D1.P.RHOC)
    return _h
def nfw(M):
    h = recipes(); c = h["CC"](M); Rv = (3 * M / (800 * math.pi * h["RHOC"])) ** (1 / 3); m = lambda x: np.log(1 + x) - x / (1 + x); return G * X5 / (1 + X5) * M[:, None] * m(RR[None] * (c / Rv)[:, None]) / m(c)[:, None] / RR
_f = {}
def calm(ft):
    """mass of cold charge inside r over the ordinary mass, against r over root(G M / a0): GWP16's and GWP18's halo runs. [growth, X, run mass, radius]"""
    if ft not in _f:
        XS, AG = (5.41, 8., 12.5, 20., 30., 60.), (.25, .5, .7, 1., 1.4, 2.8); q = np.geomspace(.2, 800, 160)
        def one(M, X, a):
            f = ["%s/%s_%g_%g_%g.npz" % (os.path.join(E_, "gwp16" if a in (.5, 1.) or X > 25 else "gwp18"), ft, M, X, b) for b in ((.5, 1.) if X > 25 else (a,))]; o = []
            for p in f: z = np.load(p); s = np.argsort(z["r"]); o.append(np.interp(np.log(q * math.sqrt(G * M / A0[ft])), np.log(z["r"][s]), np.cumsum(z["m"][s])) / M)
            return np.mean(o, 0)
        _f[ft] = np.array([[[one(M, X, a) for M in (1e10, 1e11)] for X in XS] for a in AG]), q, XS, AG
    return _f[ft]
def node(v, N): L = np.log(N); w = np.clip(np.log(v), L[0], L[-1]); j = np.clip(np.searchsorted(L, w) - 1, 0, len(N) - 2); return j, (w - L[j]) / (L[j + 1] - L[j])
def v2(model, ms, mg, ft="canonical", eta=2., lam=0., am=.7):
    """V^2 [host, RR]. law: ordinary matter alone; moster, behroozi, lensing: ordinary halos by star mass; count: the lensing halo of the middle disc of like ordinary mass; calm: the calm-charge form's own halos with supply 5.41 (1 + eta x star share) and growth am 10^(lam x)"""
    M = 10 ** ms + 10 ** mg; b = G * M[:, None] / RR
    if model == "law": g = b / RR; return RR * (g / 2 + np.sqrt(g * g / 4 + A0[ft] * g))
    if model == "calm":
        t, q, XS, AG = calm(ft); j, h = node(5.41 * (1 + eta * 10 ** ms / M), XS); k, w = node(am * 10 ** (lam * share(ms, mg)), AG); m = np.clip(L10(M / 1e10), 0, 1); y = np.log(RR[None] / np.sqrt(G * M / A0[ft])[:, None]); u = np.clip((y - math.log(q[0])) / math.log(q[1] / q[0]), 0, len(q) - 1.001); i = u.astype(int); f = u - i; o = 0
        for kk, wk in ((k, 1 - w), (k + 1, w)):
            for jj, wj in ((j, 1 - h), (j + 1, h)):
                for mm, wm in ((0, 1 - m), (1, m)): z = t[kk, jj, mm]; n = np.arange(len(M))[:, None]; o = o + (wk * wj * wm)[:, None] * ((1 - f) * z[n, i] + f * z[n, i + 1])
        return b * (1 + o)
    x = ms if model != "count" else None
    if x is None: g_ = np.linspace(7, 12, 501); x = np.interp(L10(M), L10(10 ** g_ + 10 ** (g_ + 0 + MID_OF(g_))), g_)
    h = recipes(); return b + nfw(10 ** np.interp(x, *h["TAB"][model if model != "count" else "lensing"]))
def _mid():
    mb = np.linspace(8, 12, 401); r = MID(np.clip(mb, 8.5, 11.5)); s = mb - L10(1 + 10 ** r); return lambda ms: np.interp(ms, s, r)
MID_OF = _mid()
RG = np.geomspace(20, 420, 70)
def kernel(g=2.2, rmax=1000., beta=0.):
    """[R, RR]: sigma_los^2(R) = kernel . V^2 for companions spread as r^-g out to rmax, orbits alike in all directions (beta 0)"""
    r = np.geomspace(RR[0], RR[-1], 1500); I = np.array([np.interp(np.log(r), np.log(RR), e) for e in np.eye(len(RR))]); w = np.where(r < rmax, r ** (2 * beta - g), 0) * I; d = math.log(r[1] / r[0]); s = np.cumsum((w * d)[:, ::-1], 1)[:, ::-1] * r ** (-2 * beta); o = []
    for R in RG: t = np.linspace(0, math.acosh(max(rmax / R, 1.0001)), 400); x = R * np.cosh(t); n = x ** -g * x; o.append(np.array([(np.interp(np.log(x), np.log(r), q) * x * (1 - beta * (R / x) ** 2)).sum() for q in s]) / n.sum())
    return np.array(o)
def sigma(V2, i, R, K):
    """line-of-sight speed spread at each companion: V2 [host, RR]"""
    S2 = V2 @ K.T; u = (np.log(R) - math.log(RG[0])) / math.log(RG[1] / RG[0]); j = np.clip(u.astype(int), 0, len(RG) - 2); f = np.clip(u - j, 0, 1); return np.sqrt((1 - f) * S2[i, j] + f * S2[i, j + 1])
# ---------------------------------------------------------------- the fit
MB = np.arange(9.7, 11.31, .2); RINGS = (80., 150.); EV = 25.
def cells(H, P): return np.digitize(P["R"], RINGS) * 100 + np.clip(((H["mb"][P["i"]] - 9.7) / .4).astype(int), 0, 3) * 10 + np.digitize(H["x"][P["i"]], (-.15, .15))
def fit(dv, s0, x, m, cell, W, w=None, b0=0., slope=True, it=60):
    """dv is a Gaussian of width s0 10^(a_m + b x), with EV of error, over a flat floor whose share is free in every cell. Returns b, a"""
    w = np.ones(len(dv)) if w is None else w; _, m = np.unique(m, return_inverse=True); _, cell = np.unique(cell, return_inverse=True); a, b = np.zeros(m.max() + 1), b0; f = np.full(cell.max() + 1, .2); nc = np.maximum(np.bincount(cell, w), 1e-9); from scipy.special import erf; q2 = dv ** 2
    for n in range(it):
        v = s0 ** 2 * 10 ** (2 * (a[m] + b * x)); s2 = v + EV ** 2; s = np.sqrt(s2); g = np.exp(-.5 * q2 / s2) / (s * math.sqrt(2 * math.pi)) / erf(W / s / math.sqrt(2)); p = (1 - f[cell]) * g; p = p / (p + f[cell] / (2 * W)); f = np.clip(np.bincount(cell, w * (1 - p)) / nc, 1e-4, .999); k = 2.302585 * v / s2; r = w * p * k * (q2 / s2 - 1); h = 2 * w * p * k * k; hm = np.bincount(m, h) + 1e-9; gm = np.bincount(m, r)
        if slope: hx = np.bincount(m, h * x); sb = (h * x * x).sum() - (hx * hx / hm).sum(); db = ((r * x).sum() - (hx * gm / hm).sum()) / sb; db = np.clip(db, -.1, .1); b += db; a = a + np.clip((gm - hx * db) / hm, -.2, .2)
        else: db = 0; a = a + np.clip(gm / hm, -.2, .2)
        if n > 8 and abs(db) < 1e-5 and abs(gm / hm).max() < 1e-4: break
    return b, a, f, p
