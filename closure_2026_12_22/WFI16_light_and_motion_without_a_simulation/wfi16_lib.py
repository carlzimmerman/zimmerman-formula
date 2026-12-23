"""WFI16 library: bent light round DESI's lone galaxies, weighted by their companions, turned into the spread of the companions' speeds by the Jeans equation; the pull from speeds over the pull from light. No simulated halo enters sky().
Needs WFI10_STORE, WFI7_STORE, WFI4_DESI, WFI7_CAT (folders outside git). kappa = 1/2, 5.41 and L* are FITTED; no footing enters; adopts nothing; "cold" means cold dark energy, never a particle."""
import os, sys, math; ME = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(ME); [sys.path.insert(0, os.path.join(UP, d)) for d in ("WFI7_equal_mass_by_light", "WFI10_one_halo_for_all")]
import numpy as np, scipy.sparse as sp
from scipy.optimize import least_squares
import wfi10_box as B4, wfi7_grade as G7
from wfi7_lib import RM, ring, ED
OUTD = os.path.join(os.path.dirname(UP), "_external_data", "wfi16"); GK = 4.30091e-6; LT = math.log(10)
SHELL = (dict(near=(.05, .09), mid=(.09, .15), far=(.15, .20)), dict(near=9.5, mid=10., far=10.3)); SM = ("near", "mid", "far"); EB = np.array([10.6, 10.9, 11.2, 11.7])
SKY = dict(B4.OS["desi"], shells=SHELL); BOX = dict(B4.OB["desi"], shells=SHELL)
RV = np.array([30., 70, 110, 160, 220, 300]); NV = len(RV) - 1                                                       # rings for speeds
RP = np.array([30., 50, 75, 110, 160, 230, 300, 420, 600, 800, 1000])                                               # rings for the number profile
VE = np.r_[np.arange(0, 1000, 20.), np.arange(1000, 1501, 100.)]; NBV = len(VE) - 1
RS = np.geomspace(20, 200, 6); AG = np.exp(np.arange(-2.6, 2.21, .1)); GH = np.polynomial.hermite_e.hermegauss(11)
MAIN = dict(beta=0., s=.35, cw="both", floor="flat", W=1500, halo="nfw", rings=slice(0, 7), nu="bend", comp=True, star=1., verr=15.)
# ------------------------------------------------------------------ who is counted
def complete(R, red):
    """share of targets near a host with a measured redshift, over the share far out (rbc1_fibres.out)"""
    x = np.log([34, 45, 59, 77, 101, 133, 175, 230, 300, 392, 560, 840]); r = np.array([.60, .62, .66, .65, .69, .71, .72, .74, .76, .77, .78, .79]) / .79; b = np.array([.70, .65, .68, .69, .72, .74, .75, .78, .78, .79, .79, .80]) / .80; l = np.log(R); return np.where(red, np.interp(l, x, r), np.interp(l, x, b))
def gather(T, o, keep=None, see=None):
    """hosts (one entry per shell) and their pairs out to 1 Mpc: dict of host arrays and pair arrays"""
    H, P, off = [], [], 0
    for q, s in enumerate(SM):
        p = B4.prep(T, s, o, None if see is None else see[q]); ok = p["ok"] & (True if keep is None else keep); ix = np.cumsum(ok) - 1 + off; k = np.flatnonzero(p["lim"] & ok[T["I"]] & (T["R"] > 30) & (T["R"] < 1000)); h = np.flatnonzero(ok); H.append(np.c_[h, np.full(len(h), q), p["ib"][h]]); P.append(np.c_[ix[T["I"][k]], T["R"][k], T["dv"][k], k]); off += len(h)
    H, P = np.concatenate(H), np.concatenate(P); h = H[:, 0]; return dict(h=h, shell=H[:, 1], cl=H[:, 2], lm=T["lm"][h], n=len(h), I=P[:, 0].astype(int), R=P[:, 1], v=np.abs(P[:, 2]), k=P[:, 3].astype(int))
def company(D):
    """companions at 30 to 300 kpc less chance ones (three times those at 1000 to 1500 km/s, by class and shell)"""
    u = D["R"] < 300; n = np.bincount(D["I"][u], minlength=D["n"]).astype(float); w = np.bincount(D["I"][u & (D["v"] > 1000)], minlength=D["n"]); c = D["cl"] * 3 + D["shell"]; D["b"] = (3 * np.bincount(c, w, 9) / np.maximum(np.bincount(c, minlength=9), 1))[c]; D["num"] = n; return D
def skydata(alldesi=False, src="2"):
    """lenses of both skies with their companions; alldesi: speeds from every lone host, weighted to the lenses' star masses and redshifts"""
    T, _ = B4.skypairs("desi", SKY); d = np.load(os.path.join(B4.XD, "desi.npz")); H = np.flatnonzero((d["z"] > .02) & (d["z"] < .20) & (d["lm"] >= 10.6) & (d["lm"] < 11.7)); assert len(H) == T["n"]; tr = B4.cKDTree(B4.U(d["ra"][H], d["dec"][H])); LN = []
    for a, nm in enumerate(("kids", "new")):
        S = G7.Sky(nm, src if nm == "new" else src if src == "3" else "2"); e, i = tr.query(B4.U(S.ra, S.de)); m = np.flatnonzero((e * 206265 < 1) & (np.abs(d["z"][H][i] - S.z) < 1e-3) & (S.z > .05) & (S.z < .20)); LN.append(dict(i=i[m], O=S.O[m][:, :3], R=S.R[m][:, :3], c=S.c[m], pt=S.pt[m] + 20 * a, sky=np.full(len(m), a), strict=S.strict[m]))
    L = {k: np.concatenate([x[k] for x in LN]) for k in LN[0]}; at = np.full(T["n"], -1); at[L["i"]] = np.arange(len(L["i"])); D = gather(T, SKY, at >= 0); j = at[D["h"]]; [D.__setitem__(k, L[k][j]) for k in ("O", "R", "c", "pt", "sky", "strict") if k != "R"]; D["Rn"] = L["R"][j]; D["red"], D["z"] = T["red"][D["h"]], T["z"][D["h"]]
    for c in range(3):                                                                                              # the two shape catalogues count weight in different units: put on inverse variance
        x = [((D["O"][k, 2, :7]).sum() / ((D["O"][k, 1, :7] * D["c"][k, None]) ** 2).sum()) for k in (np.flatnonzero((D["cl"] == c) & (D["sky"] == a)) for a in (0, 1))]; k = (D["cl"] == c) & (D["sky"] == 1); D["O"][k] *= x[1] / x[0]; D["Rn"][k] *= x[1] / x[0]
    D["W"] = D["O"][:, 2, :7].sum(1); D["cp"] = complete(D["R"], D["red"][D["I"]]); company(D)
    if not alldesi: return D, None
    A = gather(T, SKY); A["red"], A["z"] = T["red"][A["h"]], T["z"][A["h"]]; A["pt"] = T["blk"][A["h"]]; ce = lambda Q: Q["cl"] * 1000 + (Q["red"] * 500) + np.clip(((Q["lm"] - 10.6) / .1 + 1e-6).astype(int), 0, 11) * 20 + np.clip(((Q["z"] - .05) / .015).astype(int), 0, 9); A["W"] = (np.bincount(ce(D), D["W"], 3000) / np.maximum(np.bincount(ce(A), minlength=3000), 1))[ce(A)]; A["cp"] = complete(A["R"], A["red"][A["I"]]); return D, company(A)
# ------------------------------------------------------------------ mass profiles, per unit amplitude (Msun)
def mhalo(r, rs, kind="nfw"):
    """mass inside r of density 1 / (r (r + rs)^2), amplitude such that 1 = rho_s 4 pi rs^3; power: density r^-g, 1 inside 100 kpc (rs is then the slope)"""
    return np.log1p(r / rs) - r / (r + rs) if kind == "nfw" else (r / 100.) ** (3 - rs)
def dsig(rs, kind="nfw", R=RM):
    """excess surface density of the same at R, Msun/pc^2 per Msun, averaged over the rings"""
    u = np.linspace(0, 12, 1500); out = np.empty(len(R)); lo = np.geomspace(1e-3, 1, 400); dens = (lambda r: 1 / (4 * np.pi * r * (r + rs) ** 2)) if kind == "nfw" else (lambda r: (3 - rs) / (4 * np.pi) * 100. ** (rs - 3) * r ** -rs)
    for i, x in enumerate(R): r = x * np.cosh(u); d = dens(r); S = 2 * G7.TZ(d * r, u); M = mhalo(x, rs, kind) + G7.TZ(4 * np.pi * r * r * d * (1 - np.tanh(u)) * x * np.sinh(u), u); out[i] = M / (np.pi * x * x) - S
    return ring(out / 1e6)
PT = ring(1 / (np.pi * RM ** 2) / 1e6); PW = np.array([1.5, 1.7, 1.9, 2.1, 2.3, 2.5])
_ds = {}
def shapes(kind):
    if kind not in _ds: _ds[kind] = [(x, dsig(x, kind)) for x in (RS if kind == "nfw" else PW)]
    return _ds[kind]
# ------------------------------------------------------------------ companions' number profile and the Jeans equation
RG = np.geomspace(5, 12000, 900)
def nufun(p, r): a, b, r0 = p; return (r / 100.) ** -a * (1 + (r / r0) ** 2) ** (-(b - a) / 2)
_t = np.linspace(0, 7, 500)
def project(f, R): r = np.outer(R, np.cosh(_t)); return 2 * G7.TZ(f(r) * r, _t, axis=1)
def numberprofile(R, v, w, kind="bend"):
    """3D number profile from the ring counts to 1 Mpc, chance pairs off"""
    k = np.digitize(R, RP) - 1; e = lambda q, p: np.bincount(k[q], w[q] ** p, len(RP) - 1); a, b = v < 1000, v > 1000; A = np.pi * (RP[1:] ** 2 - RP[:-1] ** 2); y = (e(a, 1) - 2 * e(b, 1)) / A; s = np.sqrt(e(a, 2) + 4 * e(b, 2)) / A; s = np.maximum(s, 1e-3 * np.abs(y).max() * (RP[0] / RP[:-1]) ** 2); x = np.sqrt((RP[1:] ** 2 + RP[:-1] ** 2) / 2); f = (lambda p: (p[1], p[1], 300.)) if kind == "power" else (lambda p: (p[1], p[1] + abs(p[2]), np.exp(p[3]))); u = slice(0, 6) if kind == "power" else slice(None); n0 = y[4] / project(lambda r: nufun((2., 2., 300.), r), x[4:5])[0]
    r = lambda p: ((np.exp(p[0]) * n0 * project(lambda r: nufun(f(p), r), x) - y) / s)[u]; best = min((least_squares(r, p0, bounds=([-5, .3, 0, np.log(60)][:len(p0)], [5, 3.4, 4, np.log(900)][:len(p0)])) for p0 in (([0, 2.], ) if kind == "power" else ([0, 1.2, 1.5, np.log(250)], [0, 1.8, 1., np.log(400)]))), key=lambda z: z.cost); return f(best.x), 2 * best.cost
def sigmalos(nu, m, beta, R):
    """line of sight spread squared at R for the mass profile m(r) (Msun), tracers nu, orbits beta"""
    n = nufun(nu, RG); y = n * RG ** (2 * beta) * GK * m / RG; l = np.log(RG); c = np.r_[0, np.cumsum((.5 * (y[1:] + y[:-1]) * np.diff(l))[::-1])][::-1]; ns = c * RG ** (-2 * beta); r = np.outer(R, np.cosh(_t)); N = lambda q: np.exp(np.interp(np.log(r), l, np.log(np.maximum(q, 1e-300)))); r_ = r * 1.; return G7.TZ(N(ns) * r_ * (1 - beta * (R[:, None] / r) ** 2), _t, axis=1) / G7.TZ(N(n) * r_, _t, axis=1)
def ringmean(nu, m, beta, R, w):
    """the same averaged over the pairs' own distances, ring by ring"""
    g = np.geomspace(30, 300, 24); s = sigmalos(nu, m, beta, g); y = np.interp(np.log(R), np.log(g), s); k = np.digitize(R, RV) - 1; return np.bincount(k, w * y, NV) / np.maximum(np.bincount(k, w, NV), 1e-300)
# ------------------------------------------------------------------ likelihood of the speeds
def cdfs(s2, W, verr, wq, ag):
    """share of pairs per speed bin inside W for the factors ag on the pull; s2: spread squared for each mass of the mix, wq: its share of the pairs"""
    from scipy.special import erf; sg = np.sqrt(ag[:, None] * s2[None] + 2 * verr ** 2); E = VE[VE <= W + 1e-6]; c = (erf(E[None, None] / (sg[..., None] * 2 ** .5)) * wq[None, :, None]).sum(1); return np.maximum(np.diff(c, axis=1) / c[:, -1:], 1e-12)
def bestfloor(h, p, u):
    """h [draw, bin], p [factor, bin], u [bin]: the largest ln likelihood over the share of the floor (Newton steps kept inside a shrinking bracket)"""
    lo, hi = np.full((len(h), len(p)), 1e-5), np.full((len(h), len(p)), 1 - 1e-5); d = u - p; f = np.full(lo.shape, .1)
    for _ in range(9): q = d[None] / (p[None] + f[..., None] * d[None]); g = np.einsum("db,dab->da", h, q) if q.shape[0] == len(h) else (h[:, None] * q).sum(-1); g2 = -(h[:, None] * q * q).sum(-1); lo, hi = np.where(g > 0, f, lo), np.where(g > 0, hi, f); t = f - g / np.where(g2 < 0, g2, -1); f = np.where((t > lo) & (t < hi), t, .5 * (lo + hi))
    return (h[:, None] * np.log(p[None] + f[..., None] * d[None])).sum(-1), f
# ------------------------------------------------------------------ halos of one mean mass and a spread
CN = np.array([4., 5.2, 6.5, 8.1, 10., 12.3, 15.]); SS = np.arange(0, .71, .1); LM = np.arange(10.8, 15.01, .05); RVIR = 237.6                 # concentrations, spreads (dex), mean masses; kpc at 1e12 Msun (110 times the critical density at redshift 0.13): only names the mass
_tb = {}
def mixture(s):
    """masses over their mean, and shares, of a lognormal spread of s dex"""
    x, w = GH; return np.exp(s * LT * x - (s * LT) ** 2 / 2), w / w.sum()
def halotable(kind):
    """light and mass profile of a halo on the grid of masses LMF for each concentration (power: slope)"""
    if kind not in _tb:
        LMF = np.arange(8.6, 17.4, .1); rs = np.geomspace(1, 9000, 90); dt = np.array([dsig(x) for x in rs]) if kind == "nfw" else None; o = []
        for c in (CN if kind == "nfw" else PW):
            if kind == "nfw": r = RVIR * (10 ** (LMF - 12)) ** (1 / 3) / c; A = 10 ** LMF / (np.log1p(c) - c / (1 + c)); q = np.clip(np.interp(np.log(r), np.log(rs), np.arange(90)), 0, 88.999); i = q.astype(int); f = (q - i)[:, None]; o.append((LMF, A[:, None] * ((1 - f) * dt[i] + f * dt[i + 1]), A[:, None] * np.array([mhalo(RG, x) for x in r])))
            else: v = 10 ** (LMF * 2 / 3 - 12 * 2 / 3 + 12); o.append((LMF, v[:, None] * dsig(c, "power"), v[:, None] * mhalo(RG, c, "power")))    # mass inside 100 kpc grows as halo mass to 2/3, as in halos of one density
        _tb[kind] = o
    return _tb[kind]
def look(tab, lm, col):
    l = tab[0]; q = np.clip((lm - l[0]) / .1, 0, len(l) - 1.001); i = q.astype(int); f = (q - i)[..., None]; return (1 - f) * tab[col][i] + f * tab[col][i + 1]
# ------------------------------------------------------------------ one class
def light(D, k, M, comp=0):
    """excess surface density by ring; M [draw, lens]: weights (companions less chance, times redraws); random points taken off"""
    a = M @ (D["O"][k, comp] * D["c"][k, None]) / (M @ D["O"][k, 2]); return a - M @ (D["Rn"][k, comp] * D["c"][k, None]) / (M @ D["Rn"][k, 2])
def redraw(pt, seed, nb=400):
    g = np.random.default_rng(seed); n = len(pt); q = np.unique(pt); return np.concatenate([np.ones((1, n)), np.array([(pt != p) * 1. for p in q]), np.array([np.bincount(g.integers(0, n, n), minlength=n) for _ in range(nb)], float).reshape(nb, n)]), len(q)
def spread(x, nj):
    j, b = x[1:nj + 1], x[nj + 1:]; e = math.sqrt((nj - 1) / nj * ((j - j.mean()) ** 2).sum()) if nj > 1 else 0.; return max(e, float(b.std()) if len(b) > 1 else 0.)
def histo(D, k, wp, M):
    """speeds of the pairs of hosts k by ring and bin, for each redraw M [draw, host]"""
    at = np.full(D["n"], -1); at[k] = np.arange(len(k)); u = (at[D["I"]] >= 0) & (D["R"] < 300); i = at[D["I"][u]]; c = (np.digitize(D["R"][u], RV) - 1) * NBV + np.clip(np.digitize(D["v"][u], VE) - 1, 0, NBV - 1); S = sp.csr_matrix((wp[u], (i, c)), shape=(len(k), NV * NBV)); return np.asarray((S.T @ M.T).T).reshape(len(M), NV, NBV)
def one(D, k, o=MAIN, V=None, kv=None, seed=0, nb=300, comp=0, Y=None, var=None, plain=False, Yp=None, vp=None, trial=None):
    """hosts k of D: ln of the factor speeds ask for, factor light asks for, per redraw. V, kv: other hosts for the speeds. Y, var: light handed in (the box). o["s"]: None = the spread is read off the speeds. Yp, vp: light with every lens counted once, for the weights of the concentrations. trial: (light per try, pairs of the sky): noisy tries in place of redraws, or, with as many rows as redraws, the box counted as if it had the sky's number of pairs"""
    o = dict(MAIN, **o); same = V is None; V = D if same else V; kv = k if same else kv; M, nj = redraw(D["pt"][k], seed, nb); Mv, njv = (M, nj) if same else redraw(V["pt"][kv], seed + 7, nb); lw = np.ones(len(k)) if plain else (D["num"] - D["b"])[k]
    if not same: m = min(nj, njv); M, Mv = (np.concatenate([x[:1], x[1:1 + m], x[1 + n:]]) for x, n in ((M, nj), (Mv, njv))); nj = m
    if Y is None: x = D["O"][k, 1] * D["c"][k, None] * lw[:, None]; var = (x ** 2).sum(0) / (lw @ D["O"][k, 2]) ** 2; Y = light(D, k, M * lw, comp)
    if Yp is None and comp == 0: x = D["O"][k, 1] * D["c"][k, None]; vp = (x ** 2).sum(0) / D["O"][k, 2].sum(0) ** 2; Yp = light(D, k, np.ones((1, len(k))))[0]
    vw = lw * D["W"][k]; ms = o["star"] * (vw * 10 ** D["lm"][k]).sum() / vw.sum(); rg = o["rings"]; iv = 1 / var[rg]; wp = V["wp"] if "wp" in V else V["W"][V["I"]]; at = np.zeros(V["n"], bool); at[kv] = True; u = at[V["I"]]; nu, nc = numberprofile(V["R"][u], V["v"][u], (wp / (V["cp"] if o["comp"] else 1.))[u], o["nu"]); H = histo(V, kv, wp, Mv); iu = u & (V["R"] < 300); nv = (VE[1:] <= o["W"] + 1e-6).sum(); U = np.diff(VE)[:nv] / o["W"]
    if o["floor"] == "far": q = u & (V["R"] > 500); fl = np.bincount(np.clip(np.digitize(V["v"][q], VE) - 1, 0, NBV - 1), wp[q], NBV); fl = np.r_[fl[:50].reshape(10, 5).sum(1).repeat(5) / 5, np.full(5, fl[50:].sum() / 5)]; U = fl[:nv] / fl[:nv].sum()
    neff = (wp[iu].sum()) / (wp[iu] ** 2).sum(); H = H * neff
    if trial is not None: Y, npair = trial; g_ = np.random.default_rng(seed + 99); H = np.concatenate([H * npair / H[0].sum()] if len(Y) == len(H) else [H[:1] * npair / H[0].sum(), g_.poisson(H[0] * npair / H[0].sum(), (len(Y) - 1,) + H[0].shape)]); nj = nj if len(Y) == len(Mv) else 0
                                                      # weights scaled so that the likelihood counts pairs
    sg = SS if o["s"] is None else np.array([o["s"]]); res = []; unit = ringmean(nu, np.ones(len(RG)), o["beta"], V["R"][iu], wp[iu])
    for ci, tab in enumerate(halotable(o["halo"])):
        lf = tab[0]; HS = np.array([ringmean(nu, m, o["beta"], V["R"][iu], wp[iu]) for m in tab[2][::4]]); lh = lf[::4]
        for s in sg:
            e, wq = mixture(s); T = ms * PT + np.array([wq @ look(tab, lm + np.log10(e), 1) for lm in LM]) if comp == 0 else None; j = None
            if comp == 0: j = int((((Y[0] - T) ** 2)[:, rg] * iv).sum(1).argmin()); T0 = T[j]; q = Y[0] if o["cw"] == "own" else Yp; ip = 1 / (var if o["cw"] == "own" else vp)[rg]; c2 = float((((q - T) ** 2)[:, rg] * ip).sum(1).min())
            else: j = int(np.argmin(np.abs(LM - 12.8))); T0 = ms * PT + wq @ look(tab, LM[j] + np.log10(e), 1); c2 = 0.
            al = (Y[:, rg] * T0[rg] * iv).sum(1) / (T0[rg] ** 2 * iv).sum(); lq = LM[j] + np.log10(e); s2 = ms * unit[:, None] + np.exp(np.array([np.interp(lq, lh, np.log(HS[:, r])) for r in range(NV)])); L = np.zeros((len(H), len(AG)))
            res.append(dict(c=ci, s=s, lm=LM[j], c2=c2, al=al, s2=s2, wq=wq, m=[ms + wq @ [np.interp(np.log(r), np.log(RG), v) for v in look(tab, lq, 2)] for r in (100., 200., 300.)]))
    c0 = np.array([r["c2"] for r in res]).reshape(-1, len(sg)); L0 = [sum(bestfloor(H[:1, r, :nv], cdfs(z["s2"][r], o["W"], o["verr"], z["wq"], AG), U)[0][0] for r in range(NV)) for z in res]; top = max(l.max() for l in L0); a0 = np.array([AG[l.argmax()] for l in L0 if l.max() > top - 12]); la = np.arange(np.log(a0.min()) - .42, np.log(a0.max()) + .43, .035); ag = np.exp(la); LL = []
    for z in res: F = [bestfloor(H[:, r, :nv], cdfs(z["s2"][r], o["W"], o["verr"], z["wq"], ag), U) for r in range(NV)]; LL.append(sum(f[0] for f in F)); z["F"] = [f[1][0, LL[-1][0].argmax()] for f in F]
    LL = np.array(LL).reshape(len(c0), len(sg), len(H), len(ag)); lc = LL[:, :, 0].max((1, 2)); lc = lc - lc.max(); cw = np.exp(-.5 * (c0.min(1) - c0.min()) + (lc if o["cw"] == "both" else 0)); cw /= cw.sum(); f = np.empty((len(c0), len(H))); av, sm = f.copy(), f.copy(); AL = np.array([z["al"] for z in res]).reshape(len(c0), len(sg), len(H))
    for i in range(len(c0)): P = np.exp(LL[i] - LL[i].max((0, 2))[None, :, None]); P /= P.sum((0, 2))[None, :, None]; f[i] = (P * AL[i][..., None] * np.exp(-la)).sum((0, 2)); av[i] = (P * la).sum((0, 2)); sm[i] = (P * sg[:, None, None]).sum((0, 2))
    f_ = cw @ f; sh = math.sqrt(max(cw @ (f[:, 0] - f_[0]) ** 2, 0)); b = res[int(cw.argmax()) * len(sg) + int(np.argmin(np.abs(sg - sm[cw.argmax(), 0])))]; z = dict(F=f_, shape=sh, al=cw @ AL.mean(1), av=cw @ av, s=cw @ sm, nj=nj, p=cw, nu=nu, nc=nc, ms=ms, Y=Y[0], var=var, s2=b["s2"] @ b["wq"], lm=b["lm"], m=b["m"], floor=b["F"], c2=float(c0.min()), pairs=int(iu.sum()), hosts=len(k), ps=np.exp(LL[cw.argmax()][:, 0].max(1) - LL[cw.argmax()][:, 0].max())); z["own"] = spread(f_, nj); z["Fc"] = f[:, 0]; z["Lc"] = lc
    return z
def join(zs, w=None):
    """F joined over classes, inverse variance of own and shape errors unless weights are given: value, own error, shape error (common to the classes), weights"""
    if w is None: e = np.array([math.hypot(z["own"], z["shape"]) for z in zs]); w = e ** -2 / (e ** -2).sum()
    nj = min(z["nj"] for z in zs); f = w @ np.array([np.r_[z["F"][:nj + 1], z["F"][z["nj"] + 1:]] for z in zs]); return f[0], spread(f, nj), float(w @ np.array([z["shape"] for z in zs])), w
# ------------------------------------------------------------------ the box
def boxdata(draw=1, W=None, axes=(0, 1, 2)):
    """the box's lone hosts with companions (WFI10's settings) and the light of the same hosts (WFI7's), weighted to the lenses' star masses and shells. W: dict of the lenses' weights by cell"""
    den = B4.skypairs("desi", SKY)[1]; keep = []; rm = B4.L.remap; B4.L.remap = lambda a, b: keep.append(rm(a, b)) or keep[-1]; TT, _ = B4.simpairs(den, BOX, draw, axes); B4.L.remap = rm; g = B4.simcat(); km = keep[-1] > min(B4.LC.values()) - .15; gid, orph = g["id"][km], B4.orphans()[km]; r = np.random.default_rng(1000 + draw); import wfi7_sim as S7; base = S7.base()[0]["id"]; F = np.load(os.path.join(G7.STORE, "sim_2720.npz")); out = []
    for ax, T in zip(axes, TT):
        see = [B4.see(T, s, BOX, r) for s in SM]; ids = np.concatenate([base[F[f"{i}{ax}_id"]] for i in range(3)]); lt = np.concatenate([ring(F[f"{i}{ax}_B"].astype(float).sum(0)) for i in range(3)]); lo = np.concatenate([ring(F[f"{i}{ax}_B"][0].astype(float)) for i in range(3)]); q = np.argsort(ids); hid = gid[T["idh"]]; p = np.clip(np.searchsorted(ids[q], hid), 0, len(q) - 1); has = ids[q][p] == hid; D = gather(T, BOX, has, see); h = D["h"]; D["Y"], D["Yo"] = lt[q[p[h]]], lo[q[p[h]]]
        D.update(M=T["Mv"][h] * B4.HB / .7, Rv=T["Rv"][h] * B4.HB / .7, Vm=T["Vm"][h], cen=T["cen"][h], pt=T["blk"][h], ss=T["ss"][h], same=T["same"][D["k"]], orph=orph[T["J"][D["k"]]], r3=T["r3"][D["k"]] * B4.HB / .7, vr=T["vr"][D["k"]], ver=T["ver"][D["k"]], vh=T["vh"][D["k"]], idh=T["idh"][h] , jd=T["J"][D["k"]], frac=np.array([has[np.flatnonzero(B4.prep(T, s, BOX, z)["ok"])].mean() for s, z in zip(SM, see)])); out.append(D)
    off = np.cumsum([0] + [d["n"] for d in out]); D = {k: np.concatenate([d[k] for d in out]) for k in out[0] if k not in ("n", "I")}; D["I"] = np.concatenate([d["I"] + a for d, a in zip(out, off)]); D["n"] = int(off[-1]); D["cp"] = np.ones(len(D["R"]))
    if W is not None: c = cell(D); D["W"] = (W / np.maximum(np.bincount(c, minlength=len(W)), 1))[c]
    return company(D)
def cell(D): return (D["cl"] * 3 + D["shell"]) * 10 + np.clip(((D["lm"] - EB[D["cl"]]) / .05 + 1e-6).astype(int), 0, 9)
def boxone(D, k, var, vp, o=MAIN, slip=1., pairs=None, own=False, plain=False, seed=0, nb=0, trial=None):
    """the same for hosts of the box: light without noise; var, vp: the sky's noise by ring, for weights only. trial: (tries, pairs) with the sky's noise and number of pairs"""
    E = D if pairs is None else company(dict(D, **{q: D[q][pairs] for q in ("I", "R", "v", "cp", "k", "same", "orph", "r3")})); lw = np.ones(len(k)) if plain else (E["num"] - E["b"])[k]; M, nj = redraw(D["pt"][k], seed, nb); w = M * (lw * D["W"][k]); y = D["Yo" if own else "Y"][k]; Y = w @ y / w.sum(1)[:, None] * slip; Yp = D["W"][k] @ y / D["W"][k].sum() * slip; tr = None
    if trial is not None and not trial[0]: tr = (Y, trial[1])
    if trial is not None and trial[0]: g = np.random.default_rng(seed + 5); tr = (Y[0] + np.r_[np.zeros((1, len(var))), g.standard_normal((trial[0], len(var)))] * np.sqrt(var), trial[1])
    return one(E, k, dict(o, comp=False), seed=seed, nb=nb, Y=Y, var=var, plain=plain, Yp=Yp, vp=vp, trial=tr)
def made(D, seed, nus, alpha=.9, beta=0.):
    """known answer: the box's hosts with untruncated halos of their own mass and concentration, light from those, companions drawn from the number profile nus[class] with speeds from the Jeans equation in the host's own halo, a flat floor added"""
    g = np.random.default_rng(seed); K = sys.modules["wfi7_sim"].kernel(2.6) if "wfi7_sim" in sys.modules else __import__("wfi7_sim").kernel(2.6); c = K.conc(D["M"], D["Rv"], D["Vm"]); rs = np.clip(D["Rv"] / c, 8, 600); A = D["M"] / (np.log1p(c) - c / (1 + c)); ms = 10 ** D["lm"]; rg = np.geomspace(8, 600, 40); q = np.clip(np.log(rs / 8) / np.log(rg[1] / rg[0]), 0, 38.999); q0 = q.astype(int); q1 = (q - q0)[:, None]; ds = np.array([dsig(x) for x in rg]); Y = ms[:, None] * PT + A[:, None] * ((1 - q1) * ds[q0] + q1 * ds[q0 + 1]); I, R, V = [], [], []; l = np.log(RG)
    for cl in range(3):
        n = nufun(nus[cl], RG); J = []
        for m in [np.ones(len(RG))] + [mhalo(RG, x) for x in rg]: y = n * GK * m / RG; J.append(np.r_[0, np.cumsum((.5 * (y[1:] + y[:-1]) * np.diff(l))[::-1])][::-1] / n)
        J = np.array(J); f = np.linspace(30, 1000, 2000); pr = f * project(lambda r: nufun(nus[cl], r), f); cum = np.cumsum(pr) / pr.sum(); inn = np.interp(300, f, cum); t = np.linspace(0, 6, 800)
        for sh in range(3):
            k = np.flatnonzero((D["cl"] == cl) & (D["shell"] == sh)); w = (D["M"][k] / 1e13) ** alpha; nm = (D["num"] - D["b"])[k].mean() / inn; ni = g.poisson(nm * w / w.mean()); i = np.repeat(k, ni); r2 = np.interp(g.random(len(i)), cum, f); b = np.clip(np.digitize(r2, np.geomspace(30, 1000, 60)) - 1, 0, 58); tt = np.empty(len(i))
            for j in np.unique(b): u = b == j; r_ = np.exp((np.log(30) + (j + .5) * np.log(1000 / 30.) / 59)) * np.cosh(t); y = np.cumsum(nufun(nus[cl], r_) * r_); tt[u] = np.interp(g.random(u.sum()), y / y[-1], t)
            r3 = np.minimum(r2 * np.cosh(tt), 11000.); lr = np.log(r3); p = np.clip((lr - l[0]) / (l[1] - l[0]), 0, len(l) - 1.001); p0 = p.astype(int); p1 = p - p0; at = lambda a: (1 - p1) * J[a, p0] + p1 * J[a, p0 + 1]; s2 = ms[i] * at(0) + A[i] * ((1 - q1[i, 0]) * at(q0[i] + 1) + q1[i, 0] * at(q0[i] + 2)); I.append(i); R.append(r2); V.append(np.abs(np.sqrt(s2) * g.standard_normal(len(i)) + 15 * 2 ** .5 * g.standard_normal(len(i))))
            nf = g.poisson(D["b"][k].mean() * (1e6 - 900) / (9e4 - 900), len(k)); i = np.repeat(k, nf); I.append(i); R.append(np.sqrt(g.random(len(i)) * (1e6 - 900) + 900)); V.append(g.random(len(i)) * 1500)
    I, R, V = map(np.concatenate, (I, R, V)); u = V < 1500; return company(dict({x: D[x] for x in ("cl", "shell", "lm", "W", "n", "pt", "M")}, I=I[u], R=R[u], v=V[u], cp=np.ones(u.sum()), Y=Y, Yo=Y))
