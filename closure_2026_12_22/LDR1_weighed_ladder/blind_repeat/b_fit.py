"""Blind LDR1: the speed model and the fit.
Law: g = b/2 + sqrt(b^2/4 + a0 b), b = G N M* / r^2 (point mass). Isotropic Jeans, tracers n(r) ~ r^-g1 inside RB, r^-g2 outside:
  Sigma(R) = 2 int n r dr / sqrt(r^2-R^2),  Sigma sig^2(R) = 2 int n g sqrt(r^2-R^2) dr   (exact for isotropic orbits).
Speed fit: dv ~ (1-f_ring) Gaussian(sig_i(N)) cut at the window + f_ring flat; N common to the bin, f free in four rings. Every host counts once."""
from b_common import *
from scipy.optimize import minimize_scalar
from scipy.special import erf
RINGS = np.array([30., 75., 130., 200., 300.]); FINE = np.array([30., 45., 60., 75., 100., 130., 165., 200., 245., 300.]); RB = 120.; WIN = 2000.
GG = np.arange(.6, 4.61, .05); LM = np.arange(9.4, 14.01, .1); RR = np.exp(np.linspace(np.log(28.), np.log(310.), 26))
def lawg(M, r, a0):
    b = GN * M * MSUN / (r * KPC) ** 2; return .5 * b + np.sqrt(.25 * b * b + a0 * b)     # m/s^2
class Model:
    """tables of Sigma and Sigma sig^2, split at RB so that g1 and g2 enter separately. Isotropic orbits only; the law's two-body force is not used."""
    def __init__(s, a0, rmax=1e5):
        s.a0 = a0; x = np.linspace(0, 1, 1201)
        S1 = np.zeros((len(GG), len(RR))); S2 = S1.copy(); P1 = np.zeros((len(GG), len(RR), len(LM))); P2 = P1.copy(); M = 10 ** LM
        for k, R in enumerate(RR):
            # u = arccosh-like substitution r = R cosh t; dr/sqrt(r^2-R^2) = dt ; sqrt(r^2-R^2) dr = R^2 sinh^2 t dt
            tb = np.arccosh(max(RB / R, 1.)); tm = np.arccosh(rmax / R)
            for (lo, hi), S, Pq in (((0, tb), S1, P1), ((tb, tm), S2, P2)):
                if hi <= lo: continue
                t = lo + (hi - lo) * x; r = R * np.cosh(t); wt = np.full(len(x), 1.); wt[1:-1:2] = 4; wt[2:-1:2] = 2; wt *= (hi - lo) / (len(x) - 1) / 3
                n = (r[None, :] / RB) ** -GG[:, None]; S[:, k] = 2 * (n * r * wt).sum(1); ga = lawg(M[:, None], r[None, :], a0)         # masses x r
                K = (R * np.sinh(t)) ** 2
                Pq[:, k, :] = 2 * (n * K * wt) @ ga.T * KPC / 1e6      # kpc * km^2/s^2 per unit density
        s.S1, s.S2, s.P1, s.P2 = S1, S2, P1, P2; s.lR = np.log(RR)
        # ring shares of true companions for each g1 and g2 (fine rings)
        lr = np.linspace(np.log(FINE[0]), np.log(FINE[-1]), 541); s.lr = lr; r2 = np.exp(2 * lr)
        s.C1 = np.zeros((len(GG), len(FINE) - 1)); s.C2 = s.C1.copy(); d = lr[1] - lr[0]; w = np.full(len(lr), d); w[[0, -1]] /= 2
        for C, S in ((s.C1, S1), (s.C2, S2)):
            for a in range(len(GG)):
                y = np.interp(lr, s.lR, S[a]) * r2; cum = np.r_[0, np.cumsum(.5 * (y[1:] + y[:-1]) * d)]; C[a] = np.diff(np.interp(np.log(FINE), lr, cum))
    @staticmethod
    def _gi(g):
        x = (np.clip(g, GG[0], GG[-1] - 1e-9) - GG[0]) / (GG[1] - GG[0]); i = int(x); return i, x - i
    def _lin(s, A, g): i, f = s._gi(g); return np.exp((1 - f) * np.log(A[i] + 1e-300) + f * np.log(A[i + 1] + 1e-300))
    def table(s, g1, g2):
        """ln sig (km/s) on RR x LM"""
        return .5 * np.log((s._lin(s.P1, g1) + s._lin(s.P2, g2)) / (s._lin(s.S1, g1) + s._lin(s.S2, g2))[:, None])
    def ringshare(s, g1, g2): q = s._lin(s.C1, g1) + s._lin(s.C2, g2); return q / q.sum()
    def prepare(s, R, lm):
        """interpolation weights in R for all pairs"""
        x = np.clip((np.log(R) - s.lR[0]) / (s.lR[1] - s.lR[0]), 0, len(RR) - 1.000001); i = x.astype(int); return i, x - i, lm
    def lnsig(s, T, pre, lnN):
        i, f, lm = pre; y = np.clip((lm + lnN / np.log(10) - LM[0]) / .1, 0, len(LM) - 1.000001); j = y.astype(int); h = y - j
        return (1 - f) * ((1 - h) * T[i, j] + h * T[i, j + 1]) + f * ((1 - h) * T[i + 1, j] + h * T[i + 1, j + 1])
    def slopes(s, cnt, err, start=(2., 2.2)):
        """g1, g2 from the counts of true companions in the fine rings (weighted least squares on shares)"""
        tot = cnt.sum(); y = cnt / tot; e = np.maximum(err / tot, 1e-4)
        if not hasattr(s, "RS"):
            c = s.C1[:, None, :] + s.C2[None, :, :]; s.RS = c / c.sum(2, keepdims=True)
        ch = (((s.RS - y) / e) ** 2).sum(2); a, b = np.unravel_index(ch.argmin(), ch.shape); o = []
        a = min(max(a, 1), len(GG) - 2); b = min(max(b, 1), len(GG) - 2)          # quadratic refinement on the grid
        z = ch[a - 1:a + 2, b - 1:b + 2]; ga, gb = (z[2, 1] - z[0, 1]) / 2, (z[1, 2] - z[1, 0]) / 2; haa, hbb, hab = z[2, 1] - 2 * z[1, 1] + z[0, 1], z[1, 2] - 2 * z[1, 1] + z[1, 0], (z[2, 2] - z[2, 0] - z[0, 2] + z[0, 0]) / 4
        det = haa * hbb - hab * hab
        if det > 0 and haa > 0: da, db = -(hbb * ga - hab * gb) / det, -(haa * gb - hab * ga) / det
        else: da = db = 0.
        return GG[a] + .05 * np.clip(da, -1, 1), GG[b] + .05 * np.clip(db, -1, 1)
def solve_f(w, rg, G, U, f):
    """best floor share per ring, for given Gaussian densities G (concave; Newton with clipping)"""
    for _ in range(40):
        ff = f[rg]; q = (U - G) / (G + ff * (U - G)); d1 = np.bincount(rg, w * q, 4); d2 = np.bincount(rg, w * q * q, 4) + 1e-30; fn = np.clip(f + d1 / d2, 1e-4, .999)
        fn = np.where(d1 / d2 + f < 0, np.maximum(f / 4, 1e-4), fn)
        if np.abs(fn - f).max() < 1e-5: return fn
        f = fn
    return f
def like(par, dv, w, rg, T, pre, mod, f0, win=WIN, err2=0., U=None):
    s = np.exp(mod.lnsig(T, pre, par)); s = np.sqrt(s * s + err2) if np.any(err2) else s
    G = np.exp(-.5 * (dv / s) ** 2) / (np.sqrt(2 * np.pi) * s * erf(win / np.sqrt(2) / s)); U = 1 / (2 * win) if U is None else U; f = solve_f(w, rg, G, U, f0); return (w * np.log((1 - f[rg]) * G + f[rg] * U)).sum(), f, G, s
def fit(dv, R, lm, host, mod, wh=None, pairw=False, win=WIN, err2=0., cR=None, start=1.1, slopes=None, loops=3, full=False, U=None):
    """N of a sample. wh: weight of each pair's host (bootstrap number); every host counts once unless pairw. cR: weight per pair used for the number profile only (completeness)."""
    if wh is None: wh = np.ones(len(dv))
    k = wh > 0; dv, R, lm, host, wh = dv[k], R[k], lm[k], host[k], wh[k]
    if np.ndim(err2): err2 = err2[k]
    if cR is not None: cR = cR[k]
    if U is not None: U = U[k]                # shape of the floor per pair (default flat)
    n = np.bincount(host); w = wh / (1. if pairw else n[host]); w = w / w.mean(); rg = np.clip(np.searchsorted(RINGS, R, "right") - 1, 0, 3); rf = np.clip(np.searchsorted(FINE, R, "right") - 1, 0, len(FINE) - 2)
    pre = mod.prepare(R, lm); f = np.array([.05, .1, .15, .25]); g = slopes or (2.0, 2.3); x = start
    for it in range(loops):
        T = mod.table(*g); st = [f]
        def L(y): v = like(y, dv, w, rg, T, pre, mod, st[0], win, err2, U); st[0] = v[1]; return -v[0]
        lo, hi = (np.log(.03), np.log(120.)) if it == 0 else (x - 1., x + 1.)
        r = minimize_scalar(L, bounds=(lo, hi), method="bounded", options=dict(xatol=2e-3 if it < loops - 1 else 5e-4)); x = r.x; l, f, G, s = like(x, dv, w, rg, T, pre, mod, st[0], win, err2, U)
        if slopes is None:
            p = (1 - f[rg]) * G; p = p / (p + f[rg] * (1 / (2 * win) if U is None else U)); wp = w * p * (1 if cR is None else cR); c = np.bincount(rf, wp, len(FINE) - 1); e = np.sqrt(np.bincount(rf, wp ** 2, len(FINE) - 1) + 1e-9); e = np.maximum(e, .5 * np.median(e)); gn = mod.slopes(c, e)
            if it < loops - 1: g = gn
    out = dict(lnN=x, f=f, g=g, L=l)
    if full: q = w * (1 - f[rg]); out["sig"] = np.sqrt((q * s * s).sum() / q.sum()); out["nh"] = len(np.unique(host)); out["np"] = len(dv); out["cnt"] = c if slopes is None else None
    return out
def boot(dv, R, lm, host, mod, nb, rng, **kw):
    hs, inv = np.unique(host, return_inverse=True); o = []
    for _ in range(nb):
        m = np.bincount(rng.integers(0, len(hs), len(hs)), minlength=len(hs)).astype(float); o.append(fit(dv, R, lm, inv, mod, wh=m[inv], **kw))
    return o
def sample(d, lone="lone", need_v=True, red=True, zr=(.02, .16), rr=(30., 300.), win=WIN, lmkey="lm", absmag=False):
    """hosts (index into d) and pairs of the real catalogue; each companion belongs to its nearest lone host. Returns per bin dicts WITHOUT speeds unless the caller reads d['PD']"""
    H = d[lone] & (d["red"] == red) & (d["z"] > zr[0]) & (d["z"] < zr[1]) & np.isfinite(d[lmkey])
    if need_v: H = H & np.isfinite(d["wv"])
    i = d["PI"]; fa = (d["plm"] < d["lm"][i] - .5) if lone == "lone_m" else ((d["pab"] >= d["ab"][i] + 1) if absmag else (d["pap"] >= d["ap"][i] + 1))
    k = np.flatnonzero(d[lone][i] & fa & (np.abs(d["PD"]) < win) & (d["PR"] < 300)); o = k[np.lexsort((d["PR"][k], d["PJ"][k]))]; first = np.r_[True, d["PJ"][o][1:] != d["PJ"][o][:-1]]; k = np.sort(o[first])
    k = k[H[i[k]] & (d["PR"][k] >= rr[0]) & (d["PR"][k] < rr[1])]; lm = d[lmkey]; bins = []
    for b in range(NB):
        q = k[(lm[i[k]] >= EDGES[b]) & (lm[i[k]] < EDGES[b + 1])]; hh = np.flatnonzero(H & (lm >= EDGES[b]) & (lm < EDGES[b + 1])); bins.append(dict(k=q, h=i[q], R=d["PR"][q], lm=lm[i[q]], hosts=hh))
    return bins
