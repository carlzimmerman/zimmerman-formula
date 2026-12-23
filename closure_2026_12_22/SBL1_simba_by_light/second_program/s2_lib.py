"""SBL1 blind second program, common parts. Reads no file of the main program. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json
os.environ.setdefault("OMP_NUM_THREADS", "1"); sys.dont_write_bytecode = True
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..")); EXT = os.path.join(REPO, "_external_data"); CACHE = os.path.join(HERE, "cache"); os.makedirs(CACHE, exist_ok=True)
SIMBA = os.path.join(EXT, "simba_m100n1024_s50_caesar", "m100n1024_140.hdf5"); DESI = os.path.join(EXT, "wfi10", "ML", "bgs-groups-dr1-v1.0.fits"); W7 = os.path.join(REPO, "closure_2026_12_22", "WFI7_equal_mass_by_light")
GK = 4.30091e-6; CL = 299792.458; EDGE = np.array([10.6, 10.9, 11.2, 11.7]); ZR = ((.05, .20), (.05, .25), (.05, .30)); MEAS = .804; AREA = 2720.
RED = np.array([60., 75, 95, 120, 150, 190, 240, 300, 400, 550, 750, 1000]); NR = 11
_g, _w = np.polynomial.legendre.leggauss(3); RP = np.sqrt(RED[:-1, None] ** 2 + (_g + 1) / 2 * (RED[1:, None] ** 2 - RED[:-1, None] ** 2)).ravel()
def ringmean(y): return (y.reshape(y.shape[:-1] + (NR, 3)) * _w / 2).sum(-1)
RHOC = 3 * (.07 ** 2) / (8 * np.pi * GK)                                                   # H0 = 70 km/s/Mpc = 0.07 km/s/kpc
DV = 117.                                                                                  # virial over critical density at z 0.19
# ---------------------------------------------------------------- the halo in units of its scale radius
class Halo:
    """NFW with a smooth edge at 2.6 virial radii (edge=False: none). tables in the virial concentration cv"""
    def __init__(s, edge=True):
        s.cv = np.geomspace(1.2, 60, 16); s.X = np.geomspace(3e-3, 4000, 600); s.Y = np.geomspace(.01, 4000, 440); s.x3 = np.geomspace(1e-5, 2e4, 6000); s.edge = edge
        s.lm3 = []; s.own = np.zeros((16, 600)); s.off = np.zeros((16, 440, 600), "f4"); th = (np.arange(1, 193) - .5) / 192; th = np.pi * th ** 1.8; e = np.pi * (np.arange(193) / 192) ** 1.8; wt = np.diff(e) / np.pi; X = s.X
        for i, c in enumerate(s.cv):
            x = s.x3; r = s.rho(x, c); dm = 4 * np.pi * x ** 3 * r; m = np.r_[0, np.cumsum(.5 * (dm[1:] + dm[:-1]) * np.diff(np.log(x)))] + 2 * np.pi * x[0] ** 2; s.lm3.append(np.log(m))
            S, Cy = s.project(X, c); s.own[i] = Cy / (np.pi * X ** 2) - S; lX, lS = np.log(X), np.log(np.maximum(S, 1e-300))
            for j, y in enumerate(s.Y):
                q = np.sqrt((X[:, None] - y) ** 2 + 4 * X[:, None] * y * np.sin(th / 2) ** 2); B = (np.exp(np.interp(np.log(np.maximum(q, X[0])), lX, lS)) * wt).sum(1); h = 2 * np.pi * B * X ** 2; M = np.r_[0, np.cumsum(.5 * (h[1:] + h[:-1]) * np.diff(lX))] + np.pi * X[0] ** 2 * B[0]; s.off[i, j] = M / (np.pi * X ** 2) - B
        s.mcv = np.array([np.exp(np.interp(np.log(c), np.log(s.x3), s.lm3[i])) for i, c in enumerate(s.cv)])
        c2 = np.geomspace(.6, 60, 400); s.c200 = np.array([np.exp(np.interp(np.log(200 / DV), (np.log(3) + s.lm3[i] - np.log(4 * np.pi) - 3 * np.log(s.x3) - np.log(3 * s.mcv[i] / (4 * np.pi * c ** 3)))[::-1], np.log(s.x3)[::-1])) for i, c in enumerate(s.cv)])
    def rho(s, x, c): t = 2.6 * c; return (t * t / (t * t + x * x)) ** 2 / (x * (1 + x) ** 2) if s.edge else 1 / (x * (1 + x) ** 2)
    def project(s, X, c, n=1600):
        """column density, and mass inside the cylinder: all shells inside X, and of each shell outside the share 1 - sqrt(1 - X^2/x^2)"""
        X = np.atleast_1d(X); u = np.linspace(0, 1, n); S, Cy = np.empty(len(X)), np.empty(len(X)); lx = np.log(s.x3); r = s.rho(s.x3, c); dm = 4 * np.pi * s.x3 ** 3 * r; m = np.log(np.r_[0, np.cumsum(.5 * (dm[1:] + dm[:-1]) * np.diff(lx))] + 2 * np.pi * s.x3[0] ** 2)
        for k, a in enumerate(X):
            v = u * np.arccosh(max(2e5 / a, 10)); x = a * np.cosh(v); p = s.rho(x, c); S[k] = 2 * np.trapz(p * x, v); Cy[k] = np.exp(np.interp(np.log(a), lx, m)) + np.trapz(4 * np.pi * x ** 2 * p * (1 - np.tanh(v)) * a * np.sinh(v), v)
        return S, Cy
    def ic(s, cv): i = np.interp(np.log(cv), np.log(s.cv), np.arange(16.)); a = np.minimum(i.astype(int), 14); return a, i - a
    def m3(s, x, cv):
        """mass inside x over mass inside the virial radius"""
        a, f = s.ic(cv); L = np.array(s.lm3); lx = np.clip((np.log(x) - np.log(s.x3[0])) / np.log(s.x3[1] / s.x3[0]), 0, 5998.999); k = lx.astype(int); g = lx - k; t = lambda b: L[b, k] * (1 - g) + L[b, k + 1] * g - np.log(s.mcv[b]); return np.exp((1 - f) * t(a) + f * t(a + 1))
    def light(s, M, rs, cv, y=None, R=RP):
        """excess surface density (Msun/pc^2) at R of halos of virial mass M, scale rs (kpc), y kpc off the axis (None: centred)"""
        a, f = s.ic(cv); n = np.arange(len(M))[:, None]; q = np.clip(np.log(R[None] / rs[:, None] / s.X[0]) / np.log(s.X[1] / s.X[0]), 0, 598.999); k = q.astype(int); g = q - k; o = 0.
        if y is not None: p = np.clip(np.log(np.maximum(y / rs, 1e-9) / s.Y[0]) / np.log(s.Y[1] / s.Y[0]), 0, 438.999); j = p.astype(int)[:, None]; h = (p[:, None] - j)
        for b, w in ((a, 1 - f), (a + 1, f)):
            b_ = b[:, None]; w = (w / s.mcv[b])[:, None]
            if y is None: o = o + w * ((1 - g) * s.own[b_, k] + g * s.own[b_, k + 1])
            else: o = o + w * ((1 - h) * ((1 - g) * s.off[b_, j, k] + g * s.off[b_, j, k + 1]) + h * ((1 - g) * s.off[b_, j + 1, k] + g * s.off[b_, j + 1, k + 1]))
        return o * (M / rs ** 2)[:, None] / 1e6
_H = {}
def halo(edge=True):
    import pickle
    if edge not in _H:
        p = os.path.join(CACHE, f"halo_{edge}.pkl")
        if not os.path.exists(p): h = Halo(edge); pickle.dump(h.__dict__, open(p, "wb"))
        h = Halo.__new__(Halo); h.__dict__.update(pickle.load(open(p, "rb"))); _H[edge] = h
    return _H[edge]
def fit(H, r, M, r200):
    """r, M: [halo, overdensity] radii and masses (nan where not used) -> virial mass, scale radius, cv, rms of log10 mass; the scale runs over c200 = 1 to 40"""
    c2 = np.geomspace(1, 40, 160); cv = np.exp(np.interp(np.log(c2), np.log(H.c200), np.log(H.cv))); best = np.full(len(M), np.inf); A, C = np.zeros(len(M)), np.zeros(len(M)); lM = np.log(M)
    for c, v in zip(c2, cv):
        L = np.log(H.m3(r / (r200 / c)[:, None], np.full(1, v))); d = lM - L; m = np.nanmean(d, 1); e = np.nanmean((d - m[:, None]) ** 2, 1); k = e < best; best[k] = e[k]; A[k] = np.exp(m[k]); C[k] = c
    return A, r200 / C, np.exp(np.interp(np.log(C), np.log(H.c200), np.log(H.cv))), np.sqrt(best) / np.log(10)
# ---------------------------------------------------------------- Simba
class Box: pass
def simba():
    """positions in comoving Mpc/h, masses and lengths with H0 70, star masses as they come"""
    p = os.path.join(CACHE, "simba.npz"); q = .68 / .7
    if not os.path.exists(p):
        import h5py
        f = h5py.File(SIMBA, "r"); g, h = f["galaxy_data"], f["halo_data"]; V = "dicts/virial_quantities."; a = float(f["simulation_attributes"].attrs["scale_factor"])
        np.savez(p, gx=g["minpotpos"][:] * .68e-3, gv=g["vel"][:], ms=g["dicts/masses.stellar"][:], cen=g["central"][:], par=g["parent_halo_index"][:], sfr=g["sfr"][:], hx=h["minpotpos"][:] * .68e-3, tot=h["dicts/masses.total"][:] * q, half=h["dicts/radii.total_half_mass"][:] * a * q, M=np.stack([h[V + f"m{d}c"][:] for d in (200, 500, 2500)], 1) * q, r=np.stack([h[V + f"r{d}c"][:] for d in (200, 500, 2500)], 1) * a * q)
    b = Box(); D = np.load(p); [setattr(b, k, D[k]) for k in D.files]; b.L = 100.; b.a = .8389059983807089; b.vh = 100 * 1.0991531410780315 * b.a; b.kp = 1e3 * b.a / .7; b.E2 = 1.0991531410780315 ** 2; b.sfr = b.sfr
    b.lm = np.log10(b.ms); b.c0 = np.full(len(b.tot), -1); k = np.flatnonzero(b.cen); b.c0[b.par[k]] = k; return b
def dress(b, H, use=(0, 1, 2), star=None):
    """the fit of every halo above 1e10 -> M (dark and gas, virial), rs, cv; arrays over all halos"""
    n = len(b.tot); ms = np.zeros(n); h = b.c0 >= 0; ms[h] = b.ms[b.c0[h]]; good = (b.M[:, 0] > 3e9) & (b.M[:, 1] > 0) & (b.M[:, 2] > 0); k = np.flatnonzero(good); M = np.maximum(b.M[k] - ms[k, None], .1 * b.M[k]); r = b.r[k].copy(); u = np.full(3, np.nan); u[list(use)] = 1; A, rs, cv, e = fit(H, r, M * u, r[:, 0]); o = [np.full(n, np.nan) for _ in range(4)]
    for x, y in zip(o, (A, rs, cv, e)): x[k] = y
    bad = np.flatnonzero(~good & (b.tot > 1e10)); lt = np.log10(b.tot[k]); s = np.argsort(lt); G = np.arange(9.8, 15, .2); md = lambda y: np.interp(np.log10(b.tot[bad]), G, [np.median(y[np.argsort(np.abs(lt - x))[:200]]) for x in G])
    if len(bad): o[0][bad] = b.tot[bad] * md(A / b.tot[k]); o[2][bad] = md(cv); o[1][bad] = (3 * o[0][bad] / (4 * np.pi * DV * RHOC * b.E2)) ** (1 / 3) / o[2][bad]
    b.good = good; return o
def rvir(b, M): return (3 * M / (4 * np.pi * DV * RHOC * b.E2)) ** (1 / 3)
def lone(b, lm, i, ax, ms, iso=.15):
    """lone galaxies of class i seen along ax; lm: star masses on the sky's scale; ms: measured redshift or not"""
    o = [k for k in range(3) if k != ax]; T = np.flatnonzero(lm > EDGE[i] - iso - 1e-6); X = (b.gx[T][:, o] % b.L) % b.L; s = b.gx[T, ax] + b.gv[T, ax] / b.vh; P = cKDTree(X, boxsize=b.L).query_pairs(1000. / b.kp, output_type="ndarray"); P = np.r_[P, P[:, ::-1]]; dv = s[P[:, 1]] - s[P[:, 0]]; dv -= b.L * np.round(dv / b.L); P = P[np.abs(dv) * b.vh < 1500]
    d = X[P[:, 1]] - X[P[:, 0]]; d -= b.L * np.round(d / b.L); d = np.hypot(*d.T) * b.kp; l, m = lm[T], ms[T]; dl = l[P[:, 1]] - l[P[:, 0]]; n = m[P[:, 1]]; hit = (n & (dl > -iso)) | (~n & (dl > 0) & (d < 300)); bad = np.zeros(len(T), bool); bad[P[hit, 0]] = True; return T[(l >= EDGE[i]) & (l < EDGE[i + 1]) & m & ~bad]
def signal(b, H, D, k, lmh, ax, sub=.3, near=True, mmin=1e10, reach=3500., depth=20.):
    """dark halo of its own; stars; everything else, for galaxies k; D = (M, rs, cv) of the halos; lmh: log star mass used for the stars"""
    M, rs, cv = D[:3]; o = [x for x in range(3) if x != ax]; hp = b.par[k]; cen = b.c0[hp] == k; R = np.zeros((3, len(k), len(RP))); R[1] = 10 ** lmh[:, None] / (np.pi * RP ** 2) / 1e6; j = np.flatnonzero(cen); R[0, j] = H.light(M[hp[j]], rs[hp[j]], cv[hp[j]]); s = np.flatnonzero(~cen); msub = np.zeros(len(k))
    if len(s):
        if sub > 0: msub[s] = sub * np.interp(b.lm[k[s]], *b.typ); c = np.full(len(s), 9.); R[0, s] = H.light(msub[s], rvir(b, msub[s]) / c, c)
        d = b.hx[hp[s]][:, o] - b.gx[k[s]][:, o]; d -= b.L * np.round(d / b.L); R[2, s] += H.light(np.maximum(M[hp[s]] - msub[s], .1 * M[hp[s]]), rs[hp[s]], cv[hp[s]], np.hypot(*d.T) * b.kp)
    if near:
        N = np.flatnonzero(np.nan_to_num(b.M[:, 0]) > mmin); N = N[np.isfinite(M[N])]; T = cKDTree((b.hx[N][:, o] % b.L) % b.L, boxsize=b.L); Q = T.query_ball_point((b.gx[k][:, o] % b.L) % b.L, reach / b.kp); I = np.repeat(np.arange(len(k)), [len(q) for q in Q]); J = N[np.concatenate([np.array(q, int) for q in Q])]; dz = b.hx[J, ax] - b.gx[k[I], ax]; dz -= b.L * np.round(dz / b.L); u = (np.abs(dz) < depth) & (J != hp[I]); I, J = I[u], J[u]
        for a in range(0, len(I), 100000):
            i_, j_ = I[a:a + 100000], J[a:a + 100000]; d = b.hx[j_][:, o] - b.gx[k[i_]][:, o]; d -= b.L * np.round(d / b.L); np.add.at(R[2], i_, H.light(M[j_], rs[j_], cv[j_], np.hypot(*d.T) * b.kp))
    return ringmean(R)
# ---------------------------------------------------------------- the sky
_z = np.linspace(0, 1.5, 6001); _i = 1 / np.sqrt(.3 * (1 + _z) ** 3 + .7); _d = np.r_[0, np.cumsum(.5 * (_i[1:] + _i[:-1]) * np.diff(_z))] * CL / 70
def dist(z): return np.interp(z, _z, _d)
def sky():
    """histograms of star mass of lone DESI galaxies per class (bins of 0.05), and counts per volume for reading N"""
    p = os.path.join(CACHE, "sky.npz")
    if os.path.exists(p): return dict(np.load(p))
    from astropy.io import fits
    F = fits.open(DESI, memmap=True)[1].data; c = {k: np.asarray(F[k]).astype(float) for k in ("RA", "DEC", "Z", "LOGMSTAR", "QUIESCENT", "Z_ASSIGNED_FLAG", "APP_MAG_R")}; ra, de = np.radians(c["RA"]), np.radians(c["DEC"]); U = np.c_[np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)]; z, l, r = c["Z"], c["LOGMSTAR"], c["APP_MAG_R"]; me = np.isin(c["Z_ASSIGNED_FLAG"], (0, -1)); out = {}; tu = cKDTree(U[~me]); ru = r[~me]
    for i in range(3):
        v = (z > ZR[i][0]) & (z < ZR[i][1]); V = (dist(ZR[i][1]) ** 3 - dist(ZR[i][0]) ** 3) * 4 * np.pi / 3 * AREA / 41252.96; t = np.arange(EDGE[i] - .3, 12.01, .05); out[f"t{i}"] = t; out[f"n{i}"] = np.array([np.sqrt((v & (l > x)).sum() * (v & me & (l > x)).sum() / MEAS) for x in t]) / V
        T = np.flatnonzero(me & (l > EDGE[i] - .15) & (z > ZR[i][0] - .02) & (z < ZR[i][1] + .02)); h = np.flatnonzero(me & v & (l >= EDGE[i]) & (l < EDGE[i + 1])); h = np.sort(np.random.default_rng(11 + i).permutation(h)[:40000]); DA = dist(z[h]) / (1 + z[h]); ok = np.ones(len(h), bool); tr = cKDTree(U[T])
        for a in range(0, len(h), 4000):
            hs = h[a:a + 4000]; da = DA[a:a + 4000]
            for q, (k, w, u) in enumerate(zip(hs, tr.query_ball_point(U[hs], 1 / da), tu.query_ball_point(U[hs], .3 / da))):
                n = T[np.array(w, int)]; n = n[(n != k) & (np.abs(z[n] - z[k]) * CL / (1 + z[k]) < 1500)]; ok[a + q] = not (np.any(l[n] > l[k] - .15) or (len(u) and ru[np.array(u, int)].min() < r[k]))
        k = h[ok]; w = (1 - dist(z[k]) / dist(.7)) ** 2; b = np.minimum(((l[k] - EDGE[i]) / .05 + 1e-6).astype(int), 9); out[f"h{i}"] = np.bincount(b, w, 10); out[f"share{i}"] = ok.mean(); out[f"mean{i}"] = np.average(l[k], weights=w); out[f"nl{i}"] = len(k); q_ = c["QUIESCENT"][k] == 1
        for nm, s in (("r", q_), ("b", ~q_)): out[f"h{nm}{i}"] = np.bincount(b[s], w[s], 10)
    np.savez(p, **out); return out
def match(b, S, i, vol):
    """star masses of the box on DESI's scale by number per volume (reading N)"""
    a = np.sort(b.lm)[::-1]; n = S[f"n{i}"] * vol; t = S[f"t{i}"]; e = np.interp(n, np.arange(1, len(a) + 1), a); k = n >= 1; e, t = e[k], t[k]; q = np.argsort(e); return np.where(b.lm < e.min(), -9., np.where(b.lm > e.max(), t.max() + b.lm - e.max(), np.interp(b.lm, e[q], t[q])))
def weights(l, m, h, i):
    """per galaxy: draws m, weighted so that bins of 0.05 in l carry the sky's histogram h; an empty bin's weight goes to the nearest filled one"""
    b = np.clip(((l - EDGE[i]) / .05 + 1e-6).astype(int), 0, 9); n = np.bincount(b, m, 10); f = np.flatnonzero(n > 0); g = np.zeros(10)
    for q in range(10 if i == 2 else 6): g[f[np.abs(f - q).argmin()]] += h[q]
    return m * (g / np.maximum(n, 1e-9))[b]
# ---------------------------------------------------------------- the data of WFI7
def data(skies=("kids", "new"), row="all", col="all"):
    Y, W, A, E = [], [], [], []
    for s in skies:
        J = json.load(open(os.path.join(W7, f"wfi7_{s}_real.json"))); g = [J["rings"][f"{i}{col}"] for i in range(3)]; Y.append([q["Y"] for q in g]); W.append(np.array([q["e"] for q in g]) ** -2.); A.append(np.array(J[row]["a"])[:, 0]); E.append(np.array(J[row]["a"])[:, 1] ** -2.)
    Y, W, A, E = map(np.array, (Y, W, A, E)); return (Y * W).sum(0) / W.sum(0), W.sum(0) ** -.5, (A * E).sum(0) / E.sum(0), E.sum(0) ** -.5
def amp(Y, e, T, rg): w = e[rg] ** -2.; return (Y[rg] * T[..., rg] * w).sum(-1) / (T[..., rg] ** 2 * w).sum(-1)
def word(a, C):
    from scipy.stats import chi2
    d = a - 1; x = float(d @ np.linalg.solve(C, d)); p = float(chi2.sf(x, 3)); f = a.mean(); e = float(np.sqrt(C.sum()) / 3); w = "SIMBA BENDS TOO MUCH" if p < .01 and f + 3 * e < 1 else "SIMBA BENDS TOO LITTLE" if p < .01 and f - 3 * e > 1 else "SIMBA HOLDS IN LIGHT" if p > .05 and abs(f - 1) <= 2 * e else "CANNOT TELL"; return w, f, e, x, p
