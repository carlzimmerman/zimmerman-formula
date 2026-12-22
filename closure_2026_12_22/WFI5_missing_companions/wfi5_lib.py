"""WFI5 library: companions by ring round isolated hosts, on the sky and in two simulations, in one distance scale (H0 70, matter 0.3).
Own code; WFI2's library was read, not imported. Information only; kappa = 1/2, 5.41 and L* are FITTED; footings never pooled.
WFI5_CAT = path of the repaired DESI group catalogue (WFI2 wfi2_a5_build.py, copy ML); WFI5_CACHE = a folder for large files."""
import os, sys, pickle, tempfile
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
sys.dont_write_bytecode = True
import warnings; warnings.filterwarnings("ignore", message=".*encountered in matmul")
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); EXT = os.path.join(REPO, "_external_data"); CACHE = os.environ.get("WFI5_CACHE", tempfile.gettempdir())
C = 299792.458; MEAS = .804; AREA = 2720.; HS = .678; ASC = .842842; CONV = .678 / .70
SM = ("near", "far", "deep"); ZR = dict(near=(.02, .09), far=(.09, .15), deep=(.15, .20)); LC = dict(near=9.5, far=10.0, deep=10.3)
MB = np.array([10.6, 10.9, 11.2, 11.7]); BB = np.array([10.6, 10.75, 10.9, 11.05, 11.2, 11.35, 11.5, 11.7])
ED = np.array([30, 60, 100, 150, 250, 500.]); AR = np.diff(ED ** 2); RG = (700., 1000.); ARG = RG[1] ** 2 - RG[0] ** 2
SE = np.array([0, 5, 10, 20, 30, 40, 50, 60, 75, 90, 110, 140, 180, 240, 320, 400.]); ME = np.array([0, 17.5, 18.5, 99.])
_z = np.linspace(0, .6, 6001); _E = 1 / np.sqrt(.3 * (1 + _z) ** 3 + .7); _c = np.r_[0, np.cumsum((_E[1:] + _E[:-1]) / 2) * (_z[1] - _z[0])] * C / 70.


def DC(z): return np.interp(z, _z, _c)                                # Mpc


def unit(ra, de):
    a, b = np.radians(ra), np.radians(de)
    return np.c_[np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)]


def cached(name, f):
    p = os.path.join(CACHE, name + ".pkl")
    if not os.path.exists(p):
        x = f()
        with open(p + ".part", "wb") as o: pickle.dump(x, o, 4)
        os.replace(p + ".part", p)
    with open(p, "rb") as o: return pickle.load(o)


def flat(nb, i0):
    n = np.array([len(x) for x in nb])
    return np.repeat(np.arange(i0, i0 + len(n)), n), np.concatenate([np.asarray(x, int) for x in nb]) if n.sum() else np.zeros(0, int)


# ------------------------------------------------------------------ the sky
def world():
    from astropy.io import fits
    d = fits.open(os.environ["WFI5_CAT"], memmap=True)[1].data
    g = lambda k: np.asarray(d[k]).astype(float)
    fl = np.asarray(d["Z_ASSIGNED_FLAG"]).astype(int); X = unit(g("RA"), g("DEC"))
    W = dict(ra=g("RA"), de=g("DEC"), z=g("Z"), lm=g("LOGMSTAR"), q=g("QUIESCENT") > 0, fl=fl, ms=(fl == 0) | (fl == -1), mag=g("APP_MAG_R"), gr=g("G_R"), X=X)
    W["crowd"] = cKDTree(X).query_ball_point(X, 2 * np.sin(np.radians(100 / 3600) / 2), return_length=True, workers=3) - 1
    return W


CG = np.array([0, 2, 4, 6, 8, 10, 13, 16, 1000])


def ptable(W, n=300000, seed=1):
    """share of targets with a redshift. own: by a galaxy's own crowding (others within 100 arcsec) and brightness. g: factor on it by separation from a measured centre and crowding,
    from all measured centres below 60 arcsec and n of them beyond. p2: by separation and crowding only (WFI2's way)"""
    X, ms = W["X"], W["ms"]; T = cKDTree(X); allc = np.flatnonzero(ms); kc = np.digitize(W["crowd"], CG) - 1; km = np.digitize(W["mag"], ME) - 1; sh = (len(SE) - 1, len(CG) - 1); N = np.zeros((3,) + sh)
    f = np.minimum(W["crowd"], 20) * 3 + km; den = np.bincount(f, minlength=63); ow = np.maximum(np.bincount(f, ms, 63) / np.maximum(den, 1), .03); mine = ow[f]
    for cen, lo, hi in ((allc, 0., 60.), (np.random.default_rng(seed).choice(allc, min(n, len(allc)), False), 60., SE[-1])):
        for a in range(0, len(cen), 20000):
            i, j = flat(T.query_ball_point(X[cen[a:a + 20000]], 2 * np.sin(np.radians(hi / 3600) / 2), workers=3), a); k = cen[i] != j; i, j = cen[i[k]], j[k]
            s = np.degrees(2 * np.arcsin(np.linalg.norm(X[i] - X[j], axis=1) / 2)) * 3600; k = (s >= lo) & (s < hi); j = j[k]; q = np.ravel_multi_index((np.digitize(s[k], SE) - 1, kc[j]), sh)
            for m, w in enumerate((None, ms[j], mine[j])): N[m] += np.bincount(q, w, N[0].size).reshape(sh)
    g1 = N[1].sum(1) / np.maximum(N[2].sum(1), 1e-9); q1 = N[1].sum(1) / np.maximum(N[0].sum(1), 1); big = N[0] > 100
    return dict(own=ow, g=np.where(big, N[1] / np.maximum(N[2], 1e-9), g1[:, None]), p2=np.maximum(np.where(big, N[1] / np.maximum(N[0], 1), q1[:, None]), .03), N=N)


def share(W, P, j, s, key="p"):
    a, c = np.clip(np.digitize(s, SE) - 1, 0, len(SE) - 2), np.digitize(W["crowd"][j], CG) - 1
    return P["p2"][a, c] if key == "p2" else np.clip(own(W, P, j) * P["g"][a, c], .03, 1.)


def own(W, P, i): return P["own"][np.minimum(W["crowd"][i], 20) * 3 + np.digitize(W["mag"][i], ME) - 1]


def mcut(W, s):
    """apparent brightness of a galaxy at the companions' star-mass limit, by redshift (quadratic through medians), never fainter than 19.45"""
    e = np.linspace(*ZR[s], 13); m = W["ms"] & (np.abs(W["lm"] - LC[s]) < .05); x, y = [], []
    for a, b in zip(e[:-1], e[1:]):
        k = m & (W["z"] >= a) & (W["z"] < b); x.append((a + b) / 2); y.append(np.median(W["mag"][k]) if k.sum() > 20 else np.nan)
    x, y = np.array(x), np.array(y); k = np.isfinite(y); c = np.polyfit(np.log(x[k]), y[k], 2)
    return lambda z: np.minimum(np.polyval(c, np.log(z)), 19.45)


def ringof(R):
    r = np.searchsorted(ED, R, "right") - 1; r = np.where((r < 0) | (r > 4), -1, r)
    return np.where((R >= RG[0]) & (R < RG[1]), 5, r)


def sky(W, P, s, zswap=None):
    """hosts of one sample and their pairs. zswap: seed; redshifts of hosts swapped among hosts of one class (positions kept)"""
    X, ms = W["X"], W["ms"]; z0, z1 = ZR[s]; h = np.flatnonzero(ms & (W["z"] >= z0) & (W["z"] < z1) & (W["lm"] >= MB[0]) & (W["lm"] < MB[-1])); zh = W["z"][h].copy()
    if zswap is not None:
        g = np.random.default_rng(zswap); k = np.digitize(W["lm"][h], MB)
        for c in np.unique(k): q = np.flatnonzero(k == c); zh[q] = zh[q[g.permutation(len(q))]]
    DA = DC(zh) / (1 + zh) * 1e3; mc = mcut(W, s)(zh); g = np.flatnonzero(ms & (W["z"] > z0 - .007) & (W["z"] < z1 + .007)); Tg, Ta = cKDTree(X[g]), cKDTree(X)
    n = len(h); near15, near0, bad = np.zeros((3, n), bool); T, NA, NM = np.zeros((3, n, 6)); L = []
    for a in range(0, n, 2500):
        hh = h[a:a + 2500]; rad = 2 * np.sin(1000 / DA[a:a + 2500] / 2)
        i, j = flat(Tg.query_ball_point(X[hh], rad, workers=3), a); j = g[j]; k = j != h[i]; i, j = i[k], j[k]
        dv = C * (W["z"][j] - zh[i]) / (1 + zh[i]); k = np.abs(dv) < 1500; i, j, dv = i[k], j[k], dv[k]
        th = 2 * np.arcsin(np.linalg.norm(X[h[i]] - X[j], axis=1) / 2); R = th * DA[i]; dm = W["lm"][j] - W["lm"][h[i]]
        near15[i[dm > -.15]] = True; near0[i[dm > 0]] = True; rg = ringof(R); w = 1 / share(W, P, j, np.degrees(th) * 3600)
        k = (rg >= 0) & (W["lm"][j] >= LC[s]); L.append((i[k], j[k], R[k], dv[k], w[k]))
        k = (rg >= 0) & (W["mag"][j] < mc[i]) & (W["mag"][j] > W["mag"][h[i]] + 1.); np.add.at(NM, (i[k], rg[k]), w[k])     # at least a magnitude fainter than the host: others shape the isolation (AMENDMENT_A1)
        i, j = flat(Ta.query_ball_point(X[hh], rad, workers=3), a); k = (W["mag"][j] < mc[i]) & (W["mag"][j] > W["mag"][h[i]] + 1.) & (j != h[i]); b = (~ms[j]) & (W["mag"][j] < W["mag"][h[i]])
        q = np.flatnonzero(k | b); i, j, b, k = i[q], j[q], b[q], k[q]; th = 2 * np.arcsin(np.linalg.norm(X[h[i]] - X[j], axis=1) / 2); R = th * DA[i]
        bad[i[b & (R < 300)]] = True; rg = ringof(R); k = k & (rg >= 0); i, j, rg, th = i[k], j[k], rg[k], th[k]
        np.add.at(NA, (i, rg), 1.); np.add.at(T, (i, rg), 1 - ms[j] / share(W, P, j, np.degrees(th) * 3600))
    I, J, R, dv, w = (np.concatenate(x) for x in zip(*L))
    return dict(h=h, z=zh, lm=W["lm"][h], red=W["q"][h], f0=W["fl"][h] == 0, wh=1 / own(W, P, h), iso=~near15 & ~bad, iso0=~near0 & ~bad, ok=~bad, I=I, R=R, dv=dv, w=w, lmj=W["lm"][J], f0j=W["fl"][J] == 0, J=J, T=T, NA=NA, NM=NM, w2=1 / share(W, P, J, np.degrees(R / DA[I]) * 3600, "p2"))


def counts(S, W=1500., f0=False, key="w"):
    """weighted companions per host in the five rings and the far ring; key w2: weights that do not know brightness (WFI2's way)"""
    k = np.abs(S["dv"]) < W
    if f0: k = k & S["f0j"]
    return np.bincount(S["I"][k] * 6 + ringof(S["R"][k]), S[key][k], len(S["h"]) * 6).reshape(-1, 6)


def net(K): return K[..., :5] - K[..., 5:] * AR / ARG


# ------------------------------------------------------------------ simulations: same measure, three lines of sight
DT = np.dtype([('id', 'i8'), ('descid', 'i8'), ('upid', 'i8'), ('flags', 'i4'), ('updist', 'f4'), ('pos', 'f4', 6), ('vmp', 'f4'), ('lvmp', 'f4'), ('mp', 'f4'), ('m', 'f4'), ('v', 'f4'), ('r', 'f4'), ('rank1', 'f4'), ('rank2', 'f4'), ('ra', 'f4'), ('rarank', 'f4'), ('A_UV', 'f4'), ('sm', 'f4'), ('icl', 'f4'), ('sfr', 'f4'), ('obs_sm', 'f4'), ('obs_sfr', 'f4'), ('obs_uv', 'f4'), ('empty', 'f4')])


def pairs(pos, vel, box, H, host, conv):
    """pos in kpc (box kpc), H in km/s per kpc; R and r3 in the observer's kpc (times conv)"""
    out = []; rm = 1000. / conv
    for ax in range(3):
        o = [i for i in range(3) if i != ax]; XY = np.minimum(pos[:, o] % box, box * (1 - 1e-9)); T = cKDTree(XY, boxsize=box); L = []
        for a in range(0, len(host), 10000):
            i, j = flat(T.query_ball_point(XY[host[a:a + 10000]], rm, workers=3), a); k = host[i] != j; i, j = i[k], j[k]
            d = pos[j] - pos[host[i]]; d -= box * np.round(d / box); dv = vel[j, ax] - vel[host[i], ax] + H * d[:, ax]; dv -= H * box * np.round(dv / (H * box))
            k = np.abs(dv) < 1500; i, j, d, dv = i[k], j[k], d[k], dv[k]; R = np.hypot(d[:, o[0]], d[:, o[1]]) * conv
            L.append((i.astype('i4'), j.astype('i4'), R.astype('f4'), dv.astype('f4'), (np.sqrt((d ** 2).sum(1)) * conv).astype('f4')))
        I, J, R, dv, r3 = (np.concatenate(x) for x in zip(*L)); out.append(dict(I=I, J=J, R=R, dv=dv, r3=r3))
    return out


def um(conv=CONV):
    d = np.memmap(os.path.join(EXT, "universemachine_dr1_bolshoip", "sfr_catalog_0.842842.bin"), DT, "r"); g = []
    for i in range(0, len(d), 2000000):
        x = d[i:i + 2000000]; g.append(np.array(x[(x['obs_sm'] > 10 ** 8.85) & ((x['flags'] & 16) == 0)]))
    g = np.concatenate(g); lm = np.log10(g['obs_sm'].astype(float)); f = 1e3 * ASC / HS; H = 100 * np.sqrt(.307 / ASC ** 3 + .693) * HS / 1e3
    pos, vel = g['pos'][:, :3].astype(float) * f, g['pos'][:, 3:].astype(float); host = np.flatnonzero(lm > 9.75); cen = g['upid'] == -1
    return dict(lm=lm, host=host, P=pairs(pos, vel, 250 * f, H, host, conv), V=(250 / HS * conv) ** 3, ss=np.log10(np.maximum(g['obs_sfr'], 1e-6)).astype(float) - lm, cen=cen, orph=(g['flags'] & 8) > 0,
                strip=np.log10(np.maximum(g['m'], 1.) / np.maximum(g['mp'], 1.)).astype(float), Mv=(np.where(cen, g['m'], g['mp']) / HS).astype(float), Rv=(g['r'] * ASC / HS * conv).astype(float), up=g['upid'], id=g['id'],
                cell=(np.floor(pos / (250 * f) * 3).astype(int) % 3 * [9, 3, 1]).sum(1), true=np.log10(np.maximum(g['sm'], 1.)).astype(float))


def simba(conv=.68 / .70):
    import h5py
    h = h5py.File(os.path.join(EXT, "simba_m100n1024_s50_caesar", "m100n1024_140.hdf5"), "r"); g = h["galaxy_data"]; at = h["simulation_attributes"].attrs; a = float(at["scale_factor"])
    lm = np.log10(g["dicts/masses.stellar"][:]); p = g["parent_halo_index"][:]; box = 147058.82352941 * a; H = 68 * float(at["E_z"]) / 1e3; pos = g["pos"][:] * a; host = np.flatnonzero(lm > 9.75); q = h["halo_data"]["dicts/virial_quantities.m200c"][:][p]; r = h["halo_data"]["dicts/virial_quantities.r200c"][:][p]
    gr = g["dicts/absmag.sdss_g"][:] - g["dicts/absmag.sdss_r"][:]
    return dict(lm=lm, host=host, P=pairs(pos, g["vel"][:], box, H, host, conv), V=(147.05882 * conv) ** 3, ss=np.log10(np.maximum(g["sfr"][:], 1e-5)) - lm - 1e-3 * gr, cen=g["central"][:].astype(bool), orph=np.zeros(len(lm), bool), strip=np.zeros(len(lm)),
                Mv=np.maximum(q, 1e9), Rv=np.maximum(r, 1.) * conv, cell=(np.floor(pos / box * 3).astype(int) % 3 * [9, 3, 1]).sum(1))


def number(W, s, area):
    """galaxies per Mpc^3 (H0 70) above star mass t"""
    z0, z1 = ZR[s]; V = (DC(z1) ** 3 - DC(z0) ** 3) * area / 41252.96 * 4 * np.pi / 3; m = (W["z"] >= z0) & (W["z"] < z1); t = np.arange(LC[s] - .1, 12.01, .05)
    x = np.sort(W["lm"][m]); y = np.sort(W["lm"][m & W["ms"]]); f = lambda v: len(v) - np.searchsorted(v, t, "right")
    return t, np.sqrt(f(x) * f(y) / MEAS) / V


def remap(lm, V, tn):
    """simulated star masses on DESI's scale by equal number; outside the points one to one. Also gives the lowest simulated star mass used"""
    t, n = tn; a = np.sort(lm)[::-1]; k = n * V > 1; p = np.interp(n[k] * V, np.arange(1, len(a) + 1), a); q = t[k]; o = np.argsort(p, kind="stable"); p, q = p[o], q[o]
    return np.where(lm < p[0], q[0] + lm - p[0], np.where(lm > p[-1], q[-1] + lm - p[-1], np.interp(lm, p, q))), p[0]


def simsample(S, L, s, seed=0, margin=.15, isolate=True, veto=True, W=1500., drop=None):
    """L: star masses on DESI's scale. Per line of sight: hosts kept (galaxy number g), star mass, counts in the rings. Only galaxies marked measured are counted, times 1 / 0.804, as on the sky (AMENDMENT_A1)"""
    ms = np.random.default_rng([5, seed]).random(len(L)) < MEAS; host = S["host"]; lh = L[host]; use = (lh >= MB[0]) & (lh < MB[-1]); out = []
    for P in S["P"]:
        k = use[P["I"]]; I, J, R, dv = P["I"][k], P["J"][k], P["R"][k], P["dv"][k]; dm = L[J] - lh[I]; near = np.zeros(len(host), bool)
        if isolate: near[I[(dm > -margin) & ms[J]]] = True
        if veto: near[I[(dm > 0) & ~ms[J] & (R < 300)]] = True
        rg = ringof(R); q = (rg >= 0) & (L[J] >= LC[s]) & (np.abs(dv) < W) & ms[J]
        if drop is not None: q &= ~drop[J]
        K = np.bincount(I[q] * 6 + rg[q], minlength=len(host) * 6).reshape(-1, 6) / MEAS; u = np.flatnonzero(use & ~near); out.append(dict(u=u, g=host[u], lm=lh[u], K=K[u]))
    return out


def bluest(S, o, sh, link=None, seed=0):
    """blue = the highest star formation (link None) or the lightest haloes at equal star mass with that strength; the sky's blue share sh in each star-mass bin"""
    lm = o["lm"]; v = S["ss"][o["g"]].copy()
    if link is not None:
        c = S["cen"][o["g"]]; y = np.log10(S["Mv"][o["g"]]); r = y - np.polyval(np.polyfit(lm[c] - 11, y[c], 2), lm - 11); e = np.random.default_rng([6, seed]).standard_normal(len(lm))
        v = np.where(c, -link * r / r[c].std() + np.sqrt(1 - link ** 2) * e, np.where(v > -11, 9., -9.) + 1e-3 * e)
    b = np.zeros(len(lm), bool); ib = np.digitize(lm, BB) - 1
    for i in range(len(BB) - 1):
        k = np.flatnonzero(ib == i)
        if len(k): b[k[v[k] > np.quantile(v[k], 1 - sh[i])]] = True
    return b
