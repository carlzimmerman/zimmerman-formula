"""WFI1 library: one selection, one fit, for the DESI catalogue and for the simulated one. Reads no speed by itself.
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; "cold" means cold dark energy, never a particle."""
import os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
sys.dont_write_bytecode = True
import numpy as np
from scipy.special import erf
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.environ.get("WFI_REPO") or os.path.dirname(os.path.dirname(HERE))
G, C = 4.30091e-6, 299792.458                                   # kpc km2/s2/Msun
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; A0K = {k: v * 3.0857e19 / 1e6 for k, v in A0.items()}
SAMPLES = {"near": dict(z=(.02, .09), lc=9.5, lcm=9.8, mr=-18.0, lcr=9.6), "far": dict(z=(.09, .15), lc=10.0, lcm=10.25, mr=-19.2, lcr=10.2)}
BASE = dict(iso=.15, kmin=1, kmax=99, rk=500., rs=300., W=1500., mass=(10.7, 11.4), clean=False, by="mass", shift=0., pure=False, flag0=False, dlc=0., strength=None)
# ------------------------------------------------------------------ data
def data():
    from astropy.io import fits
    D = fits.open(os.path.join(REPO, "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data
    ra, de, z, lm, q, fl, M, gr, ap = (np.array(D[k]).astype(float) for k in ("RA", "DEC", "Z", "LOGMSTAR", "QUIESCENT", "Z_ASSIGNED_FLAG", "ABS_MAG_R", "G_R", "APP_MAG_R"))
    zz = np.linspace(0, .4, 4001); E = np.sqrt(.3 * (1 + zz) ** 3 + .7); DA = np.interp(z, zz, np.r_[0, np.cumsum(.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(zz))]) * C / 70 / (1 + z)
    u = np.c_[np.cos(np.radians(de)) * np.cos(np.radians(ra)), np.cos(np.radians(de)) * np.sin(np.radians(ra)), np.sin(np.radians(de))]
    ms = (fl == 0) | (fl == -1); H = np.flatnonzero(ms & (z > .02) & (z < .15) & (lm >= 10.6) & (lm < 11.5)); S = np.flatnonzero(ms & (z > .01) & (z < .17)); T = cKDTree(u[S]); I, J = [], []
    for a in range(0, len(H), 4000):
        nb = T.query_ball_point(u[H[a:a + 4000]], 1. / DA[H[a:a + 4000]], workers=4); n = np.array([len(x) for x in nb]); i = np.repeat(np.arange(a, a + len(n)), n); j = S[np.concatenate([np.array(x, int) for x in nb])]
        k = (j != H[i]) & (np.abs(C * (z[j] - z[H[i]]) / (1 + z[H[i]])) < 3000); I.append(i[k]); J.append(j[k])
    I, J = np.concatenate(I), np.concatenate(J); h = H[I]
    un = np.flatnonzero(~ms); TU = cKDTree(u[un]); miss = np.array([ap[un[x]].min() if len(x) else 99. for x in TU.query_ball_point(u[H], .3 / DA[H], workers=4)]) - ap[H]      # brightest unmeasured target within 300 kpc
    return dict(kind="data", lm=lm[H], blue=q[H] == 0, gr=gr[H], z=z[H], ok=miss > 0, I=I, R=np.sqrt(((u[J] - u[h]) ** 2).sum(1)) * DA[h] * 1e3, dv=C * (z[J] - z[h]) / (1 + z[h]), lmj=lm[J], mrj=M[J], redj=q[J] == 1, jid=J, hid=H, f0=(fl[H] == 0), f0j=(fl[J] == 0))
# ------------------------------------------------------------------ simulation (UniverseMachine DR1, z = 0.1865)
def mock(seed=1, frac=.80):
    h, a, Om, BOX = .678, .842842, .307, 250.; VH = 100 * np.sqrt(Om / a ** 3 + 1 - Om) * a; kpc = 1e3 * a / h
    dt = np.dtype([('id', 'i8'), ('descid', 'i8'), ('upid', 'i8'), ('flags', 'i4'), ('updist', 'f4'), ('pos', 'f4', 6), ('vmp', 'f4'), ('lvmp', 'f4'), ('mp', 'f4'), ('m', 'f4'), ('v', 'f4'), ('r', 'f4'), ('rank1', 'f4'), ('rank2', 'f4'), ('ra', 'f4'), ('rarank', 'f4'), ('A_UV', 'f4'), ('sm', 'f4'), ('icl', 'f4'), ('sfr', 'f4'), ('obs_sm', 'f4'), ('obs_sfr', 'f4'), ('obs_uv', 'f4'), ('empty', 'f4')])
    d = np.memmap(os.path.join(REPO, "_external_data", "universemachine_dr1_bolshoip", "sfr_catalog_0.842842.bin"), dt, "r"); g = []
    for i in range(0, len(d), 2000000): x = d[i:i + 2000000]; g.append(np.array(x[(x['obs_sm'] > 10 ** 9.2) & ((x['flags'] & 16) == 0)]))
    g = np.concatenate(g); lm = np.log10(g['obs_sm']); ss = np.log10(np.maximum(g['obs_sfr'], 1e-6)) - lm; P, V = g['pos'][:, :3], g['pos'][:, 3:]; rng = np.random.default_rng(seed); ms = rng.random(len(lm)) < frac; out = []
    for ax in range(3):
        o = [0, 1, 2]; o.remove(ax); X = P[:, o] % BOX; s = (P[:, ax] + V[:, ax] / VH) % BOX; rp = 1000. / kpc; sc = rp / (3000. / VH); L = BOX * sc; Q = np.c_[np.minimum(X, BOX * (1 - 1e-6)), np.minimum(s * sc, L * (1 - 1e-6))]
        H = np.flatnonzero(ms & (lm >= 10.6) & (lm < 11.5)); S = np.flatnonzero(ms); T = cKDTree(Q[S], boxsize=[BOX, BOX, L]); I, J = [], []
        for i0 in range(0, len(H), 4000):
            nb = T.query_ball_point(Q[H[i0:i0 + 4000]], rp * 1.4143, workers=4); n = np.array([len(x) for x in nb]); I.append(np.repeat(np.arange(i0, i0 + len(n)), n)); J.append(S[np.concatenate([np.array(x, int) for x in nb])])
        I, J = np.concatenate(I), np.concatenate(J); hh = H[I]; dx = X[J] - X[hh]; dx -= BOX * np.round(dx / BOX); R = np.sqrt((dx ** 2).sum(1)) * kpc; dl = s[J] - s[hh]; dl -= BOX * np.round(dl / BOX); k = (J != hh) & (R < 1000) & (np.abs(dl * VH) < 3000); I, J, R, dv = I[k], J[k], R[k], dl[k] * VH; hh = H[I]
        dz = P[J, ax] - P[hh, ax]; dz -= BOX * np.round(dz / BOX); r3 = np.sqrt((dz * kpc) ** 2 + R ** 2); same = (g['upid'][hh] == -1) & (g['upid'][J] == g['id'][hh]) & (r3 < 1.3 * g['r'][hh] * a / h)
        out.append(dict(kind="mock", lm=lm[H], blue=None, ss=ss[H], z=np.full(len(H), .12), ok=np.ones(len(H), bool), I=I, R=R, dv=dv, lmj=lm[J], mrj=None, redj=ss[J] < -11., r3=r3, vr=V[J, ax] - V[hh, ax], dzh=dz * VH, same=same, Mv=g['m'][H] / h, Rv=g['r'][H] * a / h, Vm=g['v'][H], cen=g['upid'][H] == -1, jid=J, hid=H))
    return out
# ------------------------------------------------------------------ selection, the same for both
def select(T, smp, o, share=None, colour=None):
    """hosts and pairs. share: shares of blue and of red hosts wanted in the simulation (the rest dropped); colour: another colour label for its hosts"""
    s = SAMPLES[smp]; I, n = T["I"], len(T["lm"]); w = np.abs(T["dv"]) < o["W"]; lm = T["lm"]; lmh = lm if T["kind"] == "mock" or not o["shift"] else lm + o["shift"] * T["blue"]
    dl = T["lmj"] - lm[I]; near = np.zeros(n, bool); near[I[(np.abs(T["dv"]) < 1500) & (dl > -o["iso"])]] = True; ok = ~near & T["ok"] & (lmh >= o["mass"][0]) & (lmh < o["mass"][1])
    if T["kind"] == "data": ok &= (T["z"] > s["z"][0]) & (T["z"] < s["z"][1])
    if o["flag0"] and T["kind"] == "data": ok &= T["f0"]
    if T["kind"] == "data": c = T["blue"] & (T["gr"] < .80) if o["pure"] else T["blue"]; mid = (T["blue"] & ~c) | (~T["blue"] & (T["gr"] < .85)) if o["pure"] else np.zeros(n, bool)
    else: v = T["ss"] if colour is None else colour; c = v > np.quantile(v[ok], 1 - share[0]); mid = ~c & (v > np.quantile(v[ok], share[1])) if share[0] + share[1] < 1 else np.zeros(n, bool)
    lim = (T["lmj"] > (s["lc"] if T["kind"] == "data" else s["lcm"] + o["dlc"])) if o["by"] == "mass" else ((T["mrj"] < s["mr"]) if T["kind"] == "data" else T["lmj"] > s["lcr"] + o["dlc"])
    if o["flag0"] and T["kind"] == "data": lim &= T["f0j"]
    k = w & lim & (T["R"] > 30) & (T["R"] < o["rk"]); K = np.bincount(I[k], minlength=n); ok &= ~mid
    if o["clean"]: r = np.bincount(I[k & T["redj"] & (dl > -.7)], minlength=n); ok &= ~(c & (r > 0))
    big = ok & (K >= o["kmin"]) & (K <= o["kmax"]); q = np.flatnonzero(k & big[I] & (T["R"] < o["rs"])); return dict(ok=ok, big=big, blue=c, K=K, q=q, lm=lmh)
KC = np.array([0, 1, 2, 3, 4, 6, 9, 9999]); NK, NM = len(KC) - 1, 10
def cells(S): return np.clip(np.searchsorted(KC, S["K"], "right") - 1, 0, NK - 1) * NM + np.clip(((S["lm"] - 10.8) / .1 + 1e-9).astype(int), 0, NM - 1)
def target(S): return np.bincount(cells(S)[S["big"] & S["blue"]], minlength=NK * NM).astype(float)
def hostw(S, t):
    """weights that give either colour the wanted mix t of company and star mass"""
    ce = cells(S); w = np.zeros(len(ce))
    for c in (True, False):
        m = S["big"] & (S["blue"] == c); n = np.bincount(ce[m], minlength=len(t)); w[m] = np.divide(t, n, out=np.zeros(len(t)), where=n > 0)[ce[m]]
    return w
def label(T, x, seed=7):
    """another colour for the simulated hosts: blue = light halo at fixed star mass, strength x; satellites keep their own"""
    lm = T["lm"].astype(float) - 11.; lM = np.log10(T["Mv"].astype(float)); c = T["cen"]; p = np.polyfit(lm[c], lM[c], 2); res = lM - np.polyval(p, lm); res /= res[c].std(); g = np.random.default_rng(seed).standard_normal(len(lm))
    return np.where(c, -x * res + np.sqrt(max(1 - x * x, 0)) * g, np.where(T["ss"] > -11, 9., -9.))
# ------------------------------------------------------------------ the fit: Gaussian on a flat floor
GS = np.exp(np.linspace(np.log(60), np.log(700), 41))
def fit(dv, w, W):
    e = np.r_[np.arange(0, 1000, 20.), np.arange(1000, W + 1, 100.)]; n = np.histogram(np.abs(dv), e, weights=w)[0]; k = n > 0; n = n[k]; u = np.diff(e)[k] / W
    def L(s):
        a = erf(e / s / np.sqrt(2)); g = (np.diff(a) / erf(W / s / np.sqrt(2)))[k]; lo, hi = 1e-4, 1 - 1e-4
        for _ in range(24):
            f = .5 * (lo + hi)
            if (n * (g - u) / (f * g + (1 - f) * u)).sum() > 0: lo = f
            else: hi = f
        return (n * np.log(f * g + (1 - f) * u)).sum(), f
    l = [L(s)[0] for s in GS]; j = int(np.clip(np.argmax(l), 1, len(GS) - 2)); a, b = np.log(GS[j - 1]), np.log(GS[j + 1])
    for _ in range(14):
        x, y = b - .618 * (b - a), a + .618 * (b - a)
        if L(np.exp(x))[0] > L(np.exp(y))[0]: b = y
        else: a = x
    s = float(np.exp(.5 * (a + b))); return s, L(s)[1]
def width(T, S, t, W, dv=None, mult=None):
    """fitted widths of blue and red at the mix t; mult = bootstrap multiplicity of hosts"""
    m = np.ones(len(S["lm"])) if mult is None else mult; S2 = S if mult is None else dict(S); dv = T["dv"] if dv is None else dv; r = []; q = S["q"]; ce = cells(S)
    for c in (True, False):
        b = S["big"] & (S["blue"] == c); n = np.bincount(ce[b], m[b], minlength=len(t)); w = np.where(b, np.divide(t, n, out=np.zeros(len(t)), where=n > 0)[ce] * m, 0.); r.append(fit(dv[q], w[T["I"][q]], W))
    return r[0][0], r[1][0], r[0][1], r[1][1]
def bootm(S, rng):
    b = np.flatnonzero(S["big"]); return np.bincount(b[rng.integers(0, len(b), len(b))], minlength=len(S["big"])).astype(float)
# ------------------------------------------------------------------ worlds for the simulation
def nfw(r, Mv, Rv, Vm):
    c = np.exp(np.linspace(np.log(2.3), np.log(60), 300)); f = .465 * np.sqrt(c / (np.log(1 + c) - c / (1 + c))); cc = np.interp(np.clip(Vm / np.sqrt(G * Mv / Rv), 1.0001, 2.5), f, c); m = lambda y: np.log(1 + y) - y / (1 + y); return Mv * m(np.minimum(r / Rv, 3.) * cc) / m(cc)
def lawmass(r, Mb, a): gn = G * Mb / r ** 2; return (gn / 2 + np.sqrt(gn * gn / 4 + gn * a)) * r * r / G
def world(T, S, name, foot="canonical", N=1.15):
    """line-of-sight speeds in another world: relative speed of companions bound to a true centre scaled by sqrt(M_new / M_sim) at their own 3-D radius.
    KIND: blue hosts on the law; LAW: both colours on the law; MAX: both on the stronger of law and simulated halo. Baryons: N host star masses plus the companions' stars inside r."""
    if name == "IN": return T["dv"]
    q = S["q"]; I = T["I"][q]; r = np.maximum(T["r3"][q], 30.); n = len(T["lm"]); ms = 10. ** T["lm"]; cs = np.bincount(T["I"][T["same"]], 10. ** T["lmj"][T["same"]], minlength=n)
    Mh = nfw(r, T["Mv"][I], T["Rv"][I], T["Vm"][I]) + ms[I]; Ml = lawmass(r, N * ms[I] + cs[I] * np.minimum(r / T["Rv"][I], 1.), A0K[foot]); f = np.sqrt((np.maximum(Ml, Mh) if name == "MAX" else Ml) / Mh)
    use = T["same"][q] & (S["blue"][I] if name == "KIND" else True); dv = T["dv"].copy(); dv[q] = np.where(use, T["dzh"][q] + T["vr"][q] * f, dv[q]); return dv
def mockwidths(MK, SS, t, W, name="IN", foot="canonical", N=1.15, mult=None):
    """all three lines of sight joined into one fit"""
    D, Wb, Wr = [], [], []
    ns = sum(np.bincount(cells(S)[S["big"] & S["blue"]], None if mult is None else mult[i][S["big"] & S["blue"]], minlength=len(t)) for i, S in enumerate(SS)); nr = sum(np.bincount(cells(S)[S["big"] & ~S["blue"]], None if mult is None else mult[i][S["big"] & ~S["blue"]], minlength=len(t)) for i, S in enumerate(SS))
    for i, (T, S) in enumerate(zip(MK, SS)):
        m = 1. if mult is None else mult[i]; ce = cells(S); w = np.where(S["blue"], np.divide(t, ns, out=np.zeros(len(t)), where=ns > 0)[ce], np.divide(t, nr, out=np.zeros(len(t)), where=nr > 0)[ce]) * m; q = S["q"]; h = T["I"][q]; D.append(world(T, S, name, foot, N)[q]); Wb.append(w[h] * S["blue"][h]); Wr.append(w[h] * ~S["blue"][h])
    D, Wb, Wr = map(np.concatenate, (D, Wb, Wr)); b, fb = fit(D, Wb, W); r, fr = fit(D, Wr, W); return b, r, fb, fr
