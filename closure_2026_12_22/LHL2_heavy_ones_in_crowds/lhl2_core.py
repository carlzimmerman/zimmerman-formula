"""LHL2: heavy companions of the heaviest galaxy in a crowd: how fast near it, how fast far from it? In UniverseMachine with its lost galaxies moved at t, in Simba (gas and stars, no recipe), and in DESI.
Not lone pairs: every crowd has at least three heavy galaxies besides its heaviest one, so no pair of the clock scores is used.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, json; sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); REPO = os.path.dirname(UP); EXT = os.path.join(REPO, "_external_data"); ST = EXT + "/lhl2"; os.makedirs(ST, exist_ok=True)
sys.path[:0] = [UP + "/LHL1_lost_halos_in_the_pairs", UP + "/RBS1_red_blue_satellite_speeds"]; _a = sys.argv; sys.argv = ["x"]; import lhl1_simba as S, rbs1_lib as R1; sys.argv = _a
import numpy as np
from scipy.spatial import cKDTree
LO, DM, RP, WV, WF = 10.6, .5, 1000., 1500., 2000.; NB = np.array([2, 3, 5, 9, 1000]); RG4 = ((50., 100.), (100., 200.), (200., 350.), (400., 800.)); C = 299792.458
TG = np.arange(-1., 3.01, .5); TF = np.linspace(-1, 3, 801); ED = np.arange(0, 2000.1, 20.); MID = .5 * (ED[1:] + ED[:-1]); LAM = np.linspace(-.3, .3, 49)
UM = dict(BOX=250., HZ=S.HZ, K2=S.K2)
def um():
    """galaxies of the pairs' sky (log star mass above 9.95) with: lost or not, host in the table, true distance from it, the recipe's factor"""
    p = ST + "/um.npz"
    if not os.path.exists(p):
        z = np.load(EXT + "/ktp1/sc/simbase.npz"); g0 = {k: z[k] for k in z.files}; DT = np.dtype([('id', 'i8'), ('descid', 'i8'), ('upid', 'i8'), ('flags', 'i4'), ('updist', 'f4'), ('pos', 'f4', 6), ('vmp', 'f4'), ('lvmp', 'f4'), ('mp', 'f4'), ('m', 'f4'), ('v', 'f4'), ('r', 'f4'), ('rank1', 'f4'), ('rank2', 'f4'), ('ra', 'f4'), ('rarank', 'f4'), ('A_UV', 'f4'), ('sm', 'f4'), ('icl', 'f4'), ('sfr', 'f4'), ('obs_sm', 'f4'), ('obs_sfr', 'f4'), ('obs_uv', 'f4'), ('empty', 'f4')])
        d = np.memmap(EXT + "/universemachine_dr1_bolshoip/sfr_catalog_0.842842.bin", DT, "r"); g = []
        for i in range(0, len(d), 2000000): x = d[i:i + 2000000]; g.append(np.array(x[(x["obs_sm"] > 10 ** 9.5) & ((x["flags"] & 16) == 0)]))
        g = np.concatenate(g); q, j = cKDTree(g["pos"][:, :3]).query(g0["P"], k=1); assert q.max() < 1e-6; g = g[j]; so = np.argsort(g["id"]); w = np.clip(np.searchsorted(g["id"][so], g["upid"]), 0, len(so) - 1); h = np.where((g["upid"] != -1) & (g["id"][so[w]] == g["upid"]), so[w], -1); orp = (g["flags"] & 8) > 0; i = np.flatnonzero(h >= 0); D = g0["P"][i].astype(float) - g0["P"][h[i]]; D -= 250. * np.round(D / 250.); r = np.sqrt((D ** 2).sum(1)) * S.K2; f = np.zeros(len(h)); dd = np.full(len(h), 9e9); dd[i] = r; f[i] = S.fac(dict(lM=np.log10(g0["M"][h[i]].astype(float)), xv=r / g0["Rv"][h[i]])); rel = np.zeros((len(h), 3)); rel[i] = g0["V"][i].astype(float) - g0["V"][h[i]] + S.HZ * S.K2 * D
        np.savez(p + ".tmp.npz", P=g0["P"].astype(float), V=g0["V"].astype(float), lm=g0["lm"].astype(float), orp=orp, host=h, d=dd, f=f, rel=rel); os.replace(p + ".tmp.npz", p)
    z = np.load(p); return {k: z[k] for k in z.files}
def simba():
    """Simba's galaxies, star masses put on the same scale by equal number per volume"""
    import h5py; f = h5py.File(EXT + "/simba_m100n1024_s50_caesar/m100n1024_140.hdf5", "r"); g, at = f["galaxy_data"], f["simulation_attributes"].attrs; a, bx = float(at["scale_factor"]), float(at["boxsize"]); H = 68 * float(at["E_z"]) / 1e3; ms = g["dicts/masses.stellar"][:]; al = np.load(EXT + "/lhl1/um_cen.npz")["all_"]; o = np.argsort(-ms); lm = np.zeros(len(ms)); lm[o] = np.interp(np.arange(1, len(ms) + 1) * (S.UBOX / S.UH) ** 3 / (bx / 1e3) ** 3, np.arange(1, len(al) + 1), al, right=0.); k = lm > 9.95; return dict(P=g["pos"][:][k] / 1e3 * .68, V=g["vel"][:][k].astype(float), lm=lm[k], orp=np.zeros(k.sum(), bool)), dict(BOX=bx / 1e3 * .68, HZ=H, K2=1e3 * a / .68)
def crowds(I, J, R, dv, lm, n, cap=12.):
    """from a table of measured neighbours of candidate hosts (all above LO, within RP and WV): the heaviest galaxies with NB[0] or more others; their companions within DM. Returns indices into the table and each one's crowd"""
    near = np.abs(dv) < WV; top = np.full(n, -9.); np.maximum.at(top, I[near], lm[J[near]]); N = np.bincount(I[near], minlength=n); ok = (top < lm) & (N >= NB[0]) & (lm < cap); k = ok[I] & (lm[J] >= lm[I] - DM) & (np.abs(dv) < WF); return np.flatnonzero(k), N
def desi(z=(.02, .20), own=False, lo=LO, near=True):
    """DESI's BGS group catalogue: the same rules on the sky. near False: counts only, speeds replaced by nothing"""
    c = R1.catalogue(); from astropy.io import fits; fl = np.array(fits.open(EXT + "/desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits", memmap=True)[1].data["Z_ASSIGNED_FLAG"]).astype(int); k = c["meas"] & (c["z"] > z[0] - .008) & (c["z"] < z[1] + .008) & (c["lm"] >= lo)
    if own: k &= fl == 0
    g = np.flatnonzero(k); u, zz, lm, DA = c["u"][g], c["z"][g], c["lm"][g], c["DA"][g]; T = cKDTree(u); nb = T.query_ball_point(u, RP / 1e3 / DA); n = np.array([len(x) for x in nb]); I = np.repeat(np.arange(len(g)), n); J = np.concatenate([np.array(x, int) for x in nb]); R = np.sqrt(((u[J] - u[I]) ** 2).sum(1)) * DA[I] * 1e3; dv = C * (zz[J] - zz[I]) / (1 + zz[I]); q = (I != J) & (np.abs(dv) < WF) & (R < RP); I, J, R, dv = I[q], J[q], R[q], dv[q]; q, N = crowds(I, J, R, dv, lm, len(g)); q = q[(zz[I[q]] > z[0]) & (zz[I[q]] < z[1])]; T = dict(R=R[q], dv=dv[q], N=N[I[q]], h=I[q], z=zz[I[q]], u=u[I[q]], lmh=lm[I[q]]); T["rm"] = patches(T["u"]); return T
def measured_share():
    """share of catalogue galaxies with a redshift of their own, in the four rings round the hosts of DESI's crowds"""
    c = R1.catalogue(); T = desi(); h, i = np.unique(T["h"], return_index=True); u, z = T["u"][i], T["z"][i]; zz = np.linspace(0, .3, 3001); DA = np.interp(z, zz, np.r_[0, np.cumsum(.5 * (1 / np.sqrt(.3 * (1 + zz[1:]) ** 3 + .7) + 1 / np.sqrt(.3 * (1 + zz[:-1]) ** 3 + .7)) * np.diff(zz))]) * C / 70 / (1 + z); K = cKDTree(c["u"]); nb = K.query_ball_point(u, RG4[-1][1] / 1e3 / DA); n = np.array([len(x) for x in nb]); I = np.repeat(np.arange(len(u)), n); J = np.concatenate([np.array(x, int) for x in nb]); R = np.sqrt(((c["u"][J] - u[I]) ** 2).sum(1)) * DA[I] * 1e3; return np.array([c["meas"][J[(R >= a) & (R < b)]].mean() for a, b in RG4])
def patches(u, n=40):
    """n patches of the sky with equal numbers of pairs, by halving in turn along right ascension and sine of declination"""
    ra, sd = np.arctan2(u[:, 1], u[:, 0]) % (2 * np.pi), u[:, 2]; ra = (ra - 5.) % (2 * np.pi); o = np.argsort(ra); lab = np.empty(len(u), int)
    for i, s in enumerate(np.array_split(o, n // 4)):
        for j, w in enumerate(np.array_split(s[np.argsort(sd[s])], 4)): lab[w] = 4 * i + j
    return lab
def hist(T, n=0):
    """numbers of companions by ring, crowd class and speed (20 km/s); n: also by room or patch"""
    r = np.full(len(T["R"]), -1)
    for i, (a, b) in enumerate(RG4): r[(T["R"] >= a) & (T["R"] < b)] = i
    c = np.searchsorted(NB, T["N"], "right") - 1; v = np.minimum((np.abs(T["dv"]) / 20.).astype(int), 99); k = (r >= 0) & (c >= 0) & (c < 4); f = ((T["rm"][k] if n else 0) * 4 + r[k]) * 400 + c[k] * 100 + v[k]; return np.bincount(f, minlength=max(n, 1) * 1600).reshape((n, 4, 4, 100) if n else (4, 4, 100)).astype(float)
def directions(n=96, seed=7): e = np.random.default_rng(seed).normal(size=(n, 3)); return e / np.linalg.norm(e, axis=1)[:, None]
def close_pairs(g, B, n=96, far=36.):
    """for n lines of sight: all pairs of galaxies above LO within RP across the line; the box repeats itself, so any direction will do. Direction, i, j, R (kpc), distance along the line (kpc)"""
    s0 = np.flatnonzero(g["lm"] >= LO); X = g["P"][s0] % B["BOX"]; T = cKDTree(X, boxsize=B["BOX"]); U = directions(n).astype(np.float32); rp = RP / B["K2"]; o = []
    for a in range(0, len(s0), 1500):
        nb = T.query_ball_point(X[a:a + 1500], min(far, .49 * B["BOX"])); m = np.array([len(x) for x in nb]); I = np.repeat(np.arange(a, a + len(nb)), m); J = np.concatenate([np.array(x, np.int64) for x in nb]); k = J != I; I, J = I[k], J[k]; D = X[J] - X[I]; D -= B["BOX"] * np.round(D / B["BOX"]); D = D.astype(np.float32); r2 = (D ** 2).sum(1)
        for b in range(0, n, 16): pl = D @ U[b:b + 16].T; k, d = np.nonzero(r2[:, None] - pl ** 2 < rp * rp); o.append(np.c_[d + b, I[k], J[k], np.sqrt(np.maximum(r2[k] - pl[k, d] ** 2, 0)) * B["K2"], pl[k, d] * B["K2"]])
    o = np.concatenate(o); return s0, [o[o[:, 0] == d] for d in range(n)]
def rooms(P, BOX): return np.minimum((P % BOX / BOX * 3).astype(int), 2) @ np.array([1, 3, 9])
def bank(q="main", n=96, meas=.804, S_=None, wrong=False):
    """histograms for every t of TG by direction and room of the host: t x direction x room x ring x class x speed. S_: another simulation (then t = 0 only); wrong: the same number of other satellites is moved in place of the lost ones (sabotage)"""
    p = ST + "/bank2_%s_%d%s.npy" % (q, n, "_WRONG" if wrong else "")
    if S_ is None and os.path.exists(p): return np.load(p)
    g, B = (um(), UM) if S_ is None else S_; s0, CP = close_pairs(g, B, n); U = directions(n); rm = rooms(g["P"][s0], B["BOX"]); lm = g["lm"][s0]; TT = TG if S_ is None else [0.]; o = np.zeros((len(TT), n, 27, 4, 4, 100), np.float32); orp = g["orp"][s0]; fr = (g["orp"] & (g["host"] >= 0))[s0] if S_ is None else np.zeros(len(s0), bool)
    if wrong: h = np.flatnonzero(g["host"][s0] >= 0); m = int(fr.sum()); fr = np.zeros(len(s0), bool); fr[np.random.default_rng(11).choice(h, m, replace=False)] = True
    for d in range(n):
        rng = np.random.default_rng(100 + d); keep = rng.random(len(s0)) < meas
        if S_ is None: keep &= ~orp | (rng.random(len(s0)) < S.QS[q](g["d"][s0]))
        c = CP[d]; I, J = c[:, 1].astype(int), c[:, 2].astype(int); k = keep[I] & keep[J]; I, J, R, pl = I[k], J[k], c[k, 3], c[k, 4]; er = rng.normal(0, 15 / 2 ** .5, len(s0)); v0 = g["V"][s0] @ U[d] + er; v1 = np.where(fr, g["f"][s0] * (g["rel"][s0] @ U[d]), 0.) if S_ is None else 0. * v0
        for i, t in enumerate(TT):
            v = v0 + t * v1; dv = v[J] - v[I] + B["HZ"] * pl; h = np.abs(dv) < WF; k, N = crowds(I[h], J[h], R[h], dv[h], lm, len(s0)); a = I[h][k]; o[i, d] = hist(dict(R=R[h][k], dv=dv[h][k], N=N[a], rm=rm[a]), 27)
    if S_ is None: np.save(p + ".tmp.npy", o); os.replace(p + ".tmp.npy", p)
    return o
PHI = (0., .05, .1, .2, .3); DV = 20.
def smooth(H, it=2000):
    """two bell curves and a flat share for every histogram, by likelihood: (share 1, width 1, share 2, width 2, flat share). H: ... x speed"""
    n = H.sum(-1, keepdims=True) + 1e-9; h = H / n; v2 = MID ** 2; rms = np.sqrt((h[..., :60] * v2[:60]).sum(-1) / (h[..., :60].sum(-1) + 1e-9)); a1, a2, b = [np.full(rms.shape, x) for x in (.5, .35, .15)]; s1, s2 = .6 * rms + 5, 1.3 * rms + 10; g = lambda s: 2 * DV / (math.sqrt(2 * math.pi) * s[..., None]) * np.exp(-.5 * v2 / s[..., None] ** 2)
    for _ in range(it):
        p1, p2, p3 = a1[..., None] * g(s1), a2[..., None] * g(s2), np.broadcast_to(b[..., None] / len(MID), h.shape); t = p1 + p2 + p3 + 1e-30; w1, w2, w3 = h * p1 / t, h * p2 / t, h * p3 / t; a1, a2, b = w1.sum(-1), w2.sum(-1), w3.sum(-1); s1, s2 = np.sqrt((w1 * v2).sum(-1) / (a1 + 1e-9)) + 1., np.sqrt((w2 * v2).sum(-1) / (a2 + 1e-9)) + 1.
    return np.stack([a1, s1, a2, s2, b], -1)
def prob(F, lam=0., shape=(0., 0., 0., 0.), phi=0.):
    """probability of each speed bin; widths times exp(lam + shape of the ring); phi: a further flat share. F: ... x ring x class x 5"""
    e = np.exp(lam + np.array(shape))[:, None]; g = lambda s: 2 * DV / (math.sqrt(2 * math.pi) * s[..., None]) * np.exp(-.5 * MID ** 2 / s[..., None] ** 2); q = F[..., 0, None] * g(F[..., 1] * e) + F[..., 2, None] * g(F[..., 3] * e) + F[..., 4, None] / len(MID); q = q / q.sum(-1, keepdims=True); return (1 - phi) * q + phi / len(MID)
def table(F, shape=(0., 0., 0., 0.), extra=False, vmax=2000.):
    """ln p for: further flat share, common factor, t, ring, class, speed"""
    n = int(vmax / DV); o = np.array([[prob(F, l, shape, f)[..., :n] for l in LAM] for f in (PHI if extra else (0.,))], np.float32); return np.log(o / o.sum(-1, keepdims=True))
def lnL(D, Tb, use=(1, 1, 1, 1), cls=(1, 1, 1, 1)):
    """ln L of every t; each crowd class has its own best common factor. D: ring x class x speed"""
    n = Tb.shape[-1]; L = np.einsum("rcv,fltrcv->fltrc", D[..., :n], Tb, optimize=True).max(0); L = (L * np.array(use, float)[:, None]).sum(2); return (L.max(0) * np.array(cls, float)).sum(-1)
I0, I1 = 2, (4, 5)                                                                        # places in TG of t = 0, and of 1 and 1.5
def stat(D, Tb, **k): L = lnL(D, Tb, **k); return 2 * (np.mean(L[list(I1)]) - L[I0])
def curve(N, H, Tb, **k):
    """the statistic expected for every t, with the sky's own numbers N (ring x class) and the box's mean histograms H (t x ring x class x speed)"""
    n = Tb.shape[-1]; q = H[..., :n] / np.maximum(H[..., :n].sum(-1, keepdims=True), 1e-9); return np.array([stat(N[..., None] * q[i], Tb, **k) for i in range(len(TG))])
def read(D, H, Tb, **k):
    """t of a sky: where the expected statistic equals the measured one"""
    from scipy.interpolate import PchipInterpolator; n = Tb.shape[-1]; x = stat(D, Tb, **k); y = curve(D[..., :n].sum(-1), H, Tb, **k); g = PchipInterpolator(TG, y)(TF); j = int(np.argmax(g)); return float(TF[int(np.argmin(np.abs(g[:j + 1] - x)))]), float(x), y
def bent(H, shape):
    """the box's mean histograms with the bell parts' widths changed by exp(shape) in each ring"""
    F = smooth(H); return np.maximum(H + H.sum(-1, keepdims=True) * (prob(F, 0., shape) - prob(F)), 0.)
def templates(H, fixed=(3,), **k):
    """smooth descriptions; rings in fixed get one description for all t: they only set the common factor"""
    F = smooth(H)
    for r in fixed: F[:, r] = smooth(H.sum(0))[r]
    return table(F, **k)
