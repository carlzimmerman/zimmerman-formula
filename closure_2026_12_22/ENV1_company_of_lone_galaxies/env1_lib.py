"""ENV1 library: company of lone galaxies, counted the same way on the sky, in the box, and in a sky made from the box. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from env1_prep import *
import warnings; warnings.filterwarnings("ignore", message=".*encountered in matmul")                                                   # this machine's linear algebra raises false flags; results are checked to be finite
RE = np.array([.3, .5, .7, 1., 1.5, 2., 3., 4., 5.]); NR = len(RE) - 1; LBIN = np.array([10., 10.5, 11., 11.5]); HALF = np.log10(.5); W1, W2 = 1000., 2000.; IN_, OUT_ = np.arange(0, 3), np.arange(3, 6)
Z = np.load(os.path.join(CA, "prep.npz")) if os.path.exists(os.path.join(CA, "prep.npz")) else None
if "MUTATE" in sys.argv[1:]: HB, LB = 1., 250.                                                                                              # control 5: the box's Mpc/h read as Mpc
_RT = {}
def rof(lm, z, rng):
    """r magnitude of a real measured galaxy of like star mass and redshift (one of the eight nearest)"""
    if not _RT: q = np.flatnonzero(Z["ms"] & (Z["z"] > .01) & (Z["z"] < .5) & (Z["lm"] > 7.5)); _RT.update(t=cKDTree(np.c_[Z["lm"][q] / .1, np.log(Z["z"][q]) / .05]), r=Z["r"][q])
    return _RT["r"][_RT["t"].query(np.c_[lm / .1, np.log(z) / .05], k=8)[1][np.arange(len(lm)), rng.integers(0, 8, len(lm))]]
DAf = lambda z: chi(z) / (1 + z)
WTAB = lambda f: (lambda m: Z["W" + f][1][np.clip(np.searchsorted(Z["W" + f][0], m, "right") - 1, 0, None)] / 1e12)                        # mean halo mass by star mass, 1e12 suns
def hrand(i, j, s=0):
    x = (i.astype(np.uint64) * np.uint64(0x9E3779B97F4A7C15)) ^ (j.astype(np.uint64) * np.uint64(0xC2B2AE3D27D4EB4F) + np.uint64(s * 7919 + 1))
    for k, m in ((30, 0xBF58476D1CE4E5B9), (27, 0x94D049BB133111EB)): x = (x ^ (x >> np.uint64(k))) * np.uint64(m)
    return (x ^ (x >> np.uint64(31))).astype(float) / 2. ** 64
def flat(l, base): n = np.array([len(x) for x in l]); return np.repeat(base, n), np.concatenate([np.asarray(x, int) for x in l]) if n.sum() else np.zeros(0, int)
# ---- sky
def skypairs(uL, zL, uN, zN, Rmax, W, step=4000):
    """chunks (i, j, R, dv): all neighbours within Rmax (physical Mpc across, at the lens) and W km/s"""
    sh = np.floor(np.log(zL) / .05).astype(int); lz = C * np.log1p(zN)
    for s in np.unique(sh):
        a = np.flatnonzero(sh == s); za, zb = zL[a].min(), zL[a].max(); D = DAf(za); k = np.flatnonzero((zN > za - 1.3 * W / C) & (zN < zb + 1.3 * W / C)); f = Rmax / W
        T = cKDTree(np.c_[uN[k] * D, lz[k] * f]); Q = np.c_[uL[a] * D, C * np.log1p(zL[a]) * f]
        for o in range(0, len(a), step):
            i, j = flat(T.query_ball_point(Q[o:o + step], Rmax * 1.43), a[o:o + step]); j = k[j]; R = np.sqrt(((uL[i] - uN[j]) ** 2).sum(1)) * DAf(zL[i]); dv = C * (zN[j] - zL[i]) / (1 + zL[i]); q = (R < Rmax) & (np.abs(dv) < W) & (R > 0); yield i[q], j[q], R[q], dv[q]
def skycat(d, f):
    """d: dict ra de z lm ms; f: floor name. candidates and neighbours"""
    lo, z0, z1 = FLOORS[f]; u = unit(d["ra"], d["de"]); c = d["ms"] & inmask(Z["mask"], d["ra"], d["de"]) & (d["z"] > z0) & (d["z"] < z1) & (d["lm"] >= LBIN[0]) & (d["lm"] < LBIN[-1]); c &= (d["lm"] >= lo) | (d["z"] < FLOORS["10.0"][2])
    return u, np.flatnonzero(c)
def lone(d, u, L, clause=.8):
    """Li et al.'s rule (measured galaxies veto) and LIP1's completeness clause"""
    n = np.zeros(len(L)); m = np.zeros(len(L)); bad = np.zeros(len(L), bool); ms, lm = d["ms"], d["lm"]
    for i, j, R, dv in skypairs(u[L], d["z"][L], u, d["z"], 1., W1): n += np.bincount(i, minlength=len(L)); m += np.bincount(i, ms[j], len(L)); bad[i[ms[j] & (lm[j] > lm[L[i]] + HALF)]] = True
    return ~bad & ((n == 0) | (m >= clause * np.maximum(n, 1))), dict(veto=bad.mean(), clause=(~bad & (n > 0) & (m < clause * n)).mean())
def tally(uL, zL, lmL, pat, npat, uN, zN, lmN, f, W=W1, allow=True, wL=None, wN=None):
    """sums [weight: halo mass, plain][bin][patch][ring]; allow: drop neighbours the lone rule forbids; wL, wN: weights of lenses and neighbours"""
    b = np.clip(np.searchsorted(LBIN, lmL, "right") - 1, 0, 2); S = np.zeros((2, 3 * npat * NR)); w = WTAB(f)(lmN)
    for i, j, R, dv in skypairs(uL, zL, uN, zN, RE[-1], W):
        q = R >= RE[0]
        if allow: q &= ~((R < 1) & (np.abs(dv) < W1) & (lmN[j] > lmL[i] + HALF))
        i, j, R = i[q], j[q], R[q]; g = (1. if wL is None else wL[i]) * (np.ones(len(i)) if wN is None else wN[j])
        k = (b[i] * npat + pat[i]) * NR + np.searchsorted(RE, R, "right") - 1; S[0] += np.bincount(k, w[j] * g, S.shape[1]); S[1] += np.bincount(k, g, S.shape[1])
    return S.reshape(2, 3, npat, NR), np.array([np.bincount(pat[b == x], None if wL is None else wL[b == x], npat) for x in range(3)]).astype(float)
def full(zL, lmL, lmN, nvol, f, W, allow, com=None):
    """what a full, even ring would hold per lens, [weight][bin][ring]: number per comoving Mpc^3 (list lmN stands for the volume nvol) times the ring's volume"""
    o = np.argsort(lmN); s = lmN[o]; cw = np.r_[0, np.cumsum(WTAB(f)(s))] / nvol; cn = np.arange(len(s) + 1) / nvol; b = np.clip(np.searchsorted(LBIN, lmL, "right") - 1, 0, 2); k = np.searchsorted(s, lmL + HALF, "right"); out = np.zeros((2, 3, NR)); A = np.pi * (RE[1:] ** 2 - RE[:-1] ** 2); h = Hz(zL)
    for r in range(NR):
        for t, c in enumerate((cw, cn)):
            v = A[r] * (1 + zL) ** 3 / h * 2; x = v * (W * c[-1] if not (allow and r < 3) else (W - W1) * c[-1] + W1 * c[k]); out[t, :, r] = [x[b == y].mean() if (b == y).any() else 0 for y in range(3)]
    return out
class Sky:
    """one count on the sky (or on a made sky): per-patch sums of lenses and random places"""
    def __init__(s, d, f, rule=True, W=W1, allow=True, weights=None, sub=None, region=None, nb=None, L=None, nr=6, seed=1, clause=.8, lenses=None):
        lo, z0, z1 = FLOORS[f]; u, c = skycat(d, f); s.info = {}; s.cand = c
        if L is None: L = c
        if rule and lenses is None: k, s.info = lone(d, u, L, clause); L = L[k]
        if lenses is not None: L = lenses
        s.L = L; s.kept = len(L) / max(len(c), 1)
        if sub is not None: L = L[sub[L]]
        n = d if nb is None else nb; un = u if nb is None else unit(nb["ra"], nb["de"]); m = np.flatnonzero(n["ms"] & (n["lm"] >= lo) & (n["z"] > z0 - .01) & (n["z"] < z1 + .01)); tr = cKDTree(Z["cen"]); rng = np.random.default_rng(seed); s.W, s.f, s.allow = W, f, allow; wn = None if weights is None else weights[m]
        zL, lL = d["z"][L], d["lm"][L]; s.DD, s.nD = tally(u[L], zL, lL, tr.query(u[L])[1], 80, un[m], n["z"][m], n["lm"][m], f, W, allow, None if weights is None else weights[L], wn)
        N = min(max(nr * len(L), 60000), 500000); R = randoms(Z["mask"], N if region is None else 3 * N, rng); R = R if region is None else R[region(R)]; uR = unit(R[:, 0], R[:, 1]); pk = rng.integers(0, len(L), len(R)) if weights is None else rng.choice(len(L), len(R), p=weights[L] / weights[L].sum()); zR, lR = zL[pk], lL[pk]; s.DR, s.nR = tally(uR, zR, lR, tr.query(uR)[1], 80, un[m], n["z"][m], n["lm"][m], f, W, allow, None, wn)
        q = n["ms"] & inmask(Z["mask"], n["ra"], n["de"]) & (n["z"] > z0) & (n["z"] < z1) & (n["lm"] >= lo); V = float(Z["AR"]) / 41252.96 * 4 * np.pi / 3 * (chi(z1) ** 3 - chi(z0) ** 3); s.X = full(zL, lL, n["lm"][q], V * (1 if weights is None else 1 / np.average(weights[q], weights=WTAB(f)(n["lm"][q]))), f, W, allow); s.n = np.bincount(np.searchsorted(LBIN, lL, "right") - 1, minlength=3).tolist()
    def E(s, m=None):
        m = np.ones(80) if m is None else m; D = np.einsum("wbpr,p->wbr", s.DD, m) / np.maximum(s.nD @ m, 1e-9)[None, :, None]; R = np.einsum("wbpr,p->wbr", s.DR, m) / np.maximum(s.nR @ m, 1e-9)[None, :, None]; return np.where(R > 0, D / np.maximum(R, 1e-30) - 1, 0) * s.X
    def draws(s, n=300, seed=11): r = np.random.default_rng(seed); return np.array([s.E(np.bincount(r.integers(0, 80, 80), minlength=80).astype(float)) for _ in range(n)])
# ---- box
ZT = dict([("10.0", np.array([.06, .085, .11, .13])), ("10.4", np.array([.06, .085, .11, .13, .155, .185])), ("9.6", np.array([.06, .08]))])
class Side:
    """the box seen along axis ax with star masses lm: which galaxies the catalogue would hold and which of them would have a redshift, were the box at redshift z"""
    def __init__(s, f, ax, F, sc=None, shift=0., vel=True, thin=True, seed=1, mpc=1.):
        G = np.load(UM)["G"].astype(float); s.G, s.f, s.ax, s.thin, s.seed, s.mpc = G, f, ax, thin, seed, mpc; s.lm = remap(G[:, 6], Z["SC" + f] if sc is None else sc) + shift; T = [i for i in range(3) if i != ax]; s.X = np.mod(G[:, T] / HB, LB) * (1 - 1e-7); s.xl = G[:, ax] / HB; s.v = G[:, 3 + ax] * (1. if vel else 0.); s.red = np.mod(s.xl + s.v * (1 + ZB) / Hz(ZB), LB)
        r = np.random.default_rng([seed, ax]); h1, h2 = r.random(len(G)), r.random(len(G)); im = np.clip(np.searchsorted(MB, s.lm, "right") - 1, 0, len(MB) - 2); s.zt = ZT[f]; s.cat, s.ms = [], []; bg = Z["bg"][r.integers(0, len(Z["bg"]), len(G))]
        for z in s.zt:
            c = h1 < F[im, np.clip(np.searchsorted(ZG, z, "right") - 1, 0, len(ZG) - 2)]; s.cat.append(c)
            if not thin: s.ms.append(c); continue
            k = np.flatnonzero(c); g = AN[-1] / 206264.8 * chi(z) * mpc; sc_ = g / 20.; t = cKDTree(np.c_[s.X[k], s.red[k] * sc_ * (1 - 1e-7)], boxsize=[LB, LB, LB * sc_]); p = t.query_pairs(g * 1.42, output_type="ndarray"); d = s.X[k[p[:, 0]]] - s.X[k[p[:, 1]]]; d -= LB * np.round(d / LB); R = np.sqrt((d ** 2).sum(1)) / (chi(z) * mpc) * 206264.8; dl = s.red[k[p[:, 0]]] - s.red[k[p[:, 1]]]; dl -= LB * np.round(dl / LB); q = (R < AN[-1]) & (np.abs(dl) < 20); p, R = p[q], np.searchsorted(AN, R[q], "right"); n = np.zeros(len(k) * 6)
            for e in (0, 1): n += np.bincount(p[:, e] * 6 + R, minlength=len(n))
            m = np.zeros(len(G), bool); m[k] = h2[k] < pmeas(n.reshape(-1, 6) + bg[k], Z["pb"], rof(s.lm[k], np.full(len(k), z), r)); s.ms.append(m)
class Box:
    """the count in the box. cz, cl: redshifts and star masses of the sky's candidates (each box lens takes the redshift of one of its mass); lent: how redshifts lent to unmeasured galaxies enter LIP1's clause (table from made skies), None: no clause"""
    def __init__(s, S, cz, cl, rule=True, W=W1, allow=True, zfix=None, lent=None, edge=True):
        f, lm, X, xl, v, ax, mpc = S.f, S.lm, S.X, S.xl, S.v, S.ax, S.mpc; lo = FLOORS[f][0]; rng = np.random.default_rng(1000 * S.seed + ax); s.f, s.W = f, W; L = np.flatnonzero((lm >= LBIN[0]) & (lm < LBIN[-1])); o = np.argsort(cl)
        j = np.clip(np.searchsorted(cl[o], lm[L]) + rng.integers(-200, 201, len(L)), 0, len(o) - 1); zL = cz[o[j]] if zfix is None else np.full(len(L), zfix); g_ = np.abs(zL[:, None] - S.zt[None]).argmin(1); MS, CT = np.array(S.ms), np.array(S.cat); q = MS[g_, L]; L, zL, g_ = L[q], zL[q], g_[q]
        def pairs(idx, sel, zi, Rm, W, off=False):
            """idx: lens galaxies; sel: neighbours; Rm physical at the lens's redshift"""
            g = Rm * 1.21 * mpc; dep = W * 1.2 / Hz(.2) * 1.06; sc_ = g / dep; P = np.c_[X, S.red * sc_ * (1 - 1e-7)]; t = cKDTree(P[sel], boxsize=[LB, LB, LB * sc_])
            for a in range(0, len(idx), 4000):
                i, j = flat(t.query_ball_point(P[idx[a:a + 4000]], g * 1.43), np.arange(a, min(a + 4000, len(idx)))); j = sel[j]; ii = idx[i]; q = j != ii; i, j, ii = i[q], j[q], ii[q]; d = X[j] - X[ii]; d -= LB * np.round(d / LB); R = np.sqrt((d ** 2).sum(1)) / (1 + zi[i]) / mpc; dx = xl[j] - xl[ii]; dx -= LB * np.round(dx / LB); dv = dx * Hz(zi[i]) / (1 + zi[i]) + v[j] - v[ii]; q = (R < Rm) & (np.abs(dv) < W); (yield i[q], j[q], R[q], dv[q], d[q]) if off else (yield i[q], j[q], R[q], dv[q])
        ok = np.ones(len(L), bool); s.info = {}; at = Z["R"][rng.integers(0, len(Z["R"]), len(L))]; inside = lambda at, z, d: inmask(Z["mask"], at[:, 0] + np.degrees(d[:, 0] / (chi(z) * mpc)) / np.cos(np.radians(at[:, 1])), at[:, 1] + np.degrees(d[:, 1] / (chi(z) * mpc)))     # each lens gets a place in the footprint; neighbours that would fall outside are not seen
        if rule:
            nm, nu, tr = np.zeros(len(L), int), np.zeros(len(L), int), []
            for i, j, R, dv, d in pairs(L, np.flatnonzero(CT.any(0)), zL, 1., W1, True):
                if edge: q = inside(at[i], zL[i], d); i, j, R, dv = i[q], j[q], R[q], dv[q]
                k, c = MS[g_[i], j], CT[g_[i], j]; ok[i[k & (lm[j] > lm[L[i]] + HALF)]] = False; nm += np.bincount(i, k, len(L)).astype(int)
                if lent is not None: q = c & ~k; tr.append(np.c_[i[q], np.clip(np.searchsorted(TE, R[q] / DAf(zL[i[q]]) * 206264.8, "right") - 1, 0, 9)])
            s.info["veto"] = 1 - ok.mean()
            if lent is not None: tr = np.concatenate(tr); nu += np.bincount(tr[:, 0], rng.random(len(tr)) < lent["q"][np.minimum(nm[tr[:, 0]], 8), tr[:, 1]], len(L)).astype(int); u = rng.random(len(L)); nu += (u[:, None] > lent["cum"][np.digitize(zL, lent["ze"]), np.searchsorted(LBIN, lm[L], "right") - 1, np.minimum(nm, 12)]).sum(1); k = (nm + nu > 0) & (nm < .8 * (nm + nu)); s.info["clause"] = (ok & k).mean(); ok &= ~k
        s.kept = ok.mean(); b = np.searchsorted(LBIN, lm[L], "right") - 1; cell = (np.minimum((np.mod(S.G[L, :3], 250.) / 250 * 3).astype(int), 2) * [9, 3, 1]).sum(1); wt = WTAB(f)(lm); T = np.zeros((2, 3 * 27 * NR)); Li, zl, b, cell, g_ = L[ok], zL[ok], b[ok], cell[ok], g_[ok]; s.sat = [1 - S.G[Li[b == y], 8].mean() for y in range(3)]
        at = at[ok]; s.cov = np.ones((3, NR))
        for i, j, R, dv, d in pairs(Li, np.flatnonzero(lm >= lo), zl, RE[-1], W, True):
            q = (R >= RE[0]) & MS[g_[i], j]
            if edge: q &= inside(at[i], zl[i], d)
            if allow: q &= ~((R < 1) & (np.abs(dv) < W1) & (lm[j] > lm[Li[i]] + HALF))
            i, j, R = i[q], j[q], R[q]; k = (b[i] * 27 + cell[i]) * NR + np.searchsorted(RE, R, "right") - 1; T[0] += np.bincount(k, wt[j], T.shape[1]); T[1] += np.bincount(k, minlength=T.shape[1])
        s.D = T.reshape(2, 3, 27, NR); s.n = np.array([np.bincount(cell[b == y], minlength=27) for y in range(3)]).astype(float); s.X = np.zeros((2, 3, NR)); s.L, s.zL = Li, zl
        for x in range(len(S.zt)):
            q = g_ == x
            if q.any(): s.X += full(zl[q], lm[Li[q]], lm[(lm >= lo) & MS[x]], LB ** 3, f, W, allow) * (np.array([(b[q] == y).sum() for y in range(3)]) / np.maximum(s.n.sum(1), 1))[None, :, None]
        if edge:                                                                                                                          # share of each ring inside the footprint round random places
            for r in range(NR):
                a2 = Z["R"][rng.integers(0, len(Z["R"]), len(Li))]; rr = np.sqrt(rng.uniform(RE[r] ** 2, RE[r + 1] ** 2, len(Li))) * (1 + zl) * mpc; ph = rng.uniform(0, 2 * np.pi, len(Li)); q = inside(a2, zl, np.c_[rr * np.cos(ph), rr * np.sin(ph)]); s.cov[:, r] = [q[b == y].mean() for y in range(3)]
def lentz(d, L):
    """from a made sky, for lenses the rule itself keeps: chance that a true neighbour without redshift is lent one near the lens's, by separation and number of measured neighbours (up to 8); and how many strangers are lent one near the lens's, by redshift, star mass and number of measured neighbours (up to 12)"""
    u = unit(d["ra"], d["de"]); L = L[lone(d, u, L, 0.)[0]]; z = d["z"]; zt = d["ztrue"]; un = ~d["ms"]; k = np.zeros((2, 9, 10)); it, nm = np.zeros(len(L), int), np.zeros(len(L), int)
    for i, j, R, dv in skypairs(u[L], z[L], u, z, 1., W1): q = un[j] & (np.abs(C * (zt[j] - z[L[i]]) / (1 + z[L[i]])) >= W1); it += np.bincount(i[q], minlength=len(L)); nm += np.bincount(i[~un[j]], minlength=len(L))
    for i, j, R, dv in skypairs(u[L], z[L], u, zt, 1., W1): q = un[j]; i, j, R = i[q], j[q], R[q]; t = (np.minimum(nm[i], 8), np.clip(np.searchsorted(TE, R / DAf(z[L[i]]) * 206264.8, "right") - 1, 0, 9)); np.add.at(k[0], t, 1.); np.add.at(k[1], t, (np.abs(C * (z[j] - z[L[i]]) / (1 + z[L[i]])) < W1).astype(float))
    ze = np.array([.07, .09, .11, .14, .17]); h = np.zeros((6, 3, 13, 12)); np.add.at(h, (np.digitize(z[L], ze), np.searchsorted(LBIN, d["lm"][L], "right") - 1, np.minimum(nm, 12), np.minimum(it, 11)), 1.); return dict(k=k, ze=ze, h=h)
def lentab(l):
    h = sum(x["h"] for x in l); h = h + 1e-3 * h.sum(0, keepdims=True) + 1e-6 * h.sum((0, 1), keepdims=True) + 1e-9; k = sum(x["k"] for x in l); return dict(q=(k[1] + 3 * k[1].sum(0) / np.maximum(k[0].sum(0), 1)) / (k[0] + 3), ze=l[0]["ze"], cum=(np.cumsum(h, 3) / h.sum(3)[..., None])[..., :-1])
def boxE(B, m=None):
    """joined over lines of sight"""
    m = np.ones(27) if m is None else m; n = sum(b.n @ m for b in B); D = sum(np.einsum("wbcr,c->wbr", b.D, m) for b in B) / np.maximum(n, 1e-9)[None, :, None]; X, R = (sum(b.X * c * (b.n @ m)[None, :, None] for b, c in ((b, b.cov[None] if k else 1.) for b in B)) / np.maximum(n, 1e-9)[None, :, None] for k in (0, 1)); return np.where(R > 0, D / np.maximum(R, 1e-30) - 1, 0) * X
def boxdraws(B, n=300, seed=12): r = np.random.default_rng(seed); return np.array([boxE(B, np.bincount(r.integers(0, 27, 27), minlength=27).astype(float)) for _ in range(n)])
def ratio(Es, Eb, Ds, Db, rings, w=0, bins=(0, 1, 2)):
    """A over a range of rings, joined over lens bins with inverse-variance weights -> A, error, per bin"""
    a, d, e = [], [], []
    for b in bins:
        x, y = Es[w, b, rings].sum(), Eb[w, b, rings].sum(); X, Y = Ds[:, w, b, rings].sum(1), Db[:, w, b, rings].sum(1)
        if y == 0 or x == 0 or abs(y) < 2 * Y.std(): a.append(np.nan); e.append(np.nan); continue
        q = X / Y; a.append(x / y); d.append(q); e.append(.5 * (np.percentile(q, 84.1) - np.percentile(q, 15.9)))
    a, e = np.array(a), np.array(e); k = np.isfinite(a)
    if not k.any(): return np.nan, np.nan, a, e
    W = 1 / e[k] ** 2; W /= W.sum(); q = np.array(d).T @ W; return float(a[k] @ W), float(.5 * (np.percentile(q, 84.1) - np.percentile(q, 15.9))), a, e
def word(A, e):
    if not np.isfinite(A): return "CANNOT TELL"
    if .8 <= A <= 1.25 and e <= .10: return "STANDS"
    if A < .8 and A < 1 - 2 * e: return "LESS COMPANY"
    if A > 1.25 and A > 1 + 2 * e: return "MORE COMPANY"
    return "CANNOT TELL"
# ---- a sky made from the box
def Fmock(): F = np.maximum(Z["F10.0"], 0).copy(); F[np.ix_(MB[:-1] > 10.39, ZG[1:] < .216)] = 1.; return F
def mocksky(seed, zmax=.35):
    """the box repeated in space, turned at random, seen from a random place; the survey's outline, the catalogue's depth, its share of measured redshifts by crowding, and redshifts lent to the rest as in the catalogue"""
    r = np.random.default_rng(seed); G = np.load(UM)["G"].astype(float); lm = remap(G[:, 6], Z["SC10.0"]); P = np.mod(G[:, :3] / HB, LB); Q, _ = np.linalg.qr(r.normal(size=(3, 3))); o = r.uniform(0, LB, 3); Rm = chi(zmax); n = int(np.ceil(Rm / LB)) + 1; F = Fmock(); im = np.clip(np.searchsorted(MB, lm, "right") - 1, 0, len(MB) - 2); fm = F.max(1); O = []
    for a in range(-n, n + 1):
        for b in range(-n, n + 1):
            for c in range(-n, n + 1):
                k = np.array([a, b, c]) * LB; h = k + LB / 2 - o
                if np.linalg.norm(h) - LB * .87 > Rm: continue
                x = P + k - o; d2 = (x ** 2).sum(1); q = np.flatnonzero((d2 < Rm ** 2) & (d2 > 100 ** 2)); d = np.sqrt(d2[q]); zc = zof(d); q2 = r.random(len(q)) < F[im[q], np.clip(np.searchsorted(ZG, zc, "right") - 1, 0, len(ZG) - 2)]; q, d, zc = q[q2], d[q2], zc[q2]; e = x[q] / d[:, None]; y = e @ Q; ra = np.degrees(np.arctan2(y[:, 1], y[:, 0])) % 360; de = np.degrees(np.arcsin(np.clip(y[:, 2], -1, 1))); t = inmask(Z["mask"], ra, de); vl = (G[q, 3:6] * e).sum(1); O.append(np.c_[ra, de, (1 + zc) * (1 + vl / C) - 1, lm[q]][t])
    O = np.concatenate(O); N = int(Z["IN"].sum()); nb = max(N - len(O), 0); R = randoms(Z["mask"], max(nb, 1), r)[:nb]; O = np.r_[O, np.c_[R, r.uniform(.37, .47, nb), np.full(nb, 11.)]]; u = unit(O[:, 0], O[:, 1]); rm = rof(O[:, 3], O[:, 2], r); ms = r.random(len(O)) < pmeas(around(u), Z["pb"], rm); z = O[:, 2].copy(); m = np.flatnonzero(ms); un = np.flatnonzero(~ms); nn = cKDTree(u[m]).query(u[un], k=8)[1]; k = r.choice(9, len(un), p=Z["fq"] / Z["fq"].sum()); don = np.where(k == 0, r.choice(m, len(un)), m[nn[np.arange(len(un)), np.maximum(k - 1, 0)]]); z[un] = O[don, 2]; l = O[:, 3].copy(); l[un] += 2 * np.log10(chi(z[un]) * (1 + z[un]) / (chi(O[un, 2]) * (1 + O[un, 2])))
    assert np.isfinite(z).all() and np.isfinite(l).all()
    return dict(r=rm, ra=O[:, 0], de=O[:, 1], z=z, lm=l, ms=ms, ztrue=O[:, 2], nreal=len(O) - nb)
def real(): return dict(wt=1 / np.clip(Z["pt"], .1, 1), ra=Z["ra"], de=Z["de"], z=Z["z"], lm=Z["lm"], ms=Z["ms"], fl=Z["fl"], red=Z["red"], north=Z["north"] & Z["ngc"], ngc=Z["ngc"])
