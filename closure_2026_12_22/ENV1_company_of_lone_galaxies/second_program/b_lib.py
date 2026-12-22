#!/usr/bin/env python3
"""ENV1, blind second program: shared code (sections 3 to 7 of FROZEN_CRITERIA.md). Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED.
Sky side: flat 0.3/0.7, H0 70. Box side: its own cosmology. All radii are physical Mpc."""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
CACHE = os.path.join(HERE, "cache"); os.makedirs(CACHE, exist_ok=True)
C = 299792.458; RE = np.array([.3, .5, .7, 1., 1.4, 2., 3., 4., 5.]); NR = len(RE) - 1
INR, OUTR = slice(0, 3), slice(3, 6)                    # 0.3-1 and 1-3 Mpc
LB = np.array([10., 10.5, 11., 11.5]); NB = 3; HALF = np.log10(.5); SUB = np.arange(10., 11.51, .1); NBOOT = 300
class Cosmo:
    def __init__(s, H0, om):
        s.H0, s.om = H0, om; s.zz = np.linspace(0, 1.2, 12001); e = 1 / np.sqrt(om * (1 + s.zz) ** 3 + 1 - om)
        s.ch = np.r_[0, np.cumsum(.5 * (e[1:] + e[:-1]) * np.diff(s.zz))] * C / H0
    def chi(s, z): return np.interp(z, s.zz, s.ch)
    def z(s, x): return np.interp(x, s.ch, s.zz)
    def da(s, z): return s.chi(z) / (1 + z)
    def H(s, z): return s.H0 * np.sqrt(s.om * (1 + z) ** 3 + 1 - s.om)
SKY, BOXC = Cosmo(70., .3), Cosmo(67.8, .307)
def unit(ra, de): r, d = np.radians(ra), np.radians(de); return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]
chord = lambda th: 2 * np.sin(np.minimum(th, np.pi) / 2)
def flat(lists):
    n = np.fromiter((len(l) for l in lists), int, len(lists)); k = np.repeat(np.arange(len(lists)), n)
    return k, (np.concatenate([np.asarray(l, int) for l in lists if len(l)]) if n.sum() else np.zeros(0, int))

# ------------------------------------------------------------------ the sky
def load_sky():
    """DESI catalogue with flag -1 masses moved to DESI's scale (coefficients of MSS1, mss1_build_tree.out)"""
    from astropy.io import fits
    d = fits.open(os.path.join(REPO, "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data
    g = lambda k, t=float: np.array(d[k]).astype(t)
    c = dict(ra=g("RA"), de=g("DEC"), z=g("Z"), lm=g("LOGMSTAR"), fl=g("Z_ASSIGNED_FLAG", int), r=g("APP_MAG_R"), qu=g("QUIESCENT", bool)); f = c["fl"] == -1
    for col, B in MSS1.items():
        q = f & (c["qu"] == (col == "red")); m = c["lm"][q]
        c["lm"][q] = m + B[0] + B[1] * (m - 11) + B[2] * (np.clip(c["z"][q], .02, .25) - .1) + B[3] * (np.clip(m, 10, 12) - 11) ** 2
    return finish_cat(c)
MSS1 = {}
def _read_mss1():
    import re
    for l in open(os.path.join(REPO, "closure_2026_12_22", "MSS1_one_mass_scale", "mss1_build_tree.out")):
        m = re.match(r"(red|blue): flag 0.*Wisconsin = (\S+) (\S+) \(log M - 11\) (\S+) \(z - 0.1\) (\S+) \(log M", l)
        if m: MSS1[m[1]] = [float(m[k]) for k in (2, 3, 4, 5)]
    assert set(MSS1) == {"red", "blue"}
_read_mss1()
def finish_cat(c):
    c["me"] = (c["fl"] == 0) | (c["fl"] == -1); c["u"] = unit(c["ra"], c["de"])
    gl = c["u"] @ unit(np.array([192.85948]), np.array([27.12825]))[0]; c["north"] = gl > 0     # galactic cap
    return c
def footprint(c, seed=1, n=60000):
    """target density inside the survey (per deg^2) and its area: far targets (z > 0.25) round near galaxies (z < 0.15), 1.5 to 5 arcmin; the two are unrelated, so no clustering enters and holes and edges are left out"""
    rng = np.random.default_rng(seed); far = c["z"] > .25; g = np.where((c["z"] < .15) & (c["z"] > .02))[0]; c["near"] = g = g[rng.permutation(len(g))[:n]]; T = c["far"] = cKDTree(c["u"][far]); r = np.radians(np.array([1.5, 5.]) / 60)
    m = np.diff([T.query_ball_point(c["u"][g], chord(x), return_length=True).mean() for x in r])[0]; c["fard"] = m / np.diff(2 * np.pi * (1 - np.cos(r)))[0]; dens = c["fard"] * (np.pi / 180) ** 2 * len(c["z"]) / far.sum()
    c["dens"], c["area"], c["tree"] = dens, len(c["z"]) / dens, cKDTree(c["u"]); return c
def around(u, th, k=8):
    """k rings of points at angle th (scalar or array) round the unit vectors u"""
    a = np.cross(u, [0, 0, 1.]); a /= np.linalg.norm(a, axis=1)[:, None]; b = np.cross(u, a); th = np.broadcast_to(th, len(u))[:, None]
    return [np.cos(th) * u + np.sin(th) * (np.cos(p) * a + np.sin(p) * b) for p in np.arange(k) * 2 * np.pi / k]
def patches(c, npix=80):
    from scipy.cluster.vq import kmeans2
    rng = np.random.default_rng(5); s = c["u"][rng.permutation(len(c["u"]))[:20000]]; cen, _ = kmeans2(s, npix, minit="++", seed=5, iter=30); c["pc"] = cKDTree(cen); return c
patch_of = lambda c, u: c["pc"].query(u)[1]
RB = np.array([0, 16, 17, 17.5, 18, 18.5, 19, 19.25, 30])
def share_r(c): k = np.digitize(c["r"], RB) - 1; return (np.bincount(k, c["me"], len(RB) - 1) / np.maximum(np.bincount(k, minlength=len(RB) - 1), 1))[k]
def limits(c, rlim=19.5):
    """star mass above which 95 per cent of RED galaxies are inside r < 19.5, against redshift (limiting-mass way, faintest 30 per cent)"""
    zz = np.arange(.03, .33, .01); L = []
    q = c["me"] & c["qu"] & np.isfinite(c["lm"])
    for a in zz:
        s = q & (c["z"] >= a - .005) & (c["z"] < a + .005); m, r = c["lm"][s], c["r"][s]; f = r > np.percentile(r, 70); L.append(np.percentile(m[f] + .4 * (r[f] - rlim), 95))
    p = np.polyfit(np.log10(zz), L, 2); g = np.linspace(.03, .32, 2901); y = np.maximum.accumulate(np.polyval(p, np.log10(g))); c["zlim"] = lambda m: np.interp(m, y, g); c["limtab"] = np.c_[zz, L, np.polyval(p, np.log10(zz))]
    return c
MG = np.arange(9.4, 12.31, .02)
def number(c, floor, zlo=.05):
    """comoving number per Mpc^3 above each mass of MG in the volume of the sample with this floor; unmeasured targets made up by weight"""
    zs = min(float(c["zlim"](floor)), .30); w = 1 / share_r(c); o = np.zeros(len(MG)); q = np.where(c["me"] & (c["z"] > zlo) & (c["z"] < zs) & (c["lm"] >= MG[0]))[0]; k = np.digitize(c["lm"][q], MG) - 1
    zm = np.maximum(np.minimum(c["zlim"](MG), zs), zlo + .015); om = c["area"] * (np.pi / 180) ** 2; ok = c["z"][q] < zm[k]
    o = np.bincount(k[ok], w[q][ok], len(MG)) / (om / 3 * (SKY.chi(zm) ** 3 - SKY.chi(zlo) ** 3)); return np.cumsum(o[::-1])[::-1]
def inside(c, u, z):
    """away from the survey's edge: targets on all eight sides at 1 Mpc (at least 0.2 deg)"""
    ok = np.ones(len(z), bool); nmin = .15 * c["dens"] * np.pi * (10 / 60) ** 2
    for v in around(u, np.maximum(1. / SKY.da(z), np.radians(.2))): ok &= c["tree"].query_ball_point(v, chord(np.radians(10 / 60)), return_length=True) > nmin
    return ok
def lone(c, floor, dv=1000., rule=True, only0=False, zlo=.05):
    """lenses of the sample: index array. Li's rule plus the completeness clause (at least 80 per cent of the galaxies in the cylinder measured)"""
    zs = np.minimum(np.minimum(c["zlim"](floor), c["zlim"](c["lm"] + HALF)), .30); q = np.where(c["me"] & (c["z"] > zlo) & (c["z"] < zs) & (c["lm"] >= LB[0]) & (c["lm"] < LB[-1]) & ((c["fl"] == 0) | (not only0)))[0]
    q = q[inside(c, c["u"][q], c["z"][q])]
    if not rule: return q
    keep = np.ones(len(q), bool); has = np.isfinite(c["lm"])
    for s, g in slabs(c, c["z"][q], np.where((c["z"] > zlo - .01) & (c["z"] < .32))[0]):
        i = q[s]; k, j = flat(cKDTree(c["u"][g]).query_ball_point(c["u"][i], chord(1. / SKY.da(c["z"][i])))); j = g[j]
        t = (j != i[k]) & (np.abs(C * (c["z"][j] - c["z"][i[k]]) / (1 + c["z"][i[k]])) < 1000.); k, j = k[t], j[t]
        n = np.bincount(k, minlength=len(i)); m = np.bincount(k, c["me"][j], len(i)); heavy = np.bincount(k, has[j] & (c["lm"][j] > c["lm"][i[k]] + HALF), len(i)) > 0
        keep[s] = ~heavy & (m >= .8 * n)
    return q[keep]
def slabs(c, zl, pool, dz=.01, pad=.0095):
    o = np.argsort(c["z"][pool]); pool = pool[o]; zp = c["z"][pool]; k = np.floor(zl / dz).astype(int)
    for b in np.unique(k): s = np.where(k == b)[0]; yield s, pool[np.searchsorted(zp, b * dz - pad):np.searchsorted(zp, (b + 1) * dz + pad)]
def count(c, u, z, pool, w, dv, selfidx=None, vetom=None):
    """per place: numbers and weights in the rings within dv"""
    N = np.zeros((len(z), NR)); W = np.zeros((len(z), NR)); da = SKY.da(z)
    for s0, g in slabs(c, z, pool):
        T = cKDTree(c["u"][g])
        for a in range(0, len(s0), 20000):
            s = s0[a:a + 20000]; k, j = flat(T.query_ball_point(u[s], chord(RE[-1] / da[s]))); j = g[j]; t = np.abs(C * (c["z"][j] - z[s][k]) / (1 + z[s][k])) < dv
            if selfidx is not None: t &= j != selfidx[s][k]
            if vetom is not None: t &= c["lm"][j] <= vetom[s][k] + HALF
            k, j = k[t], j[t]; R = 2 * np.arcsin(np.linalg.norm(c["u"][j] - u[s][k], axis=1) / 2) * da[s][k]; b = np.digitize(R, RE) - 1; t = (b >= 0) & (b < NR); k, j, b = k[t], j[t], b[t]
            np.add.at(N, (s[k], b), 1.); np.add.at(W, (s[k], b), w[j])
    return N, W
def draw_places(c, L, K, seed, zcut=.02, pool=None):
    """random places for lenses L: positions of measured galaxies at unrelated redshift, any kind (NOT of lone ones: those avoid crowded sky at every redshift, because missed galaxies there borrow their redshift), same galactic cap; the lens keeps its redshift. -> position index (K, n)"""
    rng = np.random.default_rng(seed); P = L if pool is None else pool; out = np.zeros((K, len(L)), int); z = c["z"][L]
    for cap in (True, False):
        a = np.where(c["north"][L] == cap)[0]; p = P[c["north"][P] == cap]
        if len(a) == 0: continue
        for k in range(K):
            i = p[rng.integers(0, len(p), len(a))]
            for _ in range(60):
                b = np.abs(c["z"][i] - z[a]) < zcut
                if not b.any(): break
                i[b] = p[rng.integers(0, len(p), b.sum())]
            out[k, a] = i
    return out
def coverage(c, u, z):
    """share of each ring that lies inside the survey, from far targets (z > 0.25); u must be places unrelated to them"""
    n = np.array([c["far"].query_ball_point(u, chord(R / SKY.da(z)), return_length=True) for R in RE], float); a = np.array([2 * np.pi * (1 - np.cos(R / SKY.da(z))) for R in RE])
    return (np.diff(n, axis=0).sum(1) / np.diff(a, axis=0).sum(1)) / c["fard"]
def share_theta(c, L, rr=(15.5, 18.7), n=20000, seed=3):
    """share of targets with a measured redshift against the distance from the lenses, ring by ring from 0 (first entry 0 to 0.3 Mpc)"""
    rng = np.random.default_rng(seed); L = rng.permutation(L)[:n]; t = (c["r"] > rr[0]) & (c["r"] < rr[1]); da = SKY.da(c["z"][L]); E = np.r_[.03, .1, .2, RE]; o = []
    A, B = cKDTree(c["u"][t]), cKDTree(c["u"][t & c["me"]]); f = lambda T: np.diff([T.query_ball_point(c["u"][L], chord(R / da), return_length=True).sum() for R in E])
    return E, f(B) / f(A)
def sky_run(c, floor, table, dv=1000., rule=True, L=None, K=10, seed=11, only0=False, weights=None, nbr=None, allowed=False, places=None, zpad=.0095):
    """all sums per patch and lens bin. table: function log star mass -> mean halo mass. nbr: another catalogue to count in (control 2)."""
    n_ = c if nbr is None else nbr
    L = lone(c, floor, rule=rule, only0=only0) if L is None else L; pool = np.where(n_["me"] & (n_["lm"] >= floor) & (n_["z"] > .035) & (n_["z"] < .325))[0]; w = np.zeros(len(n_["z"])); w[pool] = table(n_["lm"][pool])
    pos = c["u"][L] if places is None else places; vm = c["lm"][L] if allowed else None
    N, W = count(n_, pos, c["z"][L], pool, w, dv, selfidx=L if places is None else None, vetom=vm); npc = c["pc"].n; b = np.digitize(c["lm"][L], LB) - 1; o = {}
    I = draw_places(c, L, K, seed, pool=c["ran"]); RN = []; RW = []; pp = []
    for k in range(K): a, d = count(n_, c["u"][I[k]], c["z"][L], pool, w, dv, vetom=vm); RN.append(a); RW.append(d); pp.append(patch_of(c, c["u"][I[k]]))
    pl = patch_of(c, pos); f = 1 / weights if weights is not None else np.ones(NR)
    G = lambda p, x: np.array([np.bincount(p, x[:, r], npc) for r in range(NR)]).T
    o["nl"] = np.array([np.bincount(pl[b == i], minlength=npc) for i in range(NB)], float); o["nr"] = np.array([sum(np.bincount(p[b == i], minlength=npc) for p in pp) for i in range(NB)], float)
    o["DN"], o["DW"] = (np.array([G(pl[b == i], x[b == i]) for i in range(NB)]) * f for x in (N, W)); o["RN"], o["RW"] = (np.array([sum(G(p[b == i], x[b == i]) for p, x in zip(pp, X)) for i in range(NB)]) * f for X in (RN, RW))
    rs = np.random.default_rng(9); o["cov"] = np.ones((NB, NR))
    for i in range(NB):
        q = np.where(b == i)[0]
        if len(q): q = rs.permutation(q)[:15000]; o["cov"][i] = coverage(c, c["u"][rs.choice(c["edge"], len(q))], c["z"][L[q]])
    o["zm"] = np.array([c["z"][L[b == i]].mean() if (b == i).any() else .1 for i in range(NB)]); o["sub"] = np.histogram(c["lm"][L], SUB)[0].astype(float); o["n"] = np.bincount(b, minlength=NB); o["L"] = L; o["north"] = c["pnorth"] if "pnorth" in c else None
    return o
def excess_sky(o, key, w=None):
    """(lens bin, ring) excess per lens; w = weights of the patches"""
    w = np.ones(o["nl"].shape[1]) if w is None else w; D, R = o["D" + key], o["R" + key]
    return (np.einsum("ipr,p->ir", D, w) / np.maximum(o["nl"] @ w, 1e-9)[:, None] - np.einsum("ipr,p->ir", R, w) / np.maximum(o["nr"] @ w, 1e-9)[:, None]) / o["cov"]

# ------------------------------------------------------------------ the box
B0, HB, AB = 250., .678, .842842
HG = .70          # Hubble constant that turns the box's Mpc/h into Mpc for radii and volumes: the sky's, so that it cancels between the two sides (see REPORT.md); HB = the box's own, option own_h
def load_box():
    G = np.load(os.path.join(REPO, "closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT31R_blind_review", "cache", "um_gal.npz"))["G"].astype(float)
    return dict(x=np.mod(G[:, :3], B0) * (1 - 1e-9), v=G[:, 3:6], ms=G[:, 6], mh=G[:, 7] / HB, cen=G[:, 8] > 0)
def match(ms, nsky, h=HG):
    """simulated star masses on the sky's scale, by number per comoving volume"""
    o = np.argsort(-ms); V = (B0 / h) ** 3; n = np.arange(1, len(ms) + 1) / V; q = nsky > 0; m = np.empty(len(ms)); lo, hi = max(nsky[-1], 60 / V), nsky[0]
    y = np.interp(np.log(np.clip(n, lo, hi)), np.log(nsky[q][::-1]) + np.arange(q.sum()) * 1e-12, MG[q][::-1]); s = ms[o]; i, j = np.searchsorted(n, lo), np.searchsorted(n, hi) - 1
    y[:i] = s[:i] + y[i] - s[i]; y[j:] = s[j:] + y[j] - s[j]; m[o] = y; return m
def table(lm, mh):
    e = np.arange(9.3, 12.01, .1); k = np.digitize(lm, e) - 1; x = []; y = []
    for b in range(len(e) - 1):
        q = k == b
        if q.sum() >= 30: x.append(lm[q].mean()); y.append(np.log10(mh[q].mean()))
    return lambda m: 10 ** np.interp(m, x, y)
def box_run(g, lm, floor, tab, zb, sub, share=None, dv=1000., rule=True, axes=(0, 1, 2), vel=True, seed=21, wrong_h=False, allowed=False, clause=None, own_h=False):
    """box side: same sums per cell. zb: redshift per lens bin at which the box is seen (radii and window). share: (edges, share) of pairs that keep a measured redshift, or None.
    clause: (edges, chance) that an unmeasured neighbour was given the lens's redshift; such galaxies veto by mass and count in the completeness clause, as on the sky."""
    h = 1. if wrong_h else HB if own_h else HG; o = {k: np.zeros((len(axes), NB, 27, NR)) for k in ("DN", "DW", "RN", "RW")}; o["nl"] = np.zeros((len(axes), NB, 27)); o["sat"] = np.zeros((len(axes), NB)); o["frac"] = np.zeros((len(axes), NB))
    w = tab(lm); pool = np.where(lm >= (min(floor, 9.65) if clause is None else 9.2))[0]; rng = np.random.default_rng(seed); cell = (g["x"] // (B0 / 3 + 1e-9)).astype(int) @ [9, 3, 1]; use = np.ones(3, bool); kn = lm >= floor; o["axes"] = axes
    o["num"] = kn.sum() / (B0 / (HB if own_h else HG)) ** 3
    for ia, ax in enumerate(axes):
        T = [k for k in range(3) if k != ax]
        for b in range(NB):
            z = zb[b]; u = h * (1 + z); VH = 100 * BOXC.H(z) / BOXC.H0 / (1 + z); half = max(dv, 1000.) / VH; s = np.mod(g["x"][:, ax] + (g["v"][:, ax] / VH if vel else 0), B0) * (1 - 1e-9); q = np.where((lm >= LB[b]) & (lm < LB[b + 1]))[0]
            if len(q) == 0: continue
            sc = RE[-1] * u / half; Lz = B0 * sc; tr = cKDTree(np.c_[g["x"][pool][:, T], s[pool] * sc], boxsize=[B0, B0, Lz]); keep = np.ones(len(q), bool); N = np.zeros((len(q), NR)); W = np.zeros((len(q), NR))
            for a in range(0, len(q), 10000):
                i = q[a:a + 10000]; k, j = flat(tr.query_ball_point(np.c_[g["x"][i][:, T], s[i] * sc], RE[-1] * u * np.sqrt(2))); j = pool[j]; t = j != i[k]; k, j = k[t], j[t]
                d = g["x"][j][:, T] - g["x"][i[k]][:, T]; d -= B0 * np.round(d / B0); R = np.hypot(d[:, 0], d[:, 1]) / u; dz = s[j] - s[i[k]]; dz = np.abs(dz - B0 * np.round(dz / B0)) * VH; t = (R < RE[-1]) & (dz < max(dv, 1000.)); k, j, R, dz = k[t], j[t], R[t], dz[t]
                if share is not None:
                    t = rng.random(len(k)) < share[1][np.clip(np.digitize(R, share[0]) - 1, 0, len(share[1]) - 1)]
                    if clause is not None and rule:
                        e = (R < 1) & (dz < 1000.); f = e & ~t & (rng.random(len(k)) < clause[1][np.clip(np.digitize(R, clause[0]) - 1, 0, len(clause[1]) - 1)]); nm, nu = np.bincount(k[e & t], minlength=len(i)), np.bincount(k[f], minlength=len(i))
                        keep[a:a + len(i)] &= nm >= .8 * (nm + nu); keep[a + np.unique(k[f & (lm[j] > lm[i[k]] + HALF)])] = False
                    k, j, R, dz = k[t], j[t], R[t], dz[t]
                if rule: keep[a + np.unique(k[(R < 1) & (dz < 1000.) & (lm[j] > lm[i[k]] + HALF)])] = False
                t = kn[j] & (dz < dv) & (R >= RE[0])
                if allowed: t &= lm[j] <= lm[i[k]] + HALF
                k, j, r = k[t], j[t], np.digitize(R[t], RE) - 1; np.add.at(N, (a + k, r), 1.); np.add.at(W, (a + k, r), w[j])
            o["frac"][ia, b] = keep.mean(); q, N, W = q[keep], N[keep], W[keep]; o["sat"][ia, b] = 1 - g["cen"][q].mean()
            m = np.clip(np.digitize(lm[q], SUB) - 1, 0, len(SUB) - 2); have = np.bincount(m, minlength=len(SUB) - 1); lw = sub[m] / have[m]; lw *= len(q) / lw.sum()          # the sky's own spread of lens masses inside the bin
            vol = np.pi * np.diff((RE * u) ** 2) * 2 * dv / VH / B0 ** 3; sh = np.ones(NR) if share is None else share[1][-NR:]
            if allowed: srt = np.sort(lm[kn]); cw = np.r_[0, np.cumsum(w[kn][np.argsort(lm[kn])])]; e = np.searchsorted(srt, lm[q] + HALF, side="right"); nN, nW = e.astype(float), cw[e]
            else: nN, nW = np.full(len(q), kn.sum(), float), np.full(len(q), w[kn].sum())
            c = cell[q]; o["nl"][ia, b] = np.bincount(c, lw, 27)
            for r in range(NR):
                o["DN"][ia, b, :, r] = np.bincount(c, lw * N[:, r], 27); o["DW"][ia, b, :, r] = np.bincount(c, lw * W[:, r], 27)
                o["RN"][ia, b, :, r] = np.bincount(c, lw * nN * vol[r] * sh[r], 27); o["RW"][ia, b, :, r] = np.bincount(c, lw * nW * vol[r] * sh[r], 27)
    return o
def excess_box(o, key, w=None, ax=None):
    w = np.ones(27) if w is None else w; s = slice(None) if ax is None else slice(ax, ax + 1); nl = np.einsum("abc,c->b", o["nl"][s], w)
    return np.einsum("abcr,c->br", o["D" + key][s] - o["R" + key][s], w) / np.maximum(nl, 1e-9)[:, None]

# ------------------------------------------------------------------ A
def boots(sky, box, key, seed=77, keep=None, ax=None):
    rng = np.random.default_rng(seed); P = sky["nl"].shape[1]; ip = np.arange(P) if keep is None else np.where(keep)[0]; w0 = np.bincount(ip, minlength=P).astype(float); S = [excess_sky(sky, key, w0)]; M = [excess_box(box, key, None, ax)]
    for _ in range(NBOOT): S.append(excess_sky(sky, key, np.bincount(rng.choice(ip, len(ip)), minlength=P).astype(float))); M.append(excess_box(box, key, np.bincount(rng.integers(0, 27, 27), minlength=27).astype(float), ax))
    return np.array(S), np.array(M)
def ratio(S, M, r, bins=(0, 1, 2)):
    """A joined over lens bins; weights (simulated excess)^2 / (var sky + var box), fixed for all draws"""
    b = [i for i in bins if np.any(M[0, i, r])]; s, m = S[:, b][:, :, r].sum(2), M[:, b][:, :, r].sum(2); W = m[0] ** 2 / (s[1:].var(0) + m[1:].var(0)); W /= W.sum(); a = s / m; A = a @ W; e = lambda x: .5 * np.subtract(*np.percentile(x, [84.13, 15.87], axis=0))
    return dict(A=float(A[0]), err=float(e(A[1:])), per=a[0], pere=e(a[1:]), w=W, s=s[0], m=m[0])
def word(A, e):
    if .8 <= A <= 1.25 and e <= .10: return "STANDS"
    if A < .8 and 1 - A >= 2 * e: return "LESS COMPANY"
    if A > 1.25 and A - 1 >= 2 * e: return "MORE COMPANY"
    return "CANNOT TELL"
