"""OCL2: star clusters along the line of sight with Gaia DR4 speeds. Clusters, masses, law and Newton from OCL1's library; the width finder here is new:
each cluster's mean speed free, one share of doubles f, one growth k of the quoted errors, one own scatter t of the clusters, one strength A (0 Newton, 1 law), all fitted together."""
import os, sys, csv, glob, json; HERE = os.path.dirname(os.path.abspath(__file__)); O1 = os.path.join(HERE, "..", "OCL1_do_star_clusters_follow_the_galaxy_law"); sys.path.insert(0, O1)
import numpy as np, ocl1_lib as L1; from ocl1_lib import table, members, pick, across, spread, radial, A0; np.seterr(all="ignore")
ROOT = os.path.join(HERE, "..", ".."); BIG = os.path.join(ROOT, "_external_data", "ocl2"); _T = []
def say(*a): s = " ".join(str(x) for x in a); print(s, flush=True); _T.append(s)
def save(n): open(os.path.join(HERE, n), "w").write("\n".join(_T) + "\n")
def stars(C, m):
    """DR4 speeds, errors and quality of OCL1's member stars, matched by whole-number ids; the nearest DR4 star is taken when there are two"""
    f = os.path.join(BIG, "dr4.npz")
    if not os.path.exists(f):
        ix = {n: i for i, n in enumerate(C["Name"])}; ids = []
        for p in sorted(glob.glob(os.path.join(L1.DAT, "opencluster_hr24", "members", "*.tsv"))):   # same order as members()
            R = [l.rstrip("\n") for l in open(p) if not l.startswith("#") and l.strip()]; h = R[0].split("\t"); j = h.index("GaiaDR3"); ids += [int(l.split("\t")[j]) for l in R[3:]]
        ids = np.array(ids, dtype=np.int64); assert len(ids) == len(m["c"]); best = {}
        for q in glob.glob(os.path.join(BIG, "raw", "b*.csv")):
            for r in csv.DictReader(open(q)):
                k, d = int(r["dr3_source_id"]), float(r["angular_distance"])
                if k not in best or d < best[k][0]: best[k] = (d, r)
        col = dict(RV="radial_velocity", e="radial_velocity_error", n="rv_nb_transits", sn="rv_expected_sig_to_noise", gof="rv_renormalised_gof", out="rv_single_outlier_probability", grvs="grvs_mag", ruwe4="ruwe", dmag="magnitude_difference", dist="angular_distance"); num = lambda x: float(x) if x not in ("", "null") else np.nan
        o = {k: np.full(len(ids), np.nan) for k in col}; o["orbit"] = np.zeros(len(ids)); o["bad"] = np.ones(len(ids))
        for i, k in enumerate(ids):
            if k in best:
                r = best[k][1]
                for a, b in col.items(): o[a][i] = num(r[b])
                o["orbit"][i] = r["radial_velocity_origin"] not in ("all_source_rvs", ""); o["bad"][i] = r["rv_invalid_reason"] != "0"
        assert len(glob.glob(os.path.join(BIG, 'raw', 'b*.csv'))) == 111 or os.environ.get('PART'), 'download not complete'
        if os.environ.get('PART'): return o
        np.savez(f, **o)
    z = np.load(f); return {k: z[k] for k in z.files}
_t = np.random.default_rng(1).uniform(-1005, 1005, 30)
def doubles4(n=40000, seed=6, med=5.03, wid=2.28, m1=1., vis=1.3, qlo=.1):
    """speed that Gaia would give a double star along the line of sight: middle of 30 visits over 66 months, two sets of lines run together; doubles that vary from visit to visit are dropped as the reading does. -> speeds, share kept"""
    g = np.random.default_rng(seed); P = np.maximum(10 ** g.normal(med, wid, n), 1.); q = g.uniform(qlo, 1, n); e = np.where(P < 10, 0, g.uniform(0, .85, n)); a = (m1 * (1 + q) * (P / 365.25) ** 2) ** (1 / 3); K_ = 29.78 * np.sqrt(m1 * (1 + q) / a) * q / (1 + q) * np.sqrt(1 - g.uniform(0, 1, n) ** 2) / np.sqrt(1 - e * e); w = g.uniform(0, 2 * np.pi, n)
    M = 2 * np.pi * (_t[None] / P[:, None] + g.random(n)[:, None]); E = M + e[:, None] * np.sin(M)
    for _ in range(12): E = E - (E - e[:, None] * np.sin(E) - M) / (1 - e[:, None] * np.cos(E))
    nu = 2 * np.arctan2(np.sqrt(1 + e)[:, None] * np.sin(E / 2), np.sqrt(1 - e)[:, None] * np.cos(E / 2)); b = q ** 4 / (1 + q ** 4); v = (K_ * (1 - b - b / q))[:, None] * (np.cos(nu + w[:, None]) + (e * np.cos(w))[:, None]); keep = v.std(1) < vis; return np.median(v, 1)[keep], keep.mean()
LS, FF, KK, TT = np.linspace(-1.8, .5, 32), np.linspace(0, .7, 8), np.array([1., 1.15, 1.3, 1.5, 1.75, 2.1]), np.array([.03, .1, .16, .24]); AA, MU, VW = np.linspace(-1, 2, 61), np.linspace(-1.2, 1.2, 33), 4.5; _gx, _gw = np.polynomial.hermite_e.hermegauss(9); _gw = _gw / _gw.sum()
EMAX = 1.  # largest quoted error used (km/s); set by the made-up speeds, before the reading
class Line:
    def __init__(s, groups, N, W, extra=0., recipe=None, kk=None, flat=.01):
        b = np.abs(doubles4(**(recipe or {}))[0]); h, ed = np.histogram(b, np.r_[np.linspace(0, 1, 26), np.geomspace(1.1, 200, 45)]); c, h = (ed[1:] + ed[:-1]) / 2, h / h.sum(); v_ = np.linspace(0, 6, 301); G = lambda x, z: np.exp(-.5 * (x / z) ** 2) / z / 2.5066283; ss = np.geomspace(.02, 4.5, 70); s.kk = KK if kk is None else np.array(kk); s.N, s.W = N, W
        Tn = np.stack([G(v_, z) for z in ss]); Td = np.stack([(h * .5 * (G(v_[:, None] - c, z) + G(v_[:, None] + c, z))).sum(1) for z in ss]); tr = lambda y: 2 * np.trapz(y[:, :226], v_[:226], axis=1)[:, None]; Tn, Td = (Tn / tr(Tn)).astype(np.float32), (Td / tr(Td)).astype(np.float32); s.P = []
        for v, e in groups:
            v = v - np.median(v); k = np.abs(v) < VW; v, e = v[k], np.hypot(e[k], extra); x = np.minimum(np.abs(v[None] - MU[:, None]) / 6 * 300, 299.999); j = x.astype(int); dx = x - j; o = np.empty((len(LS), len(FF), len(s.kk)))
            dx = dx.astype(np.float32); n = len(v); Gn, Gd = [np.moveaxis((1 - dx) * T_[:, j] + dx * T_[:, j + 1], 2, 0) for T_ in (Tn, Td)]   # star, width, cluster's mean speed
            for q, kap in enumerate(s.kk):
                u = np.clip(np.interp(.5 * np.log(10 ** (2 * LS[:, None]) + (kap * e) ** 2), np.log(ss), np.arange(70)), 0, 68.999); i0 = u.astype(int); du = (u - i0).astype(np.float32)[..., None]; a = np.arange(n)[None]; H, D = [(1 - du) * g_[a, i0] + du * g_[a, i0 + 1] for g_ in (Gn, Gd)]; H, D = (1 - flat) * H + flat / 2 / VW, (1 - flat) * (D - H)
                for r, f in enumerate(FF): y = np.log(H + f * D).sum(1, dtype=float); top = y.max(1); o[:, r, q] = np.log(np.exp(y - top[:, None]).mean(1)) + top
            s.P.append(o)
        s.P = np.stack(s.P); s.cube(N, W)
    def cube(s, N, W):
        """log chance of each cluster over A, own scatter, share of doubles, error growth"""
        s.Q = np.empty((len(s.P), len(AA), len(TT), len(FF), len(s.kk)))
        for c in range(len(s.P)):
            top = s.P[c].max(); E = np.exp(s.P[c] - top)
            for t, tau in enumerate(TT):
                x = np.clip((N[c] + AA[:, None] * (W[c] - N[c]) + tau * _gx - LS[0]) / (LS[1] - LS[0]), 0, len(LS) - 1.001); j = x.astype(int); d = (x - j)[..., None, None]; s.Q[c, :, t] = np.log(np.maximum((((1 - d) * E[j] + d * E[j + 1]) * _gw[None, :, None, None]).sum(1), 1e-290)) + top
        return s
    prior = 0.   # what the big clusters say about the share of doubles and the error growth
    def says(s): t = s.Q.sum(0); p = np.exp(t - t.max()).sum((0, 1)); return np.log(np.maximum(p / p.max(), 1e-290))
    def best(s, w=None):
        t = (s.Q.sum(0) if w is None else np.tensordot(w, s.Q, 1)) + s.prior; p = np.exp(t - t.max()); a = p.sum((1, 2, 3)); a /= a.sum(); m = (a * AA).sum(); f = lambda ax, g: (p.sum(ax) * g).sum() / p.sum(); return dict(A=m, d=np.sqrt((a * (AA - m) ** 2).sum()), t=f((0, 2, 3), TT), f=f((0, 1, 3), FF), k=f((0, 1, 2), s.kk))
    def ratio(s, A0_, A1_): t = s.Q.sum(0) + s.prior; a = np.log(np.exp(t - t.max()).sum((1, 2, 3))); return np.interp(A1_, AA, a) - np.interp(A0_, AA, a)   # log chance of A1 over A0
    def draws(s, n=150, seed=2): g = np.random.default_rng(seed); N = len(s.Q); return np.std([s.best(g.multinomial(N, np.full(N, 1 / N)).astype(float))["A"] for _ in range(n)])
    def read(s, n=150): r = s.best(); r["e"] = max(r["d"], s.draws(n)); return r
def choose(C, m, S, small=True, emax=1., need=3, col=(.6, 1.7), gof=4., prob=0.):
    """single-looking stars inside the tidal radius with a good DR4 speed -> list of clusters (table index), list of star rows"""
    k = (m["inrj"] == 1) & np.isfinite(S["RV"]) & (S["bad"] == 0) & (S["orbit"] == 0) & (S["e"] < emax) & (m["NSS"] == 0) & (m["RUWE"] < 1.4) & (S["ruwe4"] < 1.4) & ~(S["gof"] > gof) & (m["BPRP"] > col[0]) & (m["BPRP"] < col[1]) & (m["Prob"] >= prob) & np.isfinite(C["MassJ"][m["c"]])
    n = np.bincount(m["c"][k], minlength=len(C["Name"])); W = np.flatnonzero((n >= need) & (C["MassJ"] > 0) & (C["r50Jpc"] > 0)); W = W[C["NJ"][W] <= 250] if small is True else W[C["NJ"][W] > 250] if small == "big" else W; return W, [np.flatnonzero(k & (m["c"] == c)) for c in W]
BIN = np.array([.6, .8, .95, 1.1, 1.3, 1.7])
def looks(C, m, j):
    """class of a star: five colour bins for dwarfs, one class for giants"""
    G = m["Gmag"][j] - 5 * np.log10(C["dist50"][m["c"][j]] / 10); c = m["BPRP"][j]; return np.where((c > .95) & (G < 3.5), 5, np.clip(np.digitize(c, BIN) - 1, 0, 4))
def trend(C, m, S, V, **kw):
    """offsets of the six classes against each other, from the BIG clusters only (stars weighed evenly, middles), so that the small ones have no say"""
    U, J = choose(C, m, S, "big", **kw); o = np.zeros(6); X = [(S["RV"][j] - radial(m["RA_ICRS"][j], m["DE_ICRS"][j], V[c]), looks(C, m, j)) for c, j in zip(U, J) if c in V]
    for _ in range(8):
        r = [(v - o[k] - np.median(v - o[k]), k) for v, k in X]; a, k = np.concatenate([x[0] for x in r]), np.concatenate([x[1] for x in r]); d = np.array([np.median(a[(k == i) & (abs(a) < 4)]) if ((k == i) & (abs(a) < 4)).sum() > 15 else 0. for i in range(6)]); o += d
    return o - o[2], np.bincount(k, minlength=6)
def bulk(C, m):
    """bulk motion of each cluster in space, from the motions on the sky (OCL1's, DR3)"""
    k, U = pick(m, C); V = {}; X = {}
    for i in U: j = np.flatnonzero(k & (m["c"] == i)); q = across(m["RA_ICRS"][j], m["DE_ICRS"][j], m["pmRA"][j], m["pmDE"][j], m["e_pmRA"][j], m["e_pmDE"][j], m["pmRApmDECor"][j], C["dist50"][i]); V[i], X[i] = q[4], (q[0], q[2])
    return V, X
