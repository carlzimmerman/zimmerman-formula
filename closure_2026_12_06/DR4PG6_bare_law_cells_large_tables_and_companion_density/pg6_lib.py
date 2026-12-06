#!/usr/bin/env python3
"""DR4PG6 library (criteria FROZEN_CRITERIA.md, 04cc5dfc9e).
- prior draws: the forward model's first draws for a chunk of pairs, exact linearity of the mock in A, acceptance by the
  same cuts and vetoes (rejection sampling from sky_cx's prior); no-companion draws on DR4PG1's D seeds, companion draws on
  DR4PG2's T seeds (central shape, f = 1.5); 16-bit histograms per template (BLc, BLa), node, state and RUWE bin;
- tables: no-companion NA / NCZ (DR4PG1's smooth_tables, cum_table) and companion SA / BA (DR4PG2's shrunk densities,
  value channel, float16), built per node and sample in short child processes;
- Row6 and the likelihood: DR4PG3's _parts with the companion states read from their planted densities (D1 taper toward the
  node mean, exact normalisation), the goodness of fit with the companion CDF as the running sum of the same density.
POST HOC (the data velocities were seen by DR4PG1), information only. Registered label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import math, os, time
import multiprocessing as mp
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg4_lib as L  # noqa: E402
sys.path.pop(0)
R, Q, P, D, T, PZ = L.R, L.Q, L.P, L.D, L.T, L.PZ
NG, NB, DX, X0, LN6, EPS = L.NG, L.NB, L.DX, L.X0, L.LN6, L.EPS
TMS = ("BLc", "BLa")
NODES = L.NODES["BLc"]
assert np.array_equal(NODES, L.NODES["BLa"])
KN = len(NODES)
TAU = 0.001
PRIOR = os.path.join(L.WORK, "prior")
TAB6 = os.path.join(L.WORK, "tables6")
SKYBLOCK = 1024
CHUNK_PAIRS = 2650


# ------------------------------------------------------------------ prior draws
def _sub(dct, idx, n):
    return D.SX.sub(dct, idx, n)


def prior_draw(GLs, t, sel, seed, crng, pop, nodes=None, as_vt=False):
    """first draw of the forward model for the pairs `sel` (positions in the sample); returns, per template, the accepted
    x = ln vtilde at every node (NaN where rejected), and the state code and RUWE bin (companion population)."""
    c, star, L1, L2, n = GLs["c"], GLs["star"], GLs["L1"], GLs["L2"], GLs["n"]
    pool = GLs["pool_thermal"]
    base = PZ.base_draws(GLs, seed)
    oi = base["oi_thermal"][sel]; z1 = base["z1"][sel]; z2 = base["z2"][sel]; zv = base["zv"][sel]
    cs, ss = _sub(c, sel, n), _sub(star, sel, n)
    G1, G2 = star["phot_g_mean_mag1"], star["phot_g_mean_mag2"]
    st = None if pop is None else D.full_state_x(c, G1, G2, sel, crng, pop, {})
    vr_mod = D.CM.systemic_draw(c["l_gal"][sel], c["b_gal"][sel], c["d_pc"][sel], zv)[2]
    persp = (star["pmra1"][sel], star["pmdec1"][sel], np.where(GLs["has_rv"][sel], GLs["vr_meas"][sel], vr_mod))
    o0 = R.mock_cx_A(cs, ss, L1[sel], L2[sel], oi, pool, z1, z2, persp, st, None, 1.0)
    g1, g2 = ss["phot_g_mean_mag1"], ss["phot_g_mean_mag2"]
    if st is not None:
        g1, g2 = g1 + st["dG1"], g2 + st["dG2"]
    fail = np.zeros(len(sel), bool) if st is None else st["fail"]
    lo, hi = PZ.WIN[t]
    out = {}
    nodes = NODES if nodes is None else nodes
    for tm in TMS:
        o1 = R.mock_cx_A(cs, ss, L1[sel], L2[sel], oi, pool, z1, z2, persp, st, L.TEMPL[tm], 1.0)
        X = np.full((len(nodes), len(sel)), np.nan)
        for kn, A in enumerate(nodes):
            dE = o0["dE"] + A * (o1["dE"] - o0["dE"]); dN = o0["dN"] + A * (o1["dN"] - o0["dN"])
            oA = PZ.observe(o0["p1"], o0["p2"], dE, dN, o0["th"], g1, g2)
            ok = PZ.cut_win(oA, ss, lo, hi) & ~fail
            X[kn, ok] = oA["vt"][ok] if as_vt else np.log(np.maximum(oA["vt"][ok], 1e-30))
        out[tm] = X
    code = None if st is None else (st["has1"].astype(np.int8) + 2 * st["has2"].astype(np.int8))
    rb = None if st is None else Q.ruwe_bin(st["ruwe_max"])
    return out, code, rb


def gbin(x):
    return np.clip(np.floor((x - (X0 - DX / 2)) / DX).astype(np.int64), 0, NG - 1)


def job_path(t, ch):
    return os.path.join(PRIOR, f"acc_{t}_{ch:02d}.npz")


def snap_path(t, ch, K):
    return os.path.join(PRIOR, f"snap{K}_{t}_{ch:02d}.npz")


def chunks_of(cfg):
    out = []
    for t in L.TAGS:
        nt = len(cfg[t]["idx"])
        for ch, i0 in enumerate(range(0, nt, CHUNK_PAIRS)):
            out.append((t, ch, i0, min(nt, i0 + CHUNK_PAIRS)))
    return out


def prior_job(arg):
    """accumulate the histograms of one sample's pair chunk over node skies k = done .. K_to - 1 (checkpoint every 1,024
    skies; a snapshot is kept at 2,048 and 4,096 for stage A's half tables)."""
    t, ch, i0, i1, K_to, cfg = arg
    t0 = time.time()
    path = job_path(t, ch)
    m = i1 - i0
    if os.path.exists(path):
        z = np.load(path)
        done = int(z["done"]); HN = z["HN"].copy(); HS = z["HS"].copy(); HB = z["HB"].copy()
        CNT = z["CNT"].astype(np.int64)
    else:
        done = 0
        HN = np.zeros((2, KN, m, NG), np.uint16)
        HS = np.zeros((2, KN, m, NB, NG), np.uint16); HB = np.zeros_like(HS)
        CNT = np.zeros((2, KN, m, 4, NB), np.int64)
    if done >= K_to:
        return str(arg[:4]), 0.0, L.rss_gb()
    GLs = L.gls(t)
    sel = cfg[t]["idx"][i0:i1]
    pid = np.arange(m)
    pop = Q.family_pop("T")
    for k in range(done, K_to):
        # no-companion draw: DR4PG1's density seed k
        X, _, _ = prior_draw(GLs, t, sel, P.sky_seed(t, "D", k), None, None)
        for it, tm in enumerate(TMS):
            for kn in range(KN):
                x = X[tm][kn]; ok = np.isfinite(x)
                np.add.at(HN[it, kn], (pid[ok], gbin(x[ok])), 1)
        # companion draw: DR4PG2's table seed k, the chunk in the companion stream
        seed = Q.sky_seed(t, "T", k)
        crng = np.random.default_rng([seed, 600 + Q.FAMID["T"], ch])
        X, code, rb = prior_draw(GLs, t, sel, seed, crng, pop)
        for it, tm in enumerate(TMS):
            for kn in range(KN):
                x = X[tm][kn]; ok = np.isfinite(x) & (x < LN6)
                np.add.at(CNT[it, kn], (pid[ok], code[ok], rb[ok]), 1)
                s1 = ok & ((code == 1) | (code == 2)); s2 = ok & (code == 3)
                np.add.at(HS[it, kn], (pid[s1], rb[s1], gbin(x[s1])), 1)
                np.add.at(HB[it, kn], (pid[s2], rb[s2], gbin(x[s2])), 1)
        kk = k + 1
        if kk % SKYBLOCK == 0 or kk == K_to:
            assert kk < 65536
            tmp = path[:-4] + ".tmp.npz"
            np.savez_compressed(tmp, done=kk, HN=HN, HS=HS, HB=HB, CNT=CNT)
            os.replace(tmp, path)
            if kk in (2048, 4096) and not os.path.exists(snap_path(t, ch, kk)):
                import shutil
                shutil.copy(path, snap_path(t, ch, kk))
    return str(arg[:4]), time.time() - t0, L.rss_gb()


# ------------------------------------------------------------------ tables from the histograms
def tab6(tm, name, K):
    return os.path.join(TAB6, f"{tm}_K{K}_{name}.npy")


def load_acc(t, ch, K, it, kn, half=None):
    """histograms (HN, HS, HB) of template index it and node kn for a chunk at K skies (the accumulator or a snapshot);
    half = 2 gives skies 2,048-4,095 (snapshot 4,096 minus snapshot 2,048)."""
    if half == 2:
        a, b = np.load(snap_path(t, ch, 4096)), np.load(snap_path(t, ch, 2048))
        return {k: a[k][it, kn].astype(np.int64) - b[k][it, kn].astype(np.int64) for k in ("HN", "HS", "HB")}
    f = snap_path(t, ch, K) if os.path.exists(snap_path(t, ch, K)) else job_path(t, ch)
    z = np.load(f)
    assert int(z["done"]) == K, (f, int(z["done"]), K)
    return {k: z[k][it, kn].astype(np.int64) for k in ("HN", "HS", "HB")}


def _comp_dens(h):
    """DR4PG2's companion density (value channel) from per-pair, per-bin histograms h (m, NB, NG); and the cumulative."""
    from scipy.ndimage import gaussian_filter1d
    sig = Q.HK / DX
    below = Q.XGRID < LN6
    h = h.astype(np.float64)
    ncell = h.sum(2); hall = h.sum(1); nall = hall.sum(1)
    sm0 = gaussian_filter1d(h, sig, axis=2, order=0, mode="constant", truncate=6.0) / DX
    sa0 = gaussian_filter1d(hall, sig, axis=1, order=0, mode="constant", truncate=6.0) / DX
    na = np.maximum(nall, 1.0)[:, None, None]
    den = (ncell + np.where(nall > 0, Q.SHRINK_M, 0.0)[:, None])[:, :, None]
    den = np.where(den > 0, den, 1.0)
    d0 = np.maximum((sm0 + Q.SHRINK_M * (sa0[:, None, :] / na)) / den, 0.0)
    mass = (d0 * below).sum(2) * DX
    mass = np.where(mass > 0, mass, 1.0)[:, :, None]
    return (d0 / mass).astype(np.float32)


def _table_child(tm, K, half, t, kn, cfg, part):
    """one template, sample and node: no-companion density (3 channels), its cumulative, and the two companion densities,
    computed chunk by chunk (pairs are independent) into part files."""
    from numpy.lib.format import open_memmap
    it = TMS.index(tm)
    nt = len(cfg[t]["idx"])
    outs = {"_N": open_memmap(part + "_N.npy", mode="w+", dtype=np.float32, shape=(nt, NG, 3)),
            "_CZ": open_memmap(part + "_CZ.npy", mode="w+", dtype=np.float32, shape=(nt, NG + 1)),
            "_S": open_memmap(part + "_S.npy", mode="w+", dtype=np.float16, shape=(nt, NB, NG)),
            "_B": open_memmap(part + "_B.npy", mode="w+", dtype=np.float16, shape=(nt, NB, NG))}
    del outs
    for (tt, ch, i0, i1) in chunks_of(cfg):
        if tt != t:
            continue
        z = load_acc(t, ch, K, it, kn, half)
        d0, d1, d2 = P.smooth_tables(z["HN"], 1, Q.HK / DX)
        o = np.load(part + "_N.npy", mmap_mode="r+"); o[i0:i1] = np.stack([d0, d1, d2], -1).astype(np.float32); o.flush(); del o
        o = np.load(part + "_CZ.npy", mmap_mode="r+"); o[i0:i1] = P.cum_table(z["HN"], K); o.flush(); del o
        del d0, d1, d2
        for key, suf in (("HS", "_S"), ("HB", "_B")):
            o = np.load(part + suf + ".npy", mmap_mode="r+"); o[i0:i1] = _comp_dens(z[key]).astype(np.float16); o.flush(); del o
        del z
    return L.rss_gb()


def _assemble_child(tm, tag, parts, cfg):
    from numpy.lib.format import open_memmap
    n = sum(len(cfg[t]["idx"]) for t in L.TAGS)
    specs = {"NA": ((n, NG, KN, 3), np.float32, "_N"), "NCZ": ((n, NG + 1, KN), np.float32, "_CZ"),
             "SA": ((n * NB, NG, KN), np.float16, "_S"), "BA": ((n * NB, NG, KN), np.float16, "_B")}
    for name, (shp, dt, suf) in specs.items():
        path = tab6(tm, name, tag); tmp = path[:-4] + ".tmp.npy"
        mm = open_memmap(tmp, mode="w+", dtype=dt, shape=shp); del mm
        o = 0
        for t in L.TAGS:
            nt = len(cfg[t]["idx"])
            mult = NB if name in ("SA", "BA") else 1
            for kn in range(KN):
                src = np.load(parts[(t, kn)] + suf + ".npy", mmap_mode="r")
                if name in ("SA", "BA"):
                    src = src.reshape(nt * NB, NG)
                for j0 in range(0, nt * mult, 4000):
                    j1 = min(nt * mult, j0 + 4000)
                    mm = np.load(tmp, mmap_mode="r+")
                    if name == "NA":
                        mm[o + j0:o + j1, :, kn, :] = np.asarray(src[j0:j1])
                    else:
                        mm[o * mult + j0:o * mult + j1, ..., kn] = np.asarray(src[j0:j1])
                    mm.flush(); del mm
                del src
            o += nt
        os.replace(tmp, path)
        for (t, kn) in parts:                     # this name's part files are no longer needed (disk)
            os.remove(parts[(t, kn)] + suf + ".npy")
    return L.rss_gb()


def build_tables(tm, K, tag=None, half=None, before_assemble=None):
    """NA, NCZ, SA, BA for template tm from K prior skies (half = 1 or 2: skies 0-2,047 / 2,048-4,095, K = 2,048)."""
    tag = tag or K
    if all(os.path.exists(tab6(tm, n_, tag)) for n_ in ("NA", "NCZ", "SA", "BA")):
        return 0.0
    os.makedirs(TAB6, exist_ok=True)
    cfg = L.light_cfg()
    parts = {}; rss = 0.0
    for t in L.TAGS:
        for kn in range(KN):
            part = os.path.join(TAB6, f"part_{tm}_{tag}_{t}_{kn}")
            with mp.get_context("fork").Pool(1) as Pp:
                rss = max(rss, Pp.apply(_table_child, (tm, K, half, t, kn, cfg, part)))
            parts[(t, kn)] = part
    if before_assemble:
        before_assemble()
    with mp.get_context("fork").Pool(1) as Pp:
        rss = max(rss, Pp.apply(_assemble_child, (tm, tag, parts, cfg)))
    return rss


# ------------------------------------------------------------------ the row and the likelihood
class Row6:
    def __init__(self, cfg, tm, base, tag):
        b = base
        self.base, self.tm, self.nodes, self.tau, self.K = b, tm, NODES, TAU, tag
        self.n = b.n
        self.NA = L.LazyMap(tab6(tm, "NA", tag)); self.NCZ = L.LazyMap(tab6(tm, "NCZ", tag))
        self.SA = L.LazyMap(tab6(tm, "SA", tag)); self.BA = L.LazyMap(tab6(tm, "BA", tag))
        self.E, self.W = b.E, b.W
        self.cell, self.slice, self.cells, self.slices = b.cell, b.slice, b.cells, b.slices
        self.gof_group = b.gof_group
        self.MN = masses_N(self); self.MS = masses_C(self, "SA"); self.MB = masses_C(self, "BA")

    def x_of(self, vt_by_tag, cfg):
        return self.base.x_of(vt_by_tag, cfg)

    def sel_of(self, arr_by_tag, cfg):
        return self.base.sel_of(arr_by_tag, cfg)


def _mcache(row, name):
    return os.path.join(TAB6, f"{row.tm}_K{row.K}_tau{row.tau:g}_{name}.npy")


def masses_N(row):
    fn = _mcache(row, "MN")
    if os.path.exists(fn):
        return np.load(fn)
    below = L.XGRID < LN6
    M = np.zeros((row.n, KN))
    for i0 in range(0, row.n, 2000):
        t_ = row.NA[i0:i0 + 2000, :, :, 0].astype(np.float64)
        nb = t_.mean(2, keepdims=True)
        M[i0:i0 + t_.shape[0]] = (((nb / (nb + row.tau)) * (t_ - nb)) * below[None, :, None]).sum(1) * DX
    np.save(fn, M)
    return M


def masses_C(row, name):
    fn = _mcache(row, "M" + name)
    if os.path.exists(fn):
        return np.load(fn)
    below = L.XGRID < LN6
    T_ = getattr(row, name)
    M = np.zeros((row.n * NB, KN))
    for i0 in range(0, row.n * NB, 8000):
        t_ = T_[i0:i0 + 8000].astype(np.float64)
        nb = t_.mean(2, keepdims=True)
        M[i0:i0 + t_.shape[0]] = (((nb / (nb + row.tau)) * (t_ - nb)) * below[None, :, None]).sum(1) * DX
    np.save(fn, M)
    return M


def _comp_planted(T_, M, r2, y, w, w1, w2):
    """companion state at A from its planted density (value channel, central differences in x), tapered toward the node
    mean and normalised exactly (D1's form)."""
    i0, wx, off = R._idx(y)
    r = r2[:, None]
    im1 = np.maximum(i0 - 1, 0); ip2 = np.minimum(i0 + 2, NG - 1)
    g = [T_[r, ii].astype(np.float64) for ii in (im1, i0, i0 + 1, ip2)]      # (m, J, K)
    wv = wx[..., None]
    vm = g[0] + (g[1] - g[0]) * wv; v0 = g[1] + (g[2] - g[1]) * wv; vp = g[2] + (g[3] - g[2]) * wv
    c0, c1, c2 = v0, (vp - vm) / (2 * DX), (vp - 2 * v0 + vm) / DX ** 2
    for q in (c0, c1, c2):
        q[off] = 0.0
    nb0, nb1, nb2 = c0.mean(2), c1.mean(2), c2.mean(2)
    I0, I1, I2 = c0 @ w, c1 @ w, c2 @ w
    IA, IAA, IAy = c0 @ w1, c0 @ w2, c1 @ w1
    s, ds, dds = R._taper(nb0, nb1, nb2)
    D0, D1, D2 = I0 - nb0, I1 - nb1, I2 - nb2
    V = nb0 + s * D0
    Vy = nb1 + ds * D0 + s * D1
    Vyy = nb2 + dds * D0 + 2 * ds * D1 + s * D2
    c = R._normed(V, Vy, Vyy, s * IA, s * IAA, ds * IA + s * IAy, M[r2], w, w1, w2)
    return R._clip(list(c))


def _parts6(row, rows, bins, x, mu, A, f, comp):
    """DR4PG3's _parts with the companion states from their planted densities (Fix 1)."""
    y = x[:, None] + row.E[rows] - mu[:, None]
    i0, wx, off = R._idx(y)
    w, w1, w2 = R.cr_weights(row.nodes, A)
    fl = Q.floor_d(y)
    cN = R._comp_N(row, rows, i0, wx, off, w, w1, w2)
    e1 = 1 - EPS
    if not comp:
        p = np.maximum(e1 * cN[0] + EPS * fl, 1e-300)
        py = e1 * cN[1] + EPS * fl
        pyy = e1 * cN[2] + EPS * fl
        pA, pAA, pAy = e1 * cN[3], e1 * cN[4], e1 * cN[5]
        z = np.zeros(len(rows))
        rA, ry = pA / p, py / p
        return dict(lp=np.log(p).mean(1), lA=rA.mean(1), lm=(-ry).mean(1), lAA=(pAA / p - rA ** 2).mean(1),
                    lmm=(pyy / p - ry ** 2).mean(1), lAm=(-pAy / p + rA * ry).mean(1), lf=z, lff=z, lmf=z, lAf=z, pi=None)
    r2 = rows * NB + bins
    cS = _comp_planted(row.SA, row.MS, r2, y, w, w1, w2)
    cB = _comp_planted(row.BA, row.MB, r2, y, w, w1, w2)
    pi, d1, d2 = Q.pis(row.W[rows, bins], f)
    comps = (cN, cS, cB)
    m = [pi[k][:, None] for k in range(3)]
    md = [d1[k][:, None] for k in range(3)]
    mdd = [d2[k][:, None] for k in range(3)]

    def mix(ch, ww):
        return e1 * sum(ww[k] * comps[k][ch] for k in range(3))
    p = np.maximum(mix(0, m) + EPS * fl, 1e-300)
    py = mix(1, m) + EPS * fl
    pyy = mix(2, m) + EPS * fl
    pA, pAA, pAy = mix(3, m), mix(4, m), mix(5, m)
    pf, pff, pfy, pAf = mix(0, md), mix(0, mdd), mix(1, md), mix(3, md)
    rA, ry, rf = pA / p, py / p, pf / p
    return dict(lp=np.log(p).mean(1), lA=rA.mean(1), lm=(-ry).mean(1), lf=rf.mean(1),
                lAA=(pAA / p - rA ** 2).mean(1), lmm=(pyy / p - ry ** 2).mean(1), lff=(pff / p - rf ** 2).mean(1),
                lAm=(-pAy / p + rA * ry).mean(1), lAf=(pAf / p - rA * rf).mean(1), lmf=(-pfy / p + rf * ry).mean(1), pi=pi)


def use_planted():
    """route pg4_lib's blocked likelihood (and so pg3_lib.fit) through _parts6."""
    L._parts_pg3 = _parts6


def fit(row, x, bins, rung="LC"):
    use_planted()
    R.TAU = row.tau
    return R.fit(row, x, bins, rung)


def _cdf_comp(T_, M, r2, y, w, row_tau):
    """CDF of the interpolated, tapered, normalised companion density at y (running sum on the grid), normalised at ln 6."""
    t_ = T_[r2].astype(np.float64)                     # (m, NG, K)
    nb = t_.mean(2)
    I = t_ @ w
    s = nb / (nb + row_tau)
    dens = np.maximum((nb + s * (I - nb)) / (1.0 + M[r2] @ w)[:, None], 0.0)
    cum = np.cumsum(dens, 1) * DX                    # at the upper edges of the bins
    edges = X0 - DX / 2 + DX * np.arange(1, NG + 1)
    below = edges <= LN6
    top = np.array([np.interp(LN6, edges, c) for c in cum])
    val = np.array([np.interp(yy, edges, c, left=0.0) for yy, c in zip(y, cum)])
    return np.clip(val / np.maximum(top, 1e-12), 0.0, 1.0)


def gof(row, x, res):
    from scipy.stats import chi2
    rows = res["rows"]
    w, _, _ = R.cr_weights(row.nodes, res["A"])
    u_all = np.empty(len(rows))
    for i0 in range(0, len(rows), L.BLOCK):
        sl = slice(i0, min(len(rows), i0 + L.BLOCK))
        rr = rows[sl]
        y = x[rr] - res["mu"][sl]
        cN = R._cdf(lambda ii: np.asarray(row.NCZ[rr, ii], np.float64) @ w, y)
        fl = np.clip(np.exp(np.minimum(y, LN6)) / 6.0, 0, 1)
        if res["rung"] == "LC":
            r2 = rr * NB + res["bins"][sl]
            cS = _cdf_comp(row.SA, row.MS, r2, y, w, row.tau)
            cB = _cdf_comp(row.BA, row.MB, r2, y, w, row.tau)
            pi = res["pi"][:, sl]
            u_all[sl] = (1 - EPS) * (pi[0] * cN + pi[1] * cS + pi[2] * cB) + EPS * fl
        else:
            u_all[sl] = (1 - EPS) * cN + EPS * fl
    grp = row.gof_group[rows]
    ub = np.clip((u_all * 10).astype(int), 0, 9)
    c2 = 0.0
    hist = np.zeros((6, 10), int)
    for g_ in range(6):
        h = np.bincount(ub[grp == g_], minlength=10)
        hist[g_] = h
        e = h.sum() / 10.0
        if e > 0:
            c2 += float(((h - e) ** 2 / e).sum())
    return dict(chi2=c2, dof=54, p=float(chi2.sf(c2, 54)), hist=hist)
