#!/usr/bin/env python3
"""DR4PG3 library (criteria FROZEN_CRITERIA.md, committed alone first as 40de2a57c0).

Per-pair planted densities on a grid in A inside DR4PG2's companion likelihood:
- sky_cx_A: td1_lib.sky_cx / mock_cx copied with one change, the wide orbit's velocity factor bst = A b_f + (1 - A);
- node tables per template: no-companion density N_i(x; A_k) (2,048 skies on DR4PG1's D seeds per node), companion-state
  densities by control variate S(A_k) = S_PG2 + [S_256(A_k) - S_256(0)] (DR4PG2's T seeds 0-255), node 0 = DR4PG1 / DR4PG2;
- Catmull-Rom interpolation in A; the likelihood of DR4PG2 with the template entering only through the densities.
Record libraries imported read-only through pg2_lib (DR4PG2) -> pg1_lib (DR4PG1) -> td1_lib (DR4TD1) and their imports.
Nothing here reads a data velocity: the data's vtilde is read only by `data_x`, which only pg3_data.py calls.
POST HOC (the data velocities were seen by DR4PG1), information only. Registered label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
WORK = os.path.join(HERE, "work")
TAB = os.path.join(WORK, "tables")
SKIES = os.path.join(WORK, "skies")
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_04", "DR4PG2_per_pair_companion_likelihood"))
import pg2_lib as Q  # noqa: E402  (read-only)
sys.path.pop(0)
P, D, L, T, PZ = Q.P, Q.D, Q.L, Q.T, Q.PZ
HDR = ("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. "
       "POST HOC (the data velocities were seen by DR4PG1), information only. Registered label UNDECIDED on both footings.")
TAGS = Q.TAGS
X0, DX, NG, XGRID, LN6, HK, EPS, NB = Q.X0, Q.DX, Q.NG, Q.XGRID, Q.LN6, Q.HK, Q.EPS, Q.NB
TEMPL, FLOOR, TP6G = Q.TEMPL, Q.FLOOR, Q.TP6G
TM = list(TEMPL)
F_MAX = Q.F_MAX

# ------------------------------------------------------------------ frozen constants (criteria sections 3, 5)
NODES = {"TP6c": np.array([-0.75, 0.0, 0.75, 1.5, 2.25, 3.0]), "TP6a": np.array([-0.75, 0.0, 0.75, 1.5, 2.25, 3.0]),
         "BLc": np.array([-0.6, 0.0, 0.6, 1.2, 1.8]), "BLa": np.array([-0.6, 0.0, 0.6, 1.2, 1.8])}
K0 = {k: int(np.flatnonzero(v == 0.0)[0]) for k, v in NODES.items()}   # index of the A = 0 node
NN_SKY = 2048            # no-companion node skies per sample (DR4PG1's D seeds 0-2047)
NC_SKY = 256             # companion node skies per sample (DR4PG2's T seeds 0-255)
CHUNK = 64
A_K8M = {"TP6c": 1.875, "TP6a": 1.875, "BLc": 0.3, "BLa": 0.3}
A_K8F = {"TP6c": (FLOOR["canonical"] - 1) / (TP6G["canonical"] - 1), "TP6a": (FLOOR["alt"] - 1) / (TP6G["alt"] - 1),
         "BLc": 1.0, "BLa": 1.0}
SEED0 = 42_000_000_000
FAMID = {}
for _i, _t in enumerate(TM):
    FAMID["K8m_" + _t] = 1 + _i
    FAMID["K8f_" + _t] = 5 + _i
NSKY = {"NR": 200, "C": 60, "HI": 30, "LO": 30}
for _t in TM:
    NSKY["P_" + _t] = 100
    NSKY["TC_" + _t] = 60
    NSKY["K8m_" + _t] = 100
    NSKY["K8f_" + _t] = 100


def a_true(fam):
    if fam.startswith("K8m_"):
        return A_K8M[fam[4:]]
    if fam.startswith("K8f_"):
        return A_K8F[fam[4:]]
    if fam.startswith("P_") or fam.startswith("TC_"):
        return 1.0
    return 0.0


# ------------------------------------------------------------------ the forward model with an amplitude (criteria 3.1)
def mock_cx_A(c, star, L1, L2, oi, pool, z1, z2, persp, st, tmpl, A):
    """td1_lib.mock_cx line for line, except the velocity factor bst = A b_f + (1 - A) (wide orbit only)."""
    G, MSUN, KAU = D.G, D.MSUN, D.KAU
    s, d = c["sep_kAU"], c["d_pc"]
    Mt_true = c["M1_msun"] * 1 + c["M2_msun"] * 1
    if st is not None:
        Mt_true = Mt_true + st["Mc"]
    vscale = np.sqrt(G * Mt_true * MSUN / (s * KAU)) / 1e3
    th_pa = np.radians(c["pa_deg"])
    rot = np.arctan2(np.cos(th_pa), np.sin(th_pa)) - pool["phi"][oi]
    vx, vy = pool["vx"][oi], pool["vy"][oi]
    bf = D.template_factor(tmpl, c, pool, oi)
    bst = 1.0 if bf is None else A * bf + (1.0 - A)
    vE = (vx * np.cos(rot) - vy * np.sin(rot)) * vscale * bst
    vN = (vx * np.sin(rot) + vy * np.cos(rot)) * vscale * bst
    dmuE, dmuN = -vE / (4.74047 * d / 1000), -vN / (4.74047 * d / 1000)
    Dd = np.array([1.0, 1.0, 1.0])
    n1 = np.einsum("nij,nj->ni", L1, z1) * Dd
    n2 = np.einsum("nij,nj->ni", L2, z2) * Dd
    zpc = pool["zl"][oi] * (s / pool["u"][oi]) * 1e3 / 206264.806
    d1t, d2t = d - zpc / 2, d + zpc / 2
    p1, p2 = 1000.0 / d1t + n1[:, 0], 1000.0 / d2t + n2[:, 0]
    mE, mN, rv = persp
    thr = (s * 1e3 / 206264.806) / d
    dmuE = dmuE + mE * (d / d1t - d / d2t) + rv * thr * np.sin(th_pa) / (4.74047 * d / 1000)
    dmuN = dmuN + mN * (d / d1t - d / d2t) + rv * thr * np.cos(th_pa) / (4.74047 * d / 1000)
    dE = dmuE + n1[:, 1] - n2[:, 1]
    dN = dmuN + n1[:, 2] - n2[:, 2]
    th = s * 1e3 / d
    g1, g2 = star["phot_g_mean_mag1"], star["phot_g_mean_mag2"]
    if st is not None:
        dE = dE + st["pm1"][:, 0] - st["pm2"][:, 0]
        dN = dN + st["pm1"][:, 1] - st["pm2"][:, 1]
        g1, g2 = g1 + st["dG1"], g2 + st["dG2"]
    return PZ.observe(p1, p2, dE, dN, th, g1, g2)


def sky_cx_A(GLs, base, srng, lo, hi, pop=None, crng=None, sw=None, tmpl=None, A=1.0):
    """td1_lib.sky_cx line for line with mock_cx_A (amplitude A of the template)."""
    SX, CM = D.SX, D.CM
    sw = {} if sw is None else sw
    c, star, L1, L2, n = GLs["c"], GLs["star"], GLs["L1"], GLs["L2"], GLs["n"]
    pool = GLs["pool_thermal"]
    oi = base["oi_thermal"].copy()
    z1, z2, zv, cu, cx = (base[k].copy() for k in ("z1", "z2", "zv", "cu", "cx"))
    has_rv, vr_meas = GLs["has_rv"], GLs["vr_meas"]
    G1, G2 = star["phot_g_mean_mag1"], star["phot_g_mean_mag2"]
    st = None if pop is None else D.full_state_x(c, G1, G2, np.arange(n), crng, pop, sw)

    def persp_of(idx, zv_):
        vr_mod = CM.systemic_draw(c["l_gal"][idx], c["b_gal"][idx], c["d_pc"][idx], zv_)[2]
        return (star["pmra1"][idx], star["pmdec1"][idx], np.where(has_rv[idx], vr_meas[idx], vr_mod))

    todo = np.arange(n)
    for it in range(SX.SEL_ITERS):
        cs, ss = SX.sub(c, todo, n), SX.sub(star, todo, n)
        o = mock_cx_A(cs, ss, L1[todo], L2[todo], oi[todo], pool, z1[todo], z2[todo], persp_of(todo, zv[todo]),
                      D.sub_state(st, todo), tmpl, A)
        ok = PZ.cut_win(o, ss, lo, hi)
        if st is not None:
            ok &= ~st["fail"][todo]
        todo = todo[~ok]
        if len(todo) == 0:
            break
        oi[todo] = SX.draw_orbits_x(pool, c["sep_kAU"][todo], srng)
        z1[todo] = srng.standard_normal((len(todo), 3)); z2[todo] = srng.standard_normal((len(todo), 3))
        zv[todo] = srng.standard_normal((len(todo), 3)); cu[todo] = srng.random(len(todo)); cx[todo] = srng.standard_normal((len(todo), 2))
        if st is not None:
            D.put(st, todo, D.full_state_x(c, G1, G2, todo, crng, pop, sw))
    allx = np.arange(n)
    o = mock_cx_A(c, star, L1, L2, oi, pool, z1, z2, persp_of(allx, zv), st, tmpl, A)
    return o, st, int(len(todo))


def node_sky_N(GLs, t, tm, A, k):
    """no-companion node sky: DR4PG1's density seed k (family D), template tm at amplitude A."""
    seed = P.sky_seed(t, "D", k)
    base = PZ.base_draws(GLs, seed)
    srng = np.random.default_rng([seed, 77, 0])
    crng = np.random.default_rng([seed, 500 + P.FAMS["D"]])
    o, st, u = sky_cx_A(GLs, base, srng, *PZ.WIN[t], pop=None, crng=crng, tmpl=TEMPL[tm], A=A)
    return np.asarray(o["vt"], np.float32), u


def node_sky_C(GLs, t, tm, A, k):
    """companion node sky: DR4PG2's table seed k (family T, central shape at f = 1.5), template tm at amplitude A."""
    seed = Q.sky_seed(t, "T", k)
    base = PZ.base_draws(GLs, seed)
    srng = np.random.default_rng([seed, 77, 0])
    crng = np.random.default_rng([seed, 600 + Q.FAMID["T"]])
    o, st, u = sky_cx_A(GLs, base, srng, *PZ.WIN[t], pop=Q.family_pop("T"), crng=crng, tmpl=TEMPL[tm], A=A)
    code = st["has1"].astype(np.int8) + 2 * st["has2"].astype(np.int8)
    return np.asarray(o["vt"], np.float32), code, Q.ruwe_bin(st["ruwe_max"]), u


def sky_seed3(t, fam, k):
    return SEED0 + FAMID[fam] * 10_000_000 + TAGS.index(t) * 1_000_000 + k


def make_sky3(GLs, t, fam, k):
    """this lane's K8 skies (TW0 population, template at A_true) and the TC skies k >= 30 (DR4PG2's make_sky)."""
    if fam.startswith("TC_"):
        return Q.make_sky(GLs, t, fam, k)
    tm = fam[4:]
    seed = sky_seed3(t, fam, k)
    base = PZ.base_draws(GLs, seed)
    srng = np.random.default_rng([seed, 77, 0])
    crng = np.random.default_rng([seed, 700 + FAMID[fam]])
    o, st, u = sky_cx_A(GLs, base, srng, *PZ.WIN[t], pop=T.pop_of("TW0"), crng=crng, tmpl=TEMPL[tm], A=a_true(fam))
    code = st["has1"].astype(np.int8) + 2 * st["has2"].astype(np.int8)
    return np.asarray(o["vt"], np.float32), code, Q.ruwe_bin(st["ruwe_max"]), int(u)


def nsky_path(t, tm, kn, ch):
    return os.path.join(SKIES, f"{t}_N_{tm}_{kn}_{ch:03d}.npy")


def csky_path(t, tm, kn, ch):
    return os.path.join(SKIES, f"{t}_C_{tm}_{kn}_{ch:03d}.npz")


def sky3_path(t, fam, ch):
    return os.path.join(SKIES, f"{t}_{fam}_{ch:03d}.npz")


def load_family(t, fam):
    """calibration skies: DR4PG2's families (read from its work), TC k 0-29 from DR4PG2 + k 30-59 from here, K8 from here."""
    if fam.startswith("TC_"):
        V0, C0, B0 = Q.load_family(t, fam, 30)
        z = np.load(sky3_path(t, fam, 0))
        return (np.concatenate([V0, z["vt"]]), np.concatenate([C0, z["code"]]), np.concatenate([B0, z["rb"]]))
    if fam.startswith("K8"):
        V, C, B = [], [], []
        for ch in range((NSKY[fam] + CHUNK - 1) // CHUNK):
            z = np.load(sky3_path(t, fam, ch))
            V.append(z["vt"]); C.append(z["code"]); B.append(z["rb"])
        return np.concatenate(V), np.concatenate(C), np.concatenate(B)
    return Q.load_family(t, fam, NSKY[fam])


# ------------------------------------------------------------------ interpolation in A (criteria 3.4)
def cr_weights(nodes, A):
    """Catmull-Rom weights on the node values: w(A), dw/dA, d2w/dA2 (each length K); linear continuation outside."""
    K = len(nodes)
    dA = nodes[1] - nodes[0]
    E = np.eye(K)
    m = np.zeros((K, K))
    m[0] = E[1] - E[0]
    m[K - 1] = E[K - 1] - E[K - 2]
    for j in range(1, K - 1):
        m[j] = 0.5 * (E[j + 1] - E[j - 1])
    u = (A - nodes[0]) / dA
    if u < 0:
        return E[0] + u * m[0], m[0] / dA, np.zeros(K)
    if u > K - 1:
        tt = u - (K - 1)
        return E[K - 1] + tt * m[K - 1], m[K - 1] / dA, np.zeros(K)
    j = int(min(math.floor(u), K - 2))
    t = u - j
    h00, h10, h01, h11 = 2 * t ** 3 - 3 * t ** 2 + 1, t ** 3 - 2 * t ** 2 + t, -2 * t ** 3 + 3 * t ** 2, t ** 3 - t ** 2
    g00, g10, g01, g11 = 6 * t ** 2 - 6 * t, 3 * t ** 2 - 4 * t + 1, -6 * t ** 2 + 6 * t, 3 * t ** 2 - 2 * t
    k00, k10, k01, k11 = 12 * t - 6, 6 * t - 4, -12 * t + 6, 6 * t - 2
    w = h00 * E[j] + h10 * m[j] + h01 * E[j + 1] + h11 * m[j + 1]
    w1 = (g00 * E[j] + g10 * m[j] + g01 * E[j + 1] + g11 * m[j + 1]) / dA
    w2 = (k00 * E[j] + k10 * m[j] + k01 * E[j + 1] + k11 * m[j + 1]) / dA ** 2
    return w, w1, w2


def a_range(tm):
    nd = NODES[tm]
    dA = nd[1] - nd[0]
    return nd[0], nd[-1], nd[0] - dA, nd[-1] + dA


def support(*ws):
    nz = np.flatnonzero(np.any(np.abs(np.stack(ws)) > 0, 0))
    return int(nz.min()), int(nz.max()) + 1


# ------------------------------------------------------------------ tables
def tab(tm, name):
    return os.path.join(TAB, f"{tm}_{name}.npy")


def masses(tm, row):
    """D1: per pair and node, M_k = integral below ln 6 of s (N_k - N-bar) dx; cached under work/tables."""
    fns = [tab(tm, "MN")]
    if all(os.path.exists(f) for f in fns):
        return tuple(np.load(f) for f in fns)
    below = XGRID < LN6
    n = row.n
    K = len(NODES[tm])
    MN = np.zeros((n, K))
    for i0 in range(0, n, 2000):
        i1 = min(n, i0 + 2000)
        t = np.asarray(row.NA[i0:i1, :, :, 0], np.float64)          # (m, NG, K)
        nb = t.mean(2, keepdims=True)
        s = nb / (nb + TAU)
        MN[i0:i1] = ((s * (t - nb)) * below[None, :, None]).sum(1) * DX
    out = [MN]
    for f, M in zip(fns, out):
        tmp = f[:-4] + ".tmp.npy"
        np.save(tmp, M); os.replace(tmp, f)
    return tuple(out)


class Row3:
    """DR4PG2's U+V row (cells, slices, jitters, weights, node-0 tables) plus one template's node tables (memory-mapped)."""

    def __init__(self, cfg, tm, base=None, inram=False):
        self.base = Q.Row(cfg) if base is None else base
        b = self.base
        self.tm = tm
        self.nodes = NODES[tm]
        ld = (lambda f: np.load(f)) if inram else (lambda f: np.load(f, mmap_mode="r"))
        self.NA = ld(tab(tm, "NA"))          # (n, NG, K, 3) float32: N_i(x; A_k), d/dx, d2/dx2
        self.NCZ = ld(tab(tm, "NCZ"))        # (n, NG + 1, K) float32
        self.DS = ld(tab(tm, "DS"))          # (n * NB, NG, K) float16: S(A_k) - S_PG2 (0 at node 0)
        self.DB = ld(tab(tm, "DB"))
        self.DSCZ = ld(tab(tm, "DSCZ"))      # (n * NB, NG + 1, K) float16
        self.DBCZ = ld(tab(tm, "DBCZ"))
        if inram:
            self.ST2 = np.asarray(b.ST2); self.BT2 = np.asarray(b.BT2)
        else:
            self.ST2, self.BT2 = b.ST2, b.BT2
        self.n = b.n
        self.E, self.W = b.E, b.W
        self.cell, self.slice, self.cells, self.slices = b.cell, b.slice, b.cells, b.slices
        self.gof_group = b.gof_group
        (self.MN,) = masses(tm, self)
        self.DEL = np.load(tab(tm, "DEL"))     # (n, K, 3) D2: node shifts delta_0, delta_S, delta_B

    def x_of(self, vt_by_tag, cfg):
        return self.base.x_of(vt_by_tag, cfg)

    def sel_of(self, arr_by_tag, cfg):
        return self.base.sel_of(arr_by_tag, cfg)


def _idx(y):
    u = (y - X0) / DX
    off = (u < 0) | (u > NG - 1)
    i0 = np.clip(np.floor(u).astype(np.int64), 0, NG - 2)
    w = np.clip(u - i0, 0.0, 1.0)
    return i0, w, off


TAU = 0.01   # DEPARTURES.md D1: taper scale (density per unit x)


def _taper(c0, c1, c2):
    """s = c0 / (c0 + tau) and its first two y-derivatives from a density's channels."""
    c0 = np.maximum(c0, 0.0)
    q = c0 + TAU
    s = c0 / q
    ds = TAU * c1 / q ** 2
    dds = TAU * (c2 * q - 2 * c1 ** 2) / q ** 3
    return s, ds, dds


def _normed(V, Vy, Vyy, VA, VAA, VAy, M, w, w1, w2):
    """divide a tapered density by its exact mass m(A) = 1 + sum_k w_k M_k (D1) and carry the derivatives."""
    m = (1.0 + M @ w)[:, None]; mA = (M @ w1)[:, None]; mAA = (M @ w2)[:, None]
    v = V / m; vy = Vy / m; vyy = Vyy / m
    vA = VA / m - V * mA / m ** 2
    vAA = VAA / m - 2 * VA * mA / m ** 2 - V * mAA / m ** 2 + 2 * V * mA ** 2 / m ** 3
    vAy = VAy / m - Vy * mA / m ** 2
    return v, vy, vyy, vA, vAA, vAy


def _clip(c):
    v = c[0]
    neg = v < 0
    if neg.any():
        for q in c[1:]:
            q[neg] = 0.0
        v[neg] = 0.0
    return c


def _comp_N(row, rows, i0, wx, off, w, w1, w2, k0=None, k1=None):
    """no-companion component at A (D1: tapered toward the node mean, normalised): value, y, yy, A, AA, Ay (each (m, J))."""
    r = rows[:, None]
    a = row.NA[r, i0].astype(np.float64)                    # (m, J, K, 3)
    b = row.NA[r, i0 + 1].astype(np.float64)
    t = a + (b - a) * wx[..., None, None]
    t[off] = 0.0
    nb = t.mean(2)                                          # node mean, (m, J, 3)
    I0, I1, I2 = t[..., 0] @ w, t[..., 1] @ w, t[..., 2] @ w
    IA, IAA, IAy = t[..., 0] @ w1, t[..., 0] @ w2, t[..., 1] @ w1
    s, ds, dds = _taper(nb[..., 0], nb[..., 1], nb[..., 2])
    D0, D1, D2 = I0 - nb[..., 0], I1 - nb[..., 1], I2 - nb[..., 2]
    V = nb[..., 0] + s * D0
    Vy = nb[..., 1] + ds * D0 + s * D1
    Vyy = nb[..., 2] + dds * D0 + 2 * ds * D1 + s * D2
    c = _normed(V, Vy, Vyy, s * IA, s * IAA, ds * IA + s * IAy, row.MN[rows], w, w1, w2)
    return _clip(c)


def _comp_SB(T0, DL, M, r2, i0, wx, off, w, w1, w2, k0, k1):
    """companion component at A: DR4PG2's table T0 (3 channels) plus the tapered, interpolated node difference DL (central
    differences in x for its derivatives), normalised (D1)."""
    r = r2[:, None]
    a = T0[r, i0].astype(np.float64); b = T0[r, i0 + 1].astype(np.float64)
    base = a + (b - a) * wx[..., None]
    base[off] = 0.0
    im1 = np.maximum(i0 - 1, 0); ip2 = np.minimum(i0 + 2, NG - 1)
    g = [DL[r, ii, k0:k1].astype(np.float64) for ii in (im1, i0, i0 + 1, ip2)]     # (m, J, k) each
    wv = wx[..., None]
    dm = g[0] + (g[1] - g[0]) * wv
    d0 = g[1] + (g[2] - g[1]) * wv
    dp = g[2] + (g[3] - g[2]) * wv
    d1 = (dp - dm) / (2 * DX)
    d2 = (dp - 2 * d0 + dm) / DX ** 2
    for q in (dm, d0, dp, d1, d2):
        q[off] = 0.0
    W0, W1, W2 = w[k0:k1], w1[k0:k1], w2[k0:k1]
    D0, D1, D2 = d0 @ W0, d1 @ W0, d2 @ W0
    DA, DAA, DAy = d0 @ W1, d0 @ W2, d1 @ W1
    s, ds, dds = _taper(base[..., 0], base[..., 1], base[..., 2])
    V = base[..., 0] + s * D0
    Vy = base[..., 1] + ds * D0 + s * D1
    Vyy = base[..., 2] + dds * D0 + 2 * ds * D1 + s * D2
    c = _normed(V, Vy, Vyy, s * DA, s * DAA, ds * DA + s * DAy, M[r2], w, w1, w2)
    return _clip(c)


def _comp_shift(T0, r2, y, d, dA, dAA):
    """D2: companion state at A = DR4PG2's table at y - delta_i(A), normalised below ln 6 (value, y, yy, A, AA, Ay)."""
    dd = d[:, None]
    u = y - dd
    i0, wx, off = _idx(u)
    r = r2[:, None]
    a = T0[r, i0].astype(np.float64); b = T0[r, i0 + 1].astype(np.float64)
    t = a + (b - a) * wx[..., None]
    t[off] = 0.0
    v0, v1, v2 = t[..., 0], t[..., 1], t[..., 2]
    # mass below ln 6 of the shifted density: m = 1 - int_{ln6 - delta}^{ln6} T0, m_delta = -T0(ln6 - delta), m_dd = T0'(ln6 - delta)
    e = np.stack([np.full(len(d), LN6) - d, np.full(len(d), LN6) - d / 2], 1)
    j0, wj, offj = _idx(e)
    aa = T0[r, j0].astype(np.float64); bb = T0[r, j0 + 1].astype(np.float64)
    te = aa + (bb - aa) * wj[..., None]
    te[offj] = 0.0
    m = (1.0 - d * te[:, 1, 0])[:, None]
    md = -te[:, 0, 0][:, None]; mdd = te[:, 0, 1][:, None]
    dAc, dAAc = dA[:, None], dAA[:, None]
    mA = md * dAc; mAA = mdd * dAc ** 2 + md * dAAc
    V, Vy, Vyy = v0, v1, v2
    VA = -v1 * dAc; VAA = v2 * dAc ** 2 - v1 * dAAc; VAy = -v2 * dAc
    c = (V / m, Vy / m, Vyy / m, VA / m - V * mA / m ** 2,
         VAA / m - 2 * VA * mA / m ** 2 - V * mAA / m ** 2 + 2 * V * mA ** 2 / m ** 3, VAy / m - Vy * mA / m ** 2)
    return _clip(list(c))


def _parts(row, rows, bins, x, mu, A, f, comp):
    """per-pair jitter averages of ln p and its first and second derivatives in (A, mu, f)."""
    y = x[:, None] + row.E[rows] - mu[:, None]
    i0, wx, off = _idx(y)
    w, w1, w2 = cr_weights(row.nodes, A)
    k0, k1 = support(w, w1, w2)
    fl = Q.floor_d(y)
    cN = _comp_N(row, rows, i0, wx, off, w, w1, w2)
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
    Dl = row.DEL[rows]                                       # (m, K, 3)
    cS = _comp_shift(row.ST2, r2, y, Dl[:, :, 1] @ w, Dl[:, :, 1] @ w1, Dl[:, :, 1] @ w2)
    cB = _comp_shift(row.BT2, r2, y, Dl[:, :, 2] @ w, Dl[:, :, 2] @ w1, Dl[:, :, 2] @ w2)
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


def design_mu(cell, slc, cells, slices, rung):
    cols = []
    if rung >= 1:
        for c in cells:
            cols.append((cell == c).astype(float))
    if rung >= 2:
        for s in slices[1:]:
            cols.append((slc == s).astype(float))
    if not cols:
        return np.zeros((len(cell), 0))
    return np.stack(cols, 1)


def fit(row, x, bins, rung="LC", maxit=40, A0=0.0):
    """rung 0, 1, 2 (f fixed at 0) or 'LC' (rung 2 plus the companion mixture with f free in [0, F_MAX]).
    Parameters (A, levels / slices, f)."""
    comp = rung == "LC"
    rg = 2 if comp else int(rung)
    ok = np.isfinite(x)
    rows = np.flatnonzero(ok)
    xx = x[ok]; bb = np.asarray(bins)[ok].astype(np.int64)
    Xm = design_mu(row.cell[rows], row.slice[rows], row.cells, row.slices, rg)
    P1 = Xm.shape[1]
    amin, amax, aclo, achi = a_range(row.tm)
    th = np.zeros(1 + P1); th[0] = A0
    f = 0.5 if comp else 0.0

    def ev(th, f):
        mu = Xm @ th[1:] if P1 else np.zeros(len(rows))
        return _parts(row, rows, bb, xx, mu, th[0], f, comp)

    def grad_hess(r):
        g = np.concatenate([[r["lA"].sum()], Xm.T @ r["lm"]])
        H = np.zeros((1 + P1, 1 + P1))
        H[0, 0] = r["lAA"].sum()
        H[0, 1:] = H[1:, 0] = Xm.T @ r["lAm"]
        H[1:, 1:] = Xm.T @ (Xm * r["lmm"][:, None])
        if comp:
            g = np.concatenate([g, [r["lf"].sum()]])
            Hf = np.zeros((2 + P1, 2 + P1)); Hf[:1 + P1, :1 + P1] = H
            Hf[0, -1] = Hf[-1, 0] = r["lAf"].sum()
            Hf[1:1 + P1, -1] = Hf[-1, 1:1 + P1] = Xm.T @ r["lmf"]
            Hf[-1, -1] = r["lff"].sum()
            H = Hf
        return g, H

    r = ev(th, f)
    O = r["lp"].sum()
    conv = False
    for it in range(maxit):
        g, H = grad_hess(r)
        act = np.ones(len(g), bool)
        if comp and ((f <= 0.0 and g[-1] < 0) or (f >= F_MAX and g[-1] > 0)):
            act[-1] = False
        if (th[0] <= aclo and g[0] < 0) or (th[0] >= achi and g[0] > 0):
            act[0] = False
        ga, Ha = g[act], H[np.ix_(act, act)]
        evs = np.linalg.eigvalsh(Ha)
        Hs = Ha if np.all(evs < 0) else Ha - (evs.max() + 1.0) * np.eye(len(ga))
        st = np.zeros(len(g)); st[act] = -np.linalg.solve(Hs, ga)
        lam = 1.0
        while True:
            thn = th + lam * st[:1 + P1]
            thn[0] = float(np.clip(thn[0], aclo, achi))
            fn = float(np.clip(f + lam * st[-1], 0.0, F_MAX)) if comp else 0.0
            rn = ev(thn, fn)
            On = rn["lp"].sum()
            if On >= O - 1e-9 or lam < 1e-4:
                break
            lam *= 0.5
        dmax = max(np.max(np.abs(thn - th)), abs(fn - f))
        gain = On - O
        th, f, r, O = thn, fn, rn, On
        if dmax < 1e-6 or (it >= 3 and abs(gain) < 1e-5):
            conv = True
            break
    g, H = grad_hess(r)
    Sc = np.concatenate([r["lA"][:, None], Xm * r["lm"][:, None]], 1)
    f_free = comp and (0.0 < f < F_MAX or (f <= 0.0 and g[-1] > 0) or (f >= F_MAX and g[-1] < 0))
    if comp and f_free:
        Sc = np.concatenate([Sc, r["lf"][:, None]], 1)
    elif comp:
        H = H[:1 + P1, :1 + P1]
    Hi = np.linalg.inv(H)
    cov = Hi @ (Sc.T @ Sc) @ Hi
    mu = Xm @ th[1:] if P1 else np.zeros(len(rows))
    A = float(th[0])
    out = dict(A=A, sA=float(math.sqrt(max(cov[0, 0], 0.0))), th=th, f=float(f), conv=conv, rows=rows, mu=mu, n=len(rows),
               rung=rung, tmpl=row.tm, O=float(O), bins=bb, f_free=bool(f_free), it=it + 1,
               outside=bool(A < amin or A > amax), clamped=bool(A <= aclo or A >= achi))
    if comp:
        out["sf"] = float(math.sqrt(max(cov[-1, -1], 0.0))) if f_free else 0.0
        out["pi"] = r["pi"]
        out["comp_frac"] = float(np.mean(r["pi"][1] + r["pi"][2]))
    return out


# ------------------------------------------------------------------ goodness of fit (DR4PG2's statistic, CDFs at A)
def _cdf(fetch, y, top_at=None):
    """DR4PG1's histogram-CDF formula on a cumulative table given by fetch(idx) -> values (m,); normalised at top_at
    (default ln 6; D2's shifted companion states pass ln 6 - delta)."""
    u = (y - (X0 - DX / 2)) / DX
    i0 = np.clip(np.floor(u).astype(np.int64), 0, NG - 1)
    w = np.clip(u - i0, 0.0, 1.0)
    c = fetch(i0) * (1 - w) + fetch(i0 + 1) * w
    c = np.where(u < 0, 0.0, np.where(u > NG, fetch(np.full_like(i0, NG)), c))
    tt = np.full(len(y), LN6) if top_at is None else np.asarray(top_at, float)
    u6 = (tt - (X0 - DX / 2)) / DX
    k6 = np.clip(np.floor(u6).astype(np.int64), 0, NG - 1)
    w6 = np.clip(u6 - k6, 0.0, 1.0)
    top = fetch(k6) * (1 - w6) + fetch(k6 + 1) * w6
    return np.clip(c / np.maximum(top, 1e-12), 0.0, 1.0)


def gof(row, x, res):
    from scipy.stats import chi2
    rows = res["rows"]
    y = x[rows] - res["mu"]
    w, _, _ = cr_weights(row.nodes, res["A"])
    cN = _cdf(lambda ii: np.asarray(row.NCZ[rows, ii], np.float64) @ w, y)
    fl = np.clip(np.exp(np.minimum(y, LN6)) / 6.0, 0, 1)
    if res["rung"] == "LC":
        r2 = rows * NB + res["bins"]
        b = row.base
        Dl = row.DEL[rows]
        cS = _cdf(lambda ii: np.asarray(b.SCZ2[r2, ii], np.float64), y - Dl[:, :, 1] @ w, LN6 - Dl[:, :, 1] @ w)
        cB = _cdf(lambda ii: np.asarray(b.BCZ2[r2, ii], np.float64), y - Dl[:, :, 2] @ w, LN6 - Dl[:, :, 2] @ w)
        pi = res["pi"]
        u = (1 - EPS) * (pi[0] * cN + pi[1] * cS + pi[2] * cB) + EPS * fl
    else:
        u = (1 - EPS) * cN + EPS * fl
    grp = row.gof_group[rows]
    ub = np.clip((u * 10).astype(int), 0, 9)
    c2 = 0.0
    hist = np.zeros((6, 10), int)
    for g_ in range(6):
        h = np.bincount(ub[grp == g_], minlength=10)
        hist[g_] = h
        e = h.sum() / 10.0
        if e > 0:
            c2 += float(((h - e) ** 2 / e).sum())
    return dict(chi2=c2, dof=54, p=float(chi2.sf(c2, 54)), hist=hist)


# ------------------------------------------------------------------ the bound (criteria section 6)
def bound_l2(row):
    """sigma_CR(A) at L2 at A = 0: per-pair Fisher terms from N_i(x; A) (tapered and normalised, D1) and its A-derivative."""
    w, w1, _ = cr_weights(row.nodes, 0.0)
    n = row.n
    IAA = np.zeros(n); IAm = np.zeros(n); Imm = np.zeros(n)
    for i0 in range(0, n, 2000):
        i1 = min(n, i0 + 2000)
        t = np.asarray(row.NA[i0:i1], np.float64)          # (m, NG, K, 3)
        nb = t.mean(2)
        s, ds, dds = _taper(nb[..., 0], nb[..., 1], nb[..., 2])
        D0, D1 = t[..., 0] @ w - nb[..., 0], t[..., 1] @ w - nb[..., 1]
        IA, IAy = t[..., 0] @ w1, t[..., 1] @ w1
        V = nb[..., 0] + s * D0; Vy = nb[..., 1] + ds * D0 + s * D1
        z = np.zeros_like(V)
        v, vy, _, vA, _, _ = _normed(V, Vy, z, s * IA, z, z, row.MN[i0:i1], w, w1, w1 * 0)
        ok = v > 1e-10
        with np.errstate(divide="ignore", invalid="ignore"):
            IAA[i0:i1] = np.where(ok, vA ** 2 / v, 0).sum(1) * DX
            IAm[i0:i1] = np.where(ok, vA * (-vy) / v, 0).sum(1) * DX
            Imm[i0:i1] = np.where(ok, vy ** 2 / v, 0).sum(1) * DX
    Xm = design_mu(row.cell, row.slice, row.cells, row.slices, 2)
    F = np.zeros((1 + Xm.shape[1], 1 + Xm.shape[1]))
    F[0, 0] = IAA.sum()
    F[0, 1:] = F[1:, 0] = Xm.T @ IAm
    F[1:, 1:] = Xm.T @ (Xm * Imm[:, None])
    return float(math.sqrt(np.linalg.inv(F)[0, 0]))


def setup():
    return Q.setup()


def data_x(smp, t, idx):
    """THE DATA'S ln vtilde (selected pairs; NaN where vtilde >= 6).  Called only by pg3_data.py."""
    return Q.data_x(smp, t, idx)


def jdump(o):
    return Q.jdump(o)
