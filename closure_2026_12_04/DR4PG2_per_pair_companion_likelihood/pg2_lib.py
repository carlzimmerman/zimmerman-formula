#!/usr/bin/env python3
"""DR4PG2 library (criteria FROZEN_CRITERIA.md, committed alone first as b1f7e8952e).

A per-pair companion likelihood in DR4PG1's estimator: each pair's ln vtilde is a mixture over companion states (none / one
star / both) whose per-pair densities come from table skies of DR4TD1's full forward model `sky_cx` (DR4TR1's companion
draw, H4 photocentre wobble, RUWE proxy and vetoes), conditional on the pair's RUWE bin; free fraction scale f in [0, 2]
with exact state weights; DR4PG1's levels per star-type cell and distance-slice terms; score-matched template response.
Record libraries imported read-only through pg1_lib (DR4PG1), which imports td1_lib (DR4TD1), fa2_lib, tr1_core and the
registered pipeline with their hash checks.  Nothing here reads a data velocity: the data's vtilde is read only by
`data_x`, which only pg2_data.py calls.
POST HOC (the data velocities were seen by DR4PG1), information only.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import json, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
WORK = os.path.join(HERE, "work")
TAB = os.path.join(WORK, "tables")
SKIES = os.path.join(WORK, "skies")
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_04", "DR4PG1_most_precise_gamma"))
import pg1_lib as P  # noqa: E402  (read-only)
sys.path.pop(0)
D, L, T, PZ = P.D, P.L, P.D.T, P.PZ
HDR = ("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. "
       "POST HOC (the data velocities were seen by DR4PG1), information only.")
TAGS = P.TAGS
X0, DX, NG, XGRID, LN6, HK, EPS = P.X0, P.DX, P.NG, P.XGRID, P.LN6, P.HK, P.EPS
J = 16
TEMPL, GREF, FLOOR, TP6G = P.TEMPL, P.GREF, P.FLOOR, P.TP6G
TM = list(TEMPL)

# ------------------------------------------------------------------ frozen constants (criteria sections 3, 5)
RUWE_EDGES = np.array([1.0127, 1.0386, 1.15])
NB = 4
SHRINK_M = 16.0
F_T = 1.5
F_MAX = 2.0
NQ = 64
SEED0 = 41_000_000_000
SEED_J = 41_990_000_001
SEED_BJ = 41_990_000_002
CHUNK = 64
NPT = 1024
FAMID = {"T": 1, "NR": 2, "P_TP6c": 3, "P_TP6a": 4, "P_BLc": 5, "P_BLa": 6, "C": 7, "HI": 8, "LO": 9,
         "TC_TP6c": 10, "TC_TP6a": 11, "TC_BLc": 12, "TC_BLa": 13}
NSKY = {"T": 2048, "NR": 200, "C": 60, "HI": 30, "LO": 30}
for _t in TM:
    NSKY["P_" + _t] = 100
    NSKY["TC_" + _t] = 30


def family_pop(fam):
    if fam == "T":
        p = T.pop_of("C"); p["sf"] = F_T
        return p
    if fam == "NR" or fam.startswith("P_"):
        return T.pop_of("TW0")
    if fam in ("C",) or fam.startswith("TC_"):
        return T.pop_of("C")
    if fam in ("HI", "LO"):
        return T.pop_of(fam)
    raise ValueError(fam)


def family_tmpl(fam):
    if fam.startswith("P_") or fam.startswith("TC_"):
        return TEMPL[fam.split("_", 1)[1]]
    return None


def sky_seed(t, fam, k):
    return SEED0 + FAMID[fam] * 10_000_000 + TAGS.index(t) * 1_000_000 + k


def ruwe_bin(r):
    r = np.asarray(r, float)
    return np.searchsorted(RUWE_EDGES, np.where(np.isfinite(r), r, 1.0), "right").astype(np.int8)


def make_sky(GLs, t, fam, k):
    """one sky of a family: vtilde (all pairs of sample t), companion state code (0 none, 1 star 1, 2 star 2, 3 both) and
    RUWE bin, from td1_lib.sky_cx with this lane's seeds.  No data velocity."""
    seed = sky_seed(t, fam, k)
    base = PZ.base_draws(GLs, seed)
    srng = np.random.default_rng([seed, 77, 0])
    crng = np.random.default_rng([seed, 600 + FAMID[fam]])
    o, st, first, u = D.sky_cx(GLs, base, srng, *PZ.WIN[t], pop=family_pop(fam), crng=crng, tmpl=family_tmpl(fam))
    code = st["has1"].astype(np.int8) + 2 * st["has2"].astype(np.int8)
    return np.asarray(o["vt"], np.float32), code, ruwe_bin(st["ruwe_max"]), int(u)


def sky_path(t, fam, ch):
    return os.path.join(SKIES, f"{t}_{fam}_{ch:03d}.npz")


def load_family(t, fam, nsky=None):
    nsky = NSKY[fam] if nsky is None else nsky
    V, S, B = [], [], []
    for ch in range((nsky + CHUNK - 1) // CHUNK):
        z = np.load(sky_path(t, fam, ch))
        V.append(z["vt"]); S.append(z["code"]); B.append(z["rb"])
    return np.concatenate(V)[:nsky], np.concatenate(S)[:nsky], np.concatenate(B)[:nsky]


# ------------------------------------------------------------------ stability (criteria section 3)
def frac1(m):
    return np.interp(m, [0.6, 0.8], [0.27, 0.46])


def stab(M, s_au, pop=None):
    """probability that a star of mass M in a pair at separation s_au draws a dynamically allowed companion (a < s / 3) at
    the central shape: log10 P_d ~ N(mu_P, sd_P), q flat on [0.1, 1] (64-node midpoint quadrature)."""
    from scipy.stats import norm
    pop = T.pop_of("C") if pop is None else pop
    assert pop["gq"] == 0.0
    q = T.Q_LO + (np.arange(NQ) + 0.5) / NQ * (1 - T.Q_LO)
    a_max = T.STAB * np.asarray(s_au, float)[:, None]
    lpmax = np.log10(365.25) + 0.5 * np.log10(a_max ** 3 / (np.asarray(M, float)[:, None] * (1 + q[None, :])))
    return norm.cdf((lpmax - pop["muP"]) / pop["sdP"]).mean(1)


# ------------------------------------------------------------------ configuration
def setup():
    smp, cfg, edges = P.setup()
    return smp, cfg, edges


def data_x(smp, t, idx):
    """THE DATA'S ln vtilde (selected pairs; NaN where vtilde >= 6).  Called only by pg2_data.py."""
    return P.data_x(smp, t, idx)


def tab(name):
    return os.path.join(TAB, name + ".npy")


# ------------------------------------------------------------------ the row (U+V)
class Row:
    """the U+V pairs with their tables (memory-mapped), groups, template responses and weight inputs."""

    def __init__(self, cfg):
        self.TN = np.load(tab("N_TN"), mmap_mode="r")                 # (n, NG, 3)
        self.CZ = np.load(tab("N_CZ"), mmap_mode="r")                 # (n, NG + 1)
        self.ST = np.load(tab("S_T"), mmap_mode="r")                  # (n, NB, NG, 3)
        self.BT = np.load(tab("B_T"), mmap_mode="r")
        self.SCZ = np.load(tab("S_CZ"), mmap_mode="r")                # (n, NB, NG + 1)
        self.BCZ = np.load(tab("B_CZ"), mmap_mode="r")
        n = self.TN.shape[0]
        self.ST2 = self.ST.reshape(n * NB, NG, 3); self.BT2 = self.BT.reshape(n * NB, NG, 3)
        self.SCZ2 = self.SCZ.reshape(n * NB, NG + 1); self.BCZ2 = self.BCZ.reshape(n * NB, NG + 1)
        self.I = np.load(tab("I"))
        self.cnt = np.load(tab("counts"))                              # (n, 4 states, NB)
        self.aj = np.load(tab("aj"))                                   # (n, 2) frac_j * st_j
        self.b = {k: np.load(tab("b_" + k)) for k in TEMPL}
        self.tags = TAGS
        parts = {k: [] for k in ("cell", "slice", "lg", "s", "d", "ruwe")}
        self.off = {}
        o = 0
        for t in TAGS:
            cf = cfg[t]; ix = cf["idx"]
            self.off[t] = (o, o + len(ix)); o += len(ix)
            parts["cell"].append(cf["cell"]); parts["slice"].append(cf["slice"])
            for k in ("lg", "s", "d", "ruwe"):
                parts[k].append(cf["conf"][k][ix])
        for k, v in parts.items():
            setattr(self, k, np.concatenate(v))
        assert o == n
        self.n = n
        self.E = HK * np.random.default_rng(SEED_J).standard_normal((n, J))
        gq = np.quantile(self.lg, [1 / 3, 2 / 3])
        self.gof_group = (self.s >= 2.0).astype(int) * 3 + np.searchsorted(gq, self.lg, "right")
        self.slices = sorted(set(self.slice.tolist()))
        self.cells = sorted(set(self.cell.tolist()))
        # weight polynomials w_k(f) = c0 + c1 f + c2 f^2 per (pair, bin) for k = 0 (none), 1 (one star), 2 (both)
        cnt = self.cnt.astype(np.float64)
        tot = cnt.sum(2)                                               # (n, 4) all-bin counts per state
        fr = tot / np.maximum(tot.sum(1, keepdims=True), 1e-300)
        c = cnt + fr[:, :, None]                                       # one pseudo-draw per bin, spread by state frequency
        a1, a2 = self.aj[:, 0][:, None], self.aj[:, 1][:, None]
        u = F_T
        P0 = (1 - a1 * u) * (1 - a2 * u)
        P1a = a1 * u * (1 - a2 * u); P1b = (1 - a1 * u) * a2 * u; P2 = a1 * a2 * u * u
        r0 = c[:, 0] / P0
        r1a = np.where(P1a > 0, c[:, 1] / np.where(P1a > 0, P1a, 1), 0.0)
        r1b = np.where(P1b > 0, c[:, 2] / np.where(P1b > 0, P1b, 1), 0.0)
        r2 = np.where(P2 > 0, c[:, 3] / np.where(P2 > 0, P2, 1), 0.0)
        W = np.zeros((n, NB, 3, 3))
        W[:, :, 0, 0] = r0; W[:, :, 0, 1] = -r0 * (a1 + a2); W[:, :, 0, 2] = r0 * a1 * a2
        W[:, :, 1, 1] = r1a * a1 + r1b * a2; W[:, :, 1, 2] = -(r1a + r1b) * a1 * a2
        W[:, :, 2, 2] = r2 * a1 * a2
        self.W = W

    def x_of(self, vt_by_tag, cfg):
        xs = []
        for t in TAGS:
            vt = np.asarray(vt_by_tag[t], float)[cfg[t]["idx"]]
            xs.append(np.where(vt < L.VTCAP, np.log(np.maximum(vt, 1e-30)), np.nan))
        return np.concatenate(xs)

    def sel_of(self, arr_by_tag, cfg):
        return np.concatenate([np.asarray(arr_by_tag[t])[cfg[t]["idx"]] for t in TAGS])


def pis(Wc, f):
    """state probabilities pi (3, m) and their first and second f-derivatives, from coefficients Wc (m, 3, 3)."""
    w = Wc[:, :, 0] + Wc[:, :, 1] * f + Wc[:, :, 2] * f * f
    w1 = Wc[:, :, 1] + 2 * Wc[:, :, 2] * f
    w2 = 2 * Wc[:, :, 2]
    w = np.maximum(w, 0.0)
    S, S1, S2 = w.sum(1, keepdims=True), w1.sum(1, keepdims=True), w2.sum(1, keepdims=True)
    S = np.maximum(S, 1e-300)
    pi = w / S
    d1 = (w1 * S - w * S1) / S ** 2
    d2 = (w2 * S - w * S2) / S ** 2 - 2 * S1 * (w1 * S - w * S1) / S ** 3
    return pi.T, d1.T, d2.T


# ------------------------------------------------------------------ design (DR4PG1's, with this lane's b)
def design(row_b, cell, slc, cells, slices, rung, A):
    b = row_b
    den = 1.0 + A * (b - 1.0)
    cols = [(b - 1.0) / den]
    if rung >= 1:
        for c in cells:
            cols.append((cell == c).astype(float))
    if rung >= 2:
        for s in slices[1:]:
            cols.append((slc == s).astype(float))
    X = np.stack(cols, 1)
    dA = -((b - 1.0) / den) ** 2
    return X, dA


def mu_of(b, cell, slc, cells, slices, rung, th):
    A = th[0]
    mu = np.log(np.maximum(1.0 + A * (b - 1.0), 1e-6))
    k = 1
    if rung >= 1:
        lam = np.asarray(th[k:k + len(cells)]); k += len(cells)
        mu = mu + lam[np.searchsorted(cells, cell)]
    if rung >= 2:
        sl = np.concatenate([[0.0], th[k:k + len(slices) - 1]])
        mu = mu + sl[np.searchsorted(slices, slc)]
    return mu


def floor_d(y):
    with np.errstate(over="ignore"):
        return np.where(y < LN6, np.exp(np.minimum(y, LN6)) / 6.0, 0.0)


def _parts(row, rows, bins, x, mu, f, comp):
    """per-pair jitter averages of ln p and its derivatives in mu and f."""
    y = x[:, None] + row.E[rows] - mu[:, None]
    tv = P._gather(row.TN, rows, y)
    fl = floor_d(y)
    if not comp:
        p = np.maximum((1 - EPS) * tv[..., 0] + EPS * fl, 1e-300)
        p1 = (1 - EPS) * tv[..., 1] + EPS * fl
        p2 = (1 - EPS) * tv[..., 2] + EPS * fl
        r1 = p1 / p
        z = np.zeros(len(rows))
        return np.log(p).mean(1), (-r1).mean(1), (p2 / p - r1 ** 2).mean(1), z, z, z, None
    r2 = rows * NB + bins
    sv = P._gather(row.ST2, r2, y)
    bv = P._gather(row.BT2, r2, y)
    pi, d1, d2 = pis(row.W[rows, bins], f)
    m = [pi[k][:, None] for k in range(3)]
    md = [d1[k][:, None] for k in range(3)]
    mdd = [d2[k][:, None] for k in range(3)]
    comps = (tv, sv, bv)
    mix = [sum(m[k] * comps[k][..., j] for k in range(3)) for j in range(3)]
    p = np.maximum((1 - EPS) * mix[0] + EPS * fl, 1e-300)
    p1 = (1 - EPS) * mix[1] + EPS * fl
    p2 = (1 - EPS) * mix[2] + EPS * fl
    q = (1 - EPS) * sum(md[k] * comps[k][..., 0] for k in range(3))
    q1 = (1 - EPS) * sum(md[k] * comps[k][..., 1] for k in range(3))
    qq = (1 - EPS) * sum(mdd[k] * comps[k][..., 0] for k in range(3))
    r1 = p1 / p; rq = q / p
    lp = np.log(p).mean(1)
    lmu = (-r1).mean(1)
    lmm = (p2 / p - r1 ** 2).mean(1)
    lf = rq.mean(1)
    lff = (qq / p - rq ** 2).mean(1)
    lmf = (-q1 / p + rq * r1).mean(1)
    return lp, lmu, lmm, lf, lff, lmf, pi


class _Sub:
    def __init__(self, row, rows, tmpl):
        self.b = row.b[tmpl][rows]
        self.cell, self.slc = row.cell[rows], row.slice[rows]
        self.cells, self.slices = row.cells, row.slices


def fit(row, x, bins, tmpl, rung="LC", maxit=40):
    """rung 0, 1, 2 (f fixed at 0) or 'LC' (rung 2 plus the companion mixture with f free in [0, F_MAX])."""
    comp = rung == "LC"
    rg = 2 if comp else int(rung)
    ok = np.isfinite(x)
    rows = np.flatnonzero(ok)
    xx = x[ok]; bb = np.asarray(bins)[ok].astype(np.int64)
    sb = _Sub(row, rows, tmpl)
    X0_, _ = design(sb.b, sb.cell, sb.slc, sb.cells, sb.slices, rg, 0.0)
    P0 = X0_.shape[1]
    th = np.zeros(P0)
    f = 0.5 if comp else 0.0

    def ev(th, f):
        mu = mu_of(sb.b, sb.cell, sb.slc, sb.cells, sb.slices, rg, th)
        return _parts(row, rows, bb, xx, mu, f, comp)

    def grad_hess(th, f, r):
        lp, lmu, lmm, lf, lff, lmf, _ = r
        Xs, dA = design(sb.b, sb.cell, sb.slc, sb.cells, sb.slices, rg, th[0])
        g = Xs.T @ lmu
        H = Xs.T @ (Xs * lmm[:, None]); H[0, 0] += np.sum(lmu * dA)
        if comp:
            g = np.concatenate([g, [lf.sum()]])
            Hf = np.zeros((P0 + 1, P0 + 1)); Hf[:P0, :P0] = H
            Hf[:P0, P0] = Hf[P0, :P0] = Xs.T @ lmf
            Hf[P0, P0] = lff.sum()
            H = Hf
        return g, H, Xs

    r = ev(th, f)
    O = r[0].sum()
    conv = False
    for it in range(maxit):
        g, H, _ = grad_hess(th, f, r)
        act = np.ones(len(g), bool)
        if comp and ((f <= 0.0 and g[-1] < 0) or (f >= F_MAX and g[-1] > 0)):
            act[-1] = False
        ga, Ha = g[act], H[np.ix_(act, act)]
        evs = np.linalg.eigvalsh(Ha)
        Hs = Ha if np.all(evs < 0) else Ha - (evs.max() + 1.0) * np.eye(len(ga))
        st = np.zeros(len(g)); st[act] = -np.linalg.solve(Hs, ga)
        lam = 1.0
        while True:
            thn = th + lam * st[:P0]
            fn = float(np.clip(f + lam * st[P0], 0.0, F_MAX)) if comp else 0.0
            rn = ev(thn, fn)
            On = rn[0].sum()
            if On >= O - 1e-9 or lam < 1e-4:
                break
            lam *= 0.5
        dmax = max(np.max(np.abs(thn - th)), abs(fn - f))
        gain = On - O
        th, f, r, O = thn, fn, rn, On
        if dmax < 1e-6 or (it >= 3 and abs(gain) < 1e-5):
            conv = True
            break
    g, H, Xs = grad_hess(th, f, r)
    lp, lmu, lmm, lf, lff, lmf, pi = r
    Sc = Xs * lmu[:, None]
    f_free = comp and (0.0 < f < F_MAX or (f <= 0.0 and g[-1] > 0) or (f >= F_MAX and g[-1] < 0))
    if comp and f_free:
        Sc = np.concatenate([Sc, lf[:, None]], 1)
    else:
        H = H[:P0, :P0]
    Hi = np.linalg.inv(H)
    cov = Hi @ (Sc.T @ Sc) @ Hi
    mu = mu_of(sb.b, sb.cell, sb.slc, sb.cells, sb.slices, rg, th)
    out = dict(A=float(th[0]), sA=float(math.sqrt(max(cov[0, 0], 0.0))), th=th, f=float(f), conv=conv, rows=rows, mu=mu,
               n=len(rows), rung=rung, tmpl=tmpl, O=float(O), bins=bb, f_free=bool(f_free))
    if comp:
        out["sf"] = float(math.sqrt(max(cov[-1, -1], 0.0))) if f_free else 0.0
        out["pi"] = pi
        out["comp_frac"] = float(np.mean(pi[1] + pi[2]))
    return out


# ------------------------------------------------------------------ goodness of fit (DR4PG1's statistic, mixture CDF)
def gof(row, x, res):
    from scipy.stats import chi2
    rows = res["rows"]
    y = x[rows] - res["mu"]
    cN = P.cdf_at(row.CZ, rows, y)
    fl = np.clip(np.exp(np.minimum(y, LN6)) / 6.0, 0, 1)
    if res["rung"] == "LC":
        r2 = rows * NB + res["bins"]
        cS = P.cdf_at(row.SCZ2, r2, y); cB = P.cdf_at(row.BCZ2, r2, y)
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


def bound_l2(row, tmpl):
    X, _ = design(row.b[tmpl], row.cell, row.slice, row.cells, row.slices, 2, 0.0)
    F = X.T @ (X * row.I[:, None])
    return float(math.sqrt(np.linalg.inv(F)[0, 0]))


def jdump(o):
    return P.jdump(o)
