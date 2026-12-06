#!/usr/bin/env python3
"""DR4PG4 library (criteria FROZEN_CRITERIA.md, committed alone first as 452bc3612f).

DR4PG3's estimator (pg3_lib, imported read-only; its tables and skies read in place) with:
- the taper scale tau set by stage A's rule (work/tau.json), the per-pair masses recomputed for it here;
- node tables for the slight-boost template optionally rebuilt from K = 1,024 / 4,096 / K* skies (stage B), in this folder;
- an optional companion-shift factor c (stage C);
- low-memory evaluation: every table is a LazyMap (opened as a memory map for one access and closed again), and the
  likelihood, goodness of fit and bound run over blocks of pairs, so mapped pages do not accumulate in a process.
Nothing here reads a data velocity: the data's vtilde is read only by `data_x`, which only pg4_data.py calls.
POST HOC (the data velocities were seen by DR4PG1), information only. Registered label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import copy, json, math, os, resource
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
WORK = os.path.join(HERE, "work")
TAB4 = os.path.join(WORK, "tables")
SKIES4 = os.path.join(WORK, "skies")
PG3 = os.path.join(ROOT, "closure_2026_12_05", "DR4PG3_planted_density_template")
sys.path.insert(0, PG3)
import pg3_lib as R  # noqa: E402  (read-only)
sys.path.pop(0)
Q, P, D, T, PZ = R.Q, R.P, R.D, R.T, R.PZ
HDR = R.HDR
TAGS, TM = R.TAGS, R.TM
X0, DX, NG, XGRID, LN6, EPS, NB = R.X0, R.DX, R.NG, R.XGRID, R.LN6, R.EPS, R.NB
NODES, K0, TEMPL, FLOOR, TP6G = R.NODES, R.K0, R.TEMPL, R.FLOOR, R.TP6G
TAU_GRID = [0.01, 0.003, 0.001, 0.0003, 0.0001]
KSKY = [1024, 2048, 4096]
KSTAR_GRID = [4096, 8192, 16384]
C_GRID = [1.0, 0.75, 0.5, 0.25, 0.0]
BLOCK = 6000
SEED0 = 43_000_000_000
FAMID = {"NR": 1, "C": 2, "HI": 3, "LO": 4}
for _i, _t in enumerate(TM):
    FAMID["P_" + _t] = 10 + _i
    FAMID["TC_" + _t] = 20 + _i
    FAMID["K8m_" + _t] = 30 + _i
    FAMID["K8f_" + _t] = 40 + _i
NSKY = {"NR": 200, "C": 60, "HI": 30, "LO": 30}
for _t in TM:
    NSKY["P_" + _t] = 100; NSKY["TC_" + _t] = 60; NSKY["K8m_" + _t] = 100; NSKY["K8f_" + _t] = 100
CHUNK = 64


def rss_gb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9      # macOS: bytes


def a_true(fam):
    return R.a_true(fam)


# ------------------------------------------------------------------ frozen choices made by stages A-C
def frozen():
    fn = os.path.join(HERE, "pg4_frozen.json")
    return json.load(open(fn)) if os.path.exists(fn) else {}


# ------------------------------------------------------------------ lazy memory maps
class LazyMap:
    """a .npy table opened as a read-only memory map for each access and closed after it (optionally reshaped)."""

    def __init__(self, path, shape=None):
        self.path, self.rshape = path, shape
        a = np.load(path, mmap_mode="r")
        self.shape = a.shape if shape is None else shape
        self.dtype = a.dtype
        del a

    def _open(self):
        a = np.load(self.path, mmap_mode="r")
        return a if self.rshape is None else a.reshape(self.rshape)

    def __getitem__(self, idx):
        a = self._open()
        out = np.array(a[idx])
        del a
        return out

    def __array__(self, dtype=None, copy=None):
        return self._open()

    def take(self, idx, rows=1500):
        """np.take along axis 0, in blocks of index rows, the map reopened per block (bounded resident pages)."""
        idx = np.asarray(idx)
        parts = []
        for i0 in range(0, idx.shape[0], rows):
            a = self._open()
            parts.append(np.take(a, idx[i0:i0 + rows], axis=0))
            del a
        return np.concatenate(parts) if parts else np.take(self._open(), idx, axis=0)


def pg2_tab(name):
    return Q.tab(name)


def tab4(tm, name, K):
    return os.path.join(TAB4, f"{tm}_K{K}_{name}.npy")


def node_tab(tm, name, K):
    """NA / NCZ for template tm from K skies: DR4PG3's (K = 2048) or this lane's."""
    return R.tab(tm, name) if K == 2048 else tab4(tm, name, K)


# ------------------------------------------------------------------ the row
class Row4:
    """DR4PG3's Row3 without resident tables: LazyMaps for NA / NCZ and DR4PG2's companion tables; masses for tau; shifts x c."""

    def __init__(self, cfg, tm, base, tau, K=2048, cfac=1.0):
        self.base = base
        b = base
        self.tm, self.nodes, self.tau, self.K, self.cfac = tm, NODES[tm], float(tau), int(K), float(cfac)
        n = b.n
        self.n = n
        self.NA = LazyMap(node_tab(tm, "NA", K))
        ncz = node_tab(tm, "NCZ", K)
        self.NCZ = LazyMap(ncz) if os.path.exists(ncz) else None
        self.ST2 = LazyMap(pg2_tab("S_T"), (n * NB, NG, 3)); self.BT2 = LazyMap(pg2_tab("B_T"), (n * NB, NG, 3))
        self.SCZ2 = LazyMap(pg2_tab("S_CZ"), (n * NB, NG + 1)); self.BCZ2 = LazyMap(pg2_tab("B_CZ"), (n * NB, NG + 1))
        self.E, self.W = b.E, b.W
        self.cell, self.slice, self.cells, self.slices = b.cell, b.slice, b.cells, b.slices
        self.gof_group = b.gof_group
        DEL = np.load(R.tab(tm, "DEL"))
        DEL[:, :, 1:] *= self.cfac
        self.DEL = DEL
        self.MN = masses(self)

    def x_of(self, vt_by_tag, cfg):
        return self.base.x_of(vt_by_tag, cfg)

    def sel_of(self, arr_by_tag, cfg):
        return self.base.sel_of(arr_by_tag, cfg)


def masses(row):
    """D1 masses at this lane's tau: M_k = integral below ln 6 of s (N_k - N-bar) dx (blocks; cached in work/)."""
    fn = os.path.join(TAB4, f"{row.tm}_K{row.K}_tau{row.tau:g}_MN.npy")
    if os.path.exists(fn):
        return np.load(fn)
    below = XGRID < LN6
    MN = np.zeros((row.n, len(row.nodes)))
    for i0 in range(0, row.n, 2000):
        i1 = min(row.n, i0 + 2000)
        t = row.NA[i0:i1, :, :, 0].astype(np.float64)
        nb = t.mean(2, keepdims=True)
        MN[i0:i1] = (((nb / (nb + row.tau)) * (t - nb)) * below[None, :, None]).sum(1) * DX
    os.makedirs(TAB4, exist_ok=True)
    tmp = fn[:-4] + ".tmp.npy"
    np.save(tmp, MN); os.replace(tmp, fn)
    return MN


# ------------------------------------------------------------------ blocked likelihood (DR4PG3's _parts, per block of pairs)
_parts_pg3 = R._parts


def _parts_blocked(row, rows, bins, x, mu, A, f, comp):
    R.TAU = row.tau
    outs = []
    for i0 in range(0, len(rows), BLOCK):
        sl = slice(i0, min(len(rows), i0 + BLOCK))
        outs.append(_parts_pg3(row, rows[sl], bins[sl], x[sl], mu[sl], A, f, comp))
    res = {}
    for k in outs[0]:
        if k == "pi":
            res[k] = None if outs[0][k] is None else np.concatenate([o[k] for o in outs], 1)
        else:
            res[k] = np.concatenate([o[k] for o in outs])
    return res


R._parts = _parts_blocked


def fit(row, x, bins, rung="LC"):
    R.TAU = row.tau
    return R.fit(row, x, bins, rung)


def gof(row, x, res):
    """DR4PG3's goodness of fit, computed over blocks of pairs."""
    from scipy.stats import chi2
    rows = res["rows"]
    w, _, _ = R.cr_weights(row.nodes, res["A"])
    u_all = np.empty(len(rows))
    for i0 in range(0, len(rows), BLOCK):
        sl = slice(i0, min(len(rows), i0 + BLOCK))
        rr = rows[sl]
        y = x[rr] - res["mu"][sl]
        cN = R._cdf(lambda ii: np.asarray(row.NCZ[rr, ii], np.float64) @ w, y)
        fl = np.clip(np.exp(np.minimum(y, LN6)) / 6.0, 0, 1)
        if res["rung"] == "LC":
            r2 = rr * NB + res["bins"][sl]
            Dl = row.DEL[rr]
            cS = R._cdf(lambda ii: np.asarray(row.SCZ2[r2, ii], np.float64), y - Dl[:, :, 1] @ w, LN6 - Dl[:, :, 1] @ w)
            cB = R._cdf(lambda ii: np.asarray(row.BCZ2[r2, ii], np.float64), y - Dl[:, :, 2] @ w, LN6 - Dl[:, :, 2] @ w)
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


def bound_l2(row):
    R.TAU = row.tau
    return R.bound_l2(row)


# ------------------------------------------------------------------ skies
def sky_seed4(t, fam, k):
    return SEED0 + FAMID[fam] * 10_000_000 + TAGS.index(t) * 1_000_000 + k


def family_pop(fam):
    if fam in ("NR",) or fam.startswith("P_") or fam.startswith("K8"):
        return T.pop_of("TW0")
    if fam == "C" or fam.startswith("TC_"):
        return T.pop_of("C")
    return T.pop_of(fam)


def make_sky4(GLs, t, fam, k):
    seed = sky_seed4(t, fam, k)
    base = PZ.base_draws(GLs, seed)
    srng = np.random.default_rng([seed, 77, 0])
    crng = np.random.default_rng([seed, 800 + FAMID[fam]])
    tm = fam.split("_", 1)[1] if "_" in fam else None
    tmpl = TEMPL[tm] if tm else None
    o, st, u = R.sky_cx_A(GLs, base, srng, *PZ.WIN[t], pop=family_pop(fam), crng=crng, tmpl=tmpl,
                          A=(a_true(fam) if tm else 1.0))
    code = st["has1"].astype(np.int8) + 2 * st["has2"].astype(np.int8)
    return np.asarray(o["vt"], np.float32), code, Q.ruwe_bin(st["ruwe_max"]), int(u)


def sky4_path(t, fam, ch):
    return os.path.join(SKIES4, f"{t}_{fam}_{ch:03d}.npz")


def load_rows(t, fam, k0, k1, source="fresh"):
    """vt and RUWE bins of skies k0..k1-1 of a family. source 'fresh' = this lane's grading skies; 'old' = DR4PG2 /
    DR4PG3 skies (stages A-C only)."""
    if source == "old":
        if fam.startswith("K8") or fam.startswith("TC_"):
            V, C, B = R.load_family(t, fam)
        else:
            V, C, B = Q.load_family(t, fam, {"NR": 200, "C": 60}.get(fam, 100 if fam.startswith("P_") else 30))
        return V[k0:k1], B[k0:k1]
    V, B = [], []
    for ch in range(k0 // CHUNK, (k1 - 1) // CHUNK + 1):
        z = np.load(sky4_path(t, fam, ch))
        lo = ch * CHUNK
        a, b_ = max(k0, lo) - lo, min(k1, lo + z["vt"].shape[0]) - lo
        V.append(z["vt"][a:b_]); B.append(z["rb"][a:b_])
    return np.concatenate(V), np.concatenate(B)


def xb(base, cfg, fam, k0, k1, plant=None, source="fresh", kd=None):
    """per sky: (x, bins) on the U+V row."""
    VB = {t: load_rows(t, fam, k0, k1, source) for t in TAGS}
    out = []
    for j in range(k1 - k0):
        vt, rb = {}, {}
        for t in TAGS:
            v = VB[t][0][j].astype(np.float64)
            if plant == "trend":
                v = v * (1.0 + kd * cfg[t]["conf"]["d"])
            elif plant == "mass":
                v = v * 1.05 ** -0.5
            vt[t] = v; rb[t] = VB[t][1][j]
        out.append((base.x_of(vt, cfg), base.sel_of(rb, cfg)))
    return out


def setup():
    """the record's loader (about 2.5 GB resident): used only by pg4_prep.py and pg4_data.py."""
    return Q.setup()


_GLS = {}


def light_cfg():
    """the light pair configuration written by pg4_prep.py (no loader, no velocity)."""
    import pickle
    with open(os.path.join(WORK, "prep", "cfg.pkl"), "rb") as fh:
        return pickle.load(fh)


def gls(t):
    """per-sample sky inputs written by pg4_prep.py (loaded on first use in a process)."""
    import pickle
    if t not in _GLS:
        _GLS.clear()                     # one sample's sky inputs at a time (resident memory)
        import gc
        gc.collect()
        with open(os.path.join(WORK, "prep", f"GLs_{t}.pkl"), "rb") as fh:
            _GLS[t] = pickle.load(fh)
    return _GLS[t]


def data_x(smp, t, idx):
    """THE DATA'S ln vtilde (selected pairs; NaN where vtilde >= 6).  Called only by pg4_data.py."""
    return Q.data_x(smp, t, idx)


def jdump(o):
    return Q.jdump(o)
