"""DR4RVV1 library (criteria FROZEN_CRITERIA.md, committed alone first as ac219a7d95).

Reuse, read only: DR4TIA1's tia1_lib (the registered pipeline's byte copy, sha256-checked at import; conditioned Newtonian
skies; companion populations; the fit). This lane's Sky subclass keeps each injected companion's orbital elements so its
radial-velocity curve can be sampled at RVS transits; it is installed as tia1_lib.Sky in this process only (no file of
DR4TIA1 is edited), so tia1_lib.run_sky runs unchanged around it. The per-star statistic (criteria section 2) is defined
here once and used by the forecast and by rvv1_score.py alike.
Information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings whatever this lane reads.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import json, math, os
import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
TIA1 = os.path.join(ROOT, "closure_2026_12_05/DR4TIA1_blind_triple_injection_audit")
sys.path.insert(0, TIA1)
import tia1_lib as L  # noqa: E402  (read only)
sys.path.pop(0)
WORK = os.path.join(HERE, "work")
HDR = L.HDR
N_MIN, SPAN_MIN, P_CHI2, Z_TREND, RANGE_Q = 5, 2.0, 0.01, 4.0, 0.995
T_SPAN = 66.0 / 12.0
CASES = {"low": (12.0, 1.5), "central": (23.0, 1.0), "high": (40.0, 0.67)}   # (mean transits, error scale k)
RANGE_SEED = 20261205800
DROP_SEED = 20261205801
CRITERIA_COMMIT = "ac219a7d95"


# ---------------------------------------------------------------- on-disk proxies
def grvs_est(G, bp_rp):
    return G - np.clip(0.6 * np.nan_to_num(bp_rp, nan=1.0) + 0.1, 0.0, 1.6)


def sigma_ep(grvs, k=1.0):
    """PROVISIONAL per-transit RV error (km/s) against G_RVS."""
    return k * (0.5 + 2.5 * 10 ** (0.4 * (grvs - 12.0)))


def load_sample_rv():
    """tia1_lib's sample plus bp_rp and the eligibility proxy (combined RV present and G_RVS_est < 14)."""
    S = L.load_sample()
    A = np.load(os.path.join(L.EXT, "stage_A.npz"))
    sid = A["source_id"]; o = np.argsort(sid)
    k = o[np.searchsorted(sid[o], S["st"]["source_id"])]
    S["st"]["bp_rp"] = np.asarray(A["bp_rp"][k], float)
    del A
    S["st"]["grvs"] = grvs_est(S["st"]["phot_g_mean_mag"], S["st"]["bp_rp"])
    S["st"]["elig"] = S["st"]["has_rv"] & (S["st"]["grvs"] < 14.0)
    return S


# ---------------------------------------------------------------- the N-calibrated range table (criteria L3)
def range_table(nmax=120):
    path = os.path.join(HERE, "rvv1_range_table.json")
    if os.path.exists(path):
        d = json.load(open(path))
        return {int(k): v for k, v in d["q995"].items()}
    rng = np.random.default_rng(RANGE_SEED)
    out = {}
    for n in range(N_MIN, nmax + 1):
        r = np.empty(200_000)
        for c in range(0, 200_000, 20_000):
            x = rng.standard_normal((20_000, n))
            r[c:c + 20_000] = x.max(1) - x.min(1)
        out[n] = float(np.quantile(r, RANGE_Q))
    json.dump({"note": "99.5 % range of N standard normals, 200,000 draws per N, seed 20261205800", "q995": out}, open(path, "w"), indent=0)
    return out


_RT = {}


def _drop_stats(x):
    """x (draws, N) standard normals: drop the most deviant from the mean (unit errors), return chi2 and range of the rest."""
    m = x.mean(1, keepdims=True)
    j = np.argmax(np.abs(x - m), 1)
    keep = np.ones_like(x, bool); keep[np.arange(len(x)), j] = False
    y = x[keep].reshape(len(x), x.shape[1] - 1)
    chi2 = ((y - y.mean(1, keepdims=True)) ** 2).sum(1)
    return chi2, y.max(1) - y.min(1)


def drop_table(nmax=120):
    """D2: 99 % of the dropped-one chi2 and 99.5 % of the dropped-one range, N = 6..nmax (200,000 draws each)."""
    path = os.path.join(HERE, "rvv1_drop_table.json")
    if os.path.exists(path):
        d = json.load(open(path))
        return {int(k): v for k, v in d["chi2_q99"].items()}, {int(k): v for k, v in d["range_q995"].items()}
    rng = np.random.default_rng(DROP_SEED)
    qc, qr = {}, {}
    for n in range(6, nmax + 1):
        c = np.empty(200_000); r = np.empty(200_000)
        for k in range(0, 200_000, 20_000):
            c[k:k + 20_000], r[k:k + 20_000] = _drop_stats(rng.standard_normal((20_000, n)))
        qc[n] = float(np.quantile(c, 0.99)); qr[n] = float(np.quantile(r, 0.995))
    json.dump({"note": "D2: dropped-one statistics of N standard normals, 200,000 draws per N, seed 20261205801",
               "chi2_q99": qc, "range_q995": qr}, open(path, "w"), indent=0)
    return qc, qr


_DT = {}


def drop_lines(n):
    if not _DT:
        qc, qr = drop_table(); _DT["c"], _DT["r"] = qc, qr
    m = min(int(n), max(_DT["c"]))
    return _DT["c"][m], _DT["r"][m]


def range_line(n):
    if not _RT:
        _RT.update(range_table())
    return _RT[min(int(n), max(_RT))]


# ---------------------------------------------------------------- the per-star statistic (criteria section 2)
def star_test(t, v, e, f=1.0, double=False, n_invalid_scatter=0, n_all=None):
    """t (yr), v, e (km/s) of VALID transits. Returns dict(status in {'NE', 'PASS', 'FAIL'}, lines...)."""
    t, v, e = (np.asarray(x, float) for x in (t, v, e))
    n = len(t)
    n_all = n if n_all is None else n_all
    out = dict(n=n, l1=False, l2=False, l3=False, dl=bool(double), chi2=np.nan, p=np.nan, ztr=np.nan, R=np.nan)
    if n_all >= N_MIN and n_invalid_scatter >= 0.5 * n_all:
        out["status"] = "FAIL"; out["why"] = "invalid-scatter"
        return out
    if n < N_MIN or (t.max() - t.min()) < SPAN_MIN:
        out["status"] = "NE"
        return out
    ee = f * e
    w = 1.0 / ee ** 2
    vb = np.sum(w * v) / np.sum(w)
    chi2_raw = float(np.sum((v - vb) ** 2 * w))         # all valid transits, dof N - 1 (used by the C1 calibration)
    dropped = False
    if n >= 6:                                   # D2: drop the single most deviant transit
        j = int(np.argmax(np.abs(v - vb) / ee))
        keep = np.arange(n) != j
        t, v, ee = t[keep], v[keep], ee[keep]
        w = 1.0 / ee ** 2
        vb = np.sum(w * v) / np.sum(w)
        dropped = True
    nk = len(t)
    chi2 = float(np.sum((v - vb) ** 2 * w))
    if dropped:
        c99, r995 = drop_lines(n)
        p = 0.0 if chi2 > c99 else 1.0           # line form: fails iff chi2 > 99 % of the dropped-one null
        rline = r995
    else:
        p = float(stats.chi2.sf(chi2, n - 1))
        rline = range_line(n)
    X = np.stack([np.ones(nk), t - t.mean()], 1)
    A = X.T @ (X * w[:, None])
    cov = np.linalg.inv(A)
    b = cov @ (X.T @ (w * v))
    ztr = float(abs(b[1]) / math.sqrt(cov[1, 1]))
    z = (v - vb) / ee
    R = float(z.max() - z.min())
    out.update(chi2=chi2, p=p, ztr=ztr, R=R, l1=p < P_CHI2, l2=ztr > Z_TREND, l3=R > rline, dropped=dropped, chi2_raw=chi2_raw)
    out["status"] = "FAIL" if (out["l1"] or out["l2"] or out["l3"] or out["dl"]) else "PASS"
    return out


def pair_labels(status1, status2):
    """QUIET / ACTIVE / NE per pair from the two stars' statuses."""
    s1, s2 = np.asarray(status1), np.asarray(status2)
    lab = np.full(len(s1), "NE", dtype=object)
    lab[(s1 == "FAIL") | (s2 == "FAIL")] = "ACTIVE"
    lab[(s1 == "PASS") & (s2 == "PASS")] = "QUIET"
    return lab


def calibrate(chi2, dof, grvs):
    """C1 (chi2 of ALL valid transits, dof N - 1; the median is robust to a rare spurious transit):
    f_b^2 = median(chi2 / dof) / median of chi2_dof / dof, per 1-mag G_RVS bin (bins from 4 to 14)."""
    chi2, dof, grvs = (np.asarray(x, float) for x in (chi2, dof, grvs))
    edges = np.arange(4.0, 15.0, 1.0)
    out = []
    for lo in edges[:-1]:
        m = (grvs >= lo) & (grvs < lo + 1)
        if m.sum() < 10:
            out.append([float(lo), float(lo + 1), 1.0, int(m.sum())]); continue
        ratio = np.median(chi2[m] / dof[m]) / np.median(stats.chi2.median(dof[m]) / dof[m])
        out.append([float(lo), float(lo + 1), float(math.sqrt(max(ratio, 1e-6))), int(m.sum())])
    return out


def f_of(cal, grvs):
    f = np.ones(len(grvs))
    for lo, hi, fb, _ in cal:
        f[(grvs >= lo) & (grvs < hi)] = fb
    return f


# ---------------------------------------------------------------- companion elements kept (Sky subclass)
class SkyRV(L.Sky):
    """tia1_lib.Sky with each star's companion elements kept (same random calls in the same order as tia1_lib.star_state:
    T.draw_companions is called by star_state itself; the elements are recovered by re-drawing them from a COPY of the
    stream state taken before the call, so the sky is bit-identical to DR4TIA1's for the same seed)."""

    def _comp(self, idx):
        c, st, n = self.S["c"], self.S["st"], self.S["n"]
        s_au = c["sep_kAU"][idx] * 1e3
        d = c["d_pc"][idx]
        res = []
        for Mv, Gv in ((c["M1_msun"][idx], st["phot_g_mean_mag"][idx]), (c["M2_msun"][idx], st["phot_g_mean_mag"][n + idx])):
            el = None
            if self.pop is not None:
                snap = np.random.default_rng(); snap.bit_generator.state = self.crng.bit_generator.state
                Cd = L.T.draw_companions(Mv, s_au, snap, self.pop)
                el = {k: Cd[k] for k in ("has", "q", "Pyr", "a", "e", "ci", "Om", "om", "M0")}
            r = L.star_state(Mv, Gv, d, s_au, self.crng, self.pop)
            if el is not None:
                # light-weighted factor (beta - B; -B if resolved), as star_state forms it
                MGv = Gv - 5 * np.log10(d / 10.0)
                MGc = L.H4.mg_of_mass_ext(el["q"] * Mv)
                lr = np.where(np.isfinite(MGc), 10 ** (-0.4 * (MGc - MGv)), 0.0)
                beta = lr / (1 + lr); Bf = el["q"] / (1 + el["q"])
                el["fac"] = np.where(r["res"], -Bf, beta - Bf)
                for k2 in el:
                    r["el_" + k2] = el[k2]
            res.append(r)
        return res[0], res[1]

    def redraw(self, todo):
        n = self.S["n"]
        self.oi[todo] = L.nz.draw_orbits(self.pool, self.S["c"]["sep_kAU"][todo], self.brng)
        both = np.r_[todo, n + todo]
        self.z[both] = self.brng.standard_normal((len(both), 3))
        self.zv[todo] = self.brng.standard_normal((len(todo), 3))
        self.zr[both] = self.brng.standard_normal(len(both))
        self.zrv[both] = self.brng.standard_normal(len(both))
        r1, r2 = self._comp(todo)
        for k in r1:
            if k not in self.cs[0]:
                continue
            self.cs[0][k][todo] = r1[k]; self.cs[1][k][todo] = r2[k]


def rv_curve(el, i, t):
    """line-of-sight velocity (km/s) of star i's light centre at times t (yr), from its companion's elements."""
    e, ci, om, M0, Pyr, a, fac = (el[k][i] for k in ("e", "ci", "om", "M0", "Pyr", "a", "fac"))
    si = math.sqrt(max(1 - ci ** 2, 0.0))
    Mm = M0 + 2 * np.pi * t / Pyr
    E = Mm + e * np.sin(Mm)
    for _ in range(40):
        E = E - (E - e * np.sin(E) - Mm) / (1 - e * np.cos(E))
    Ed = (2 * np.pi / Pyr) / (1 - e * np.cos(E))
    vz = math.sin(om) * si * (-np.sin(E) * Ed) + math.cos(om) * si * (math.sqrt(1 - e ** 2) * np.cos(E) * Ed)
    return vz * 4.74047 * a * fac


def mock_epochs(sky, rng, case, grvs_mock, elig):
    """per star of the sky: transit times, values, errors (None if not eligible). Values = companion curve + noise
    (the constant systemic RV is omitted: the statistic is invariant to it)."""
    mean_n, k = CASES[case]
    n2 = len(elig)
    cs = L.cat_star(*[{kk: v for kk, v in r.items()} for r in sky.cs])
    has = cs["has"]
    el = {k2[3:]: cs[k2] for k2 in cs if k2.startswith("el_")} if any(k2.startswith("el_") for k2 in cs) else None
    out = []
    for j in range(n2):
        nt = int(rng.poisson(mean_n))
        t = rng.uniform(0, T_SPAN, nt)
        e = np.full(nt, sigma_ep(grvs_mock[j], k))
        v = e * rng.standard_normal(nt)
        if not elig[j]:
            out.append(None); continue
        if has[j] and el is not None and nt > 0:
            v = v + rv_curve(el, j, t)
        out.append((t, v, e))
    return out
