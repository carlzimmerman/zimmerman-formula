#!/usr/bin/env python3
"""CUT2: is the 5.11 meV lab floor of CUT1's window superseded by the torque response of LVUV1's static kernel?

Charter FROZEN_CRITERIA.md and ADDENDUM_A1.md (C2 node counts), both committed alone before this script. Own code in SI
units; the lab note's scripts are not imported. Blocks: stat (C0, C5, marker, variants V1-V7), C4 (quadrature), C3 (calibration against the published 38.6 um
limit), C1 (kernel from LVUV1's full 10-field matrix), C2 (extended bodies against a real-space sum), C6 (window from
CUT1's pinned results). Information only; frozen v3s kappa = 1/2 FITTED; footings computed separately, never pooled.

  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice -n 10 python3 -B cut2_lab_floor.py [--mutate M1|M2|M3] [--smoke DIR]

--smoke DIR: crash test on reduced grids, outputs written to DIR; never graded.
"""
import hashlib
import json
import os
import sys
import time

import numpy as np
from scipy.optimize import brentq, minimize_scalar, nnls
from scipy.special import jv

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = sys.argv[sys.argv.index("--mutate") + 1] if "--mutate" in sys.argv else None
SMOKE = sys.argv[sys.argv.index("--smoke") + 1] if "--smoke" in sys.argv else None
assert MUT in (None, "M1", "M2", "M3")
TAG = f"_MUTATE_{MUT}" if MUT else ""
OUTDIR = SMOKE if SMOKE else HERE
OUTF = os.path.join(OUTDIR, f"cut2_lab_floor{TAG}.out")
JSONF = os.path.join(OUTDIR, f"cut2_results{TAG}.json")

PINS = {
    "closure_2026_12_20/CHER_independent/lab/Lee.txt": "1bf830d4df70973fc8d0d543181944a22d01f4f4b4903cb93b8c3ef2a144eb2b",
    "closure_2026_12_19/CUT1_uv_cutoff_cherenkov/cut1_results.json": "1c51f9b704b9c07b1494ecd8cf38cf8148802d861ba817afdf6c161f78627eee",
    "closure_2026_12_19/LVUV1_lorentz_violating_uv/lvuv1_uv.py": "012809922be7caaf2d947a5bee7b060cfd236ae4fc585f8ca3d511a6657a1af1",
    "covariant_push_2026_10_22/C5_health/c5_health.py": "41ee4792337db3154239e6f002a83aeebce2859607e80a13541115c3dcb0a5e4",
}
for rel, want in PINS.items():
    got = hashlib.sha256(open(os.path.join(ROOT, rel), "rb").read()).hexdigest()
    assert got == want, f"pinned input changed: {rel}"

G_SI = 6.67430e-11            # m^3 kg^-1 s^-2
HBARC = 1.973269804e-7        # eV m
LAM_OLD = 5.1121e-3           # eV, hbar c / 38.6 um
LEE_LIMIT = 38.6e-6           # m
LAM_REF = 12.25e-3            # eV, the lab note's scan cell
DEG = np.pi / 180
FOOT = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
G_LAB = 9.80665

T0_ = time.time()
lines, checks, res = [], [], {"mutate": MUT, "smoke": bool(SMOKE)}


def log(s):
    print(s, flush=True)
    lines.append(s)


def check(cid, ok, val, thr):
    checks.append({"id": cid, "pass": bool(ok), "value": str(val), "threshold": thr})
    log(f"{cid} {'PASS' if ok else 'FAIL'}  {val}  [{thr}]")


# ============================================================================ kernel
def pole_list():
    """upper-half-plane roots q of D(q) = 1 - q^4/2 + 3 q^8/2; mass z = -i q, weight w = 2 (1 - 3 q^4) / (q D'(q))."""
    out = []
    for sgn in (+1, -1):
        q0 = ((1 + sgn * 1j * np.sqrt(23)) / 6) ** 0.25
        for m in range(4):
            q = q0 * 1j ** m
            if q.imag > 0:
                out.append((-1j * q, 2 * (1 - 3 * q ** 4) / (-2 * q ** 4 + 12 * q ** 8)))
    return out


POLES = pole_list()
assert len(POLES) == 4 and abs(1 + sum(w for _, w in POLES)) < 1e-12
POLES_HALF = [(z, w) for z, w in POLES if z.imag < 0]        # one of each conjugate pair
assert len(POLES_HALF) == 2


def kernel_ratio(d, lam_ev):
    """V / V_Newton at distance d (m): 1 + sum_j w_j exp(-z_j Lambda d / hbar c), real."""
    mu = lam_ev / HBARC
    return 1 + sum(2 * (w * np.exp(-z * mu * d)).real for z, w in POLES_HALF)


# ============================================================================ torque of wedge patterns (Fourier-Bessel)
def gl(a, b, n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (a + b) / 2 + (b - a) / 2 * x, (b - a) / 2 * w


def radial_form(n, k, ri, ro, npan, nord=16, chunk=400):
    """2/(ro^2 - ri^2) * int_ri^ro r J_n(k r) dr by Gauss-Legendre panels in r."""
    edges = np.linspace(ri, ro, npan + 1)
    r = np.concatenate([gl(edges[i], edges[i + 1], nord)[0] for i in range(npan)])
    wr = np.concatenate([gl(edges[i], edges[i + 1], nord)[1] for i in range(npan)])
    out = np.empty_like(k)
    for i in range(0, len(k), chunk):
        kk = k[i:i + chunk]
        out[i:i + chunk] = (jv(n, np.outer(kk, r)) * (r * wr)[None, :]).sum(1)
    return 2 * out / (ro ** 2 - ri ** 2)


def sinc(u):
    return np.sinc(u / np.pi)


class Pattern:
    """specs: list of (n, body1, body2, npan); body = (M kg, r_i m, r_o m, beta rad, h m). thin=True is mutation M2."""

    def __init__(self, specs, dk, kmax, thin=False):
        self.k = np.arange(dk / 2, kmax, dk)
        self.dk, self.thin = dk, thin
        self.pre = []
        for n, (M1, a1, b1, be1, h1), (M2, a2, b2, be2, h2), npan in specs:
            f1 = sinc(n * be1 / 2) * radial_form(n, self.k, a1, b1, npan)
            f2 = sinc(n * be2 / 2) * radial_form(n, self.k, a2, b2, npan)
            self.pre.append((2 * n * G_SI * M1 * M2 * f1 * f2, h1, h2))

    def torque(self, s, m=0.0):
        """amplitudes (N m) per harmonic for the pair potential -G m1 m2 exp(-m r)/r; returns T, dT/ds, complex (n_s, n_h)."""
        k = self.k
        p = np.sqrt(k * k + complex(m) ** 2)
        with np.errstate(all="ignore"):
            E = np.exp(-np.outer(s, p))
            T, dT = [], []
            for pre, h1, h2 in self.pre:
                B = 1.0 if self.thin else (-np.expm1(-p * h1)) / (p * h1) * (-np.expm1(-p * h2)) / (p * h2)
                a = pre * (k / p) * B * self.dk
                T.append(E @ a)
                dT.append(E @ (-p * a))
        T, dT = np.array(T).T, np.array(dT).T
        assert np.isfinite(T).all() and np.isfinite(dT).all()
        return T, dT

    def newton(self, s):
        T, dT = self.torque(s, 0.0)
        return T.real, dT.real

    def fourpole(self, s, lam_ev):
        T, dT = self.newton(s)
        T, dT = T.copy(), dT.copy()
        for z, w in POLES_HALF:
            Tm, dm = self.torque(s, z * lam_ev / HBARC)
            T += 2 * (w * Tm).real
            dT += 2 * (w * dm).real
        return T, dT

    def yukawa(self, s, alpha, lam_m):
        T0, d0 = self.newton(s)
        Tm, dm = self.torque(s, 1.0 / lam_m)
        return T0 + alpha * Tm.real, d0 + alpha * dm.real


LEE_INNER = [(0.65749e-3, 13.0032e-3, 22.9971e-3, 1.4915 * DEG, 54.33e-6),
             (1.19856e-3, 13.0046e-3, 22.9980e-3, 1.4895 * DEG, 98.58e-6)]
LEE_OUTER = [(0.22402e-3, 23.5052e-3, 25.9983e-3, 9.9809 * DEG, 54.13e-6),
             (0.40955e-3, 23.5062e-3, 25.9997e-3, 9.9837 * DEG, 98.62e-6)]


def lee_pattern(dk, kmax, pan_in, pan_out):
    return Pattern([(120, *LEE_INNER, pan_in), (18, *LEE_OUTER, pan_out), (54, *LEE_OUTER, pan_out)], dk, kmax)


# ============================================================================ statistic
def weights(dy, ds, g):
    c = dy.shape[1]
    C = dy[:, :, None] ** 2 * np.eye(c)[None] + ds[:, None, None] ** 2 * g[:, :, None] * g[:, None, :]
    return np.linalg.inv(C)


def fit(T, y, W):
    """amplitude per column free and >= 0; returns chi2, A."""
    N = np.einsum("ia,iab,ib->ab", T, W, T)
    b = np.einsum("ia,iab,ib->a", T, W, y)
    A = np.linalg.solve(N, b)
    if (A < 0).any():
        Lc = np.linalg.cholesky(W)
        X = np.einsum("iba,ib->iab", Lc, T).reshape(-1, T.shape[1])          # rows: L_i^T diag(T_i)
        yy = np.einsum("iba,ib->ia", Lc, y).ravel()
        A = nnls(X, yy)[0]
    r = y - T * A
    return float(np.einsum("ia,iab,ib->", r, W, r)), A


class Stat:
    """Delta chi2 of a kernel against Newton. tor(L) -> (T, dT) on all 95 gaps (already shifted if shift != 0)."""

    def __init__(self, newton, tor, data, rows=None, cols=(0, 1, 2), ds_scale=1.0, selfcons=False):
        s, ds, y, dy = data
        self.rows = np.arange(len(s)) if rows is None else np.nonzero(rows)[0]
        self.cols = list(cols)
        self.ds = ds[self.rows] * ds_scale
        self.y = y[np.ix_(self.rows, self.cols)]
        self.dy = dy[np.ix_(self.rows, self.cols)]
        self.tor, self.selfcons = tor, selfcons
        self.T0, self.d0 = (a[np.ix_(self.rows, self.cols)] for a in newton)
        A0 = (self.T0 * self.y / self.dy ** 2).sum(0) / ((self.T0 / self.dy) ** 2).sum(0)
        self.W = weights(self.dy, self.ds, self.d0 * A0)
        self.null, self.amp0 = self.chi(self.T0, self.d0)

    def chi(self, T, dT):
        c, A = fit(T, self.y, self.W)
        if self.selfcons:
            for _ in range(4):
                c, A = fit(T, self.y, weights(self.dy, self.ds, dT * A))
        return c, A

    def delta(self, L):
        T, dT = self.tor(L)
        return self.chi(T[np.ix_(self.rows, self.cols)], dT[np.ix_(self.rows, self.cols)])[0] - self.null


def scan_marker(st, grid, thr_abs=4.0, from_min=None):
    d = np.array([st.delta(L) for L in grid])
    thr = thr_abs if from_min is None else from_min + d.min()
    above = d >= thr
    if not above.any():
        return d, None, "below scan (no value at or above threshold)"
    i = int(np.max(np.nonzero(above)[0]))
    if i == len(grid) - 1:
        return d, None, "above scan (top value still at or above threshold)"
    root = brentq(lambda L: st.delta(L) - thr, grid[i], grid[i + 1], xtol=1e-7)
    return d, root, "ok"


def load_data():
    d = np.loadtxt(os.path.join(ROOT, "closure_2026_12_20", "CHER_independent", "lab", "Lee.txt"), usecols=range(1, 9))
    assert d.shape == (95, 8)
    return d[:, 0] * 1e-6, d[:, 1] * 1e-6, d[:, 2::2] * 1e-15, d[:, 3::2] * 1e-15


if SMOKE:
    GRID = np.array([5.1121e-3, 8e-3, 10e-3, 12e-3, 12.2e-3, 12.25e-3, 13e-3, 20e-3, 50e-3])
else:
    GRID = np.concatenate([np.round(np.arange(100, 3001, 5) * 1e-5, 7), np.geomspace(0.0301, 0.1, 40)])
MARKS = [5.1121e-3, 8e-3, 10e-3, 12e-3, 12.25e-3, 14e-3, 16e-3, 20e-3, 30e-3]


def stat_block(pat, data, kernel, label, variants=True):
    """returns dict with Delta chi2(LAM_OLD), marker per treatment. kernel(pat, s, L) -> (T, dT)."""
    s = data[0]
    cache = {}

    def tor_of(shift):
        def tor(L):
            key = (shift, float(L))
            if key not in cache:
                cache[key] = kernel(pat, s + shift, L)
            return cache[key]
        return tor

    out = {}
    newton0 = pat.newton(s)
    treat = [("P", dict(), 0.0)]
    if variants:
        treat += [("V1 gap errors x2", dict(ds_scale=2.0), 0.0),
                  ("V2 52-3000 um", dict(rows=(s >= 52e-6) & (s <= 3000e-6)), 0.0),
                  ("V3 self-consistent", dict(selfcons=True), 0.0),
                  ("V4 s >= 60 um", dict(rows=s >= 60e-6), 0.0),
                  ("V5a 120w only", dict(cols=(0,)), 0.0),
                  ("V5b 18w+54w only", dict(cols=(1, 2)), 0.0),
                  ("V7+ gaps +3 um", dict(), 3e-6),
                  ("V7- gaps -3 um", dict(), -3e-6)]
    for name, kw, shift in treat:
        st = Stat(newton0 if shift == 0 else pat.newton(s + shift), tor_of(shift), data, **kw)
        d, root, status = scan_marker(st, GRID)
        d_old = st.delta(LAM_OLD)
        out[name] = {"n_torques": int(st.y.size), "newton_chi2": st.null, "newton_amp": st.amp0.tolist(),
                     "dchi2_old": d_old, "marker_eV": root, "marker_status": status,
                     "scan_min": float(d.min()), "scan_argmin_eV": float(GRID[d.argmin()])}
        log(f"  {label} {name:20s} n={st.y.size:3d} Newton chi2 {st.null:9.3f}  dchi2({LAM_OLD * 1e3:.4f} meV) {d_old:10.3f}  "
            f"marker {'%.4f meV' % (root * 1e3) if root else status}  scan min {d.min():+.4f} at {GRID[d.argmin()] * 1e3:.2f} meV")
        if name == "P":
            out["P_scan"] = {"eV": GRID.tolist(), "dchi2": d.tolist()}
            out["P_marks"] = {f"{L:.7g}": st.delta(L) for L in MARKS}
            log("    P marks: " + ", ".join(f"{L * 1e3:.4g} meV {v:.3f}" for L, v in zip(MARKS, out["P_marks"].values())))
            if variants:                                              # V6: threshold measured from the scan minimum
                d6, root6, status6 = scan_marker(st, GRID, from_min=3.84)
                out["V6 from scan minimum, 3.84"] = {"dchi2_old": d_old - float(d.min()), "marker_eV": root6,
                                                     "marker_status": status6}
                log(f"  {label} {'V6 from minimum 3.84':20s} dchi2 - min at old floor {d_old - d.min():10.3f}  "
                    f"marker {'%.4f meV' % (root6 * 1e3) if root6 else status6}")
            out["_P_stat"] = st
    return out


def k_fourpole(pat, s, L):
    return pat.fourpole(s, L)


def k_yukawa1(pat, s, L):                 # mutation M3: one real Yukawa, alpha = +1, range hbar c / Lambda
    return pat.yukawa(s, 1.0, HBARC / L)


# ============================================================================ C3: calibration against the published limit
def calibration(pat, st, data):
    s = data[0]
    lam_grid = np.arange(20, 80.01, 5.0 if SMOKE else 0.5) * 1e-6

    def prof(lam):
        TY = pat.torque(s, 1.0 / lam)[0].real
        chi = lambda a: fit(st.T0 + a * TY, st.y, st.W)[0]
        c0, a0 = min((chi(a), a) for a in np.arange(-20, 20.01, 0.5))
        r = minimize_scalar(chi, bounds=(max(-20.0, a0 - 0.5), min(20.0, a0 + 0.5)), method="bounded",
                            options={"xatol": 1e-9})
        cmin, ahat = (r.fun, r.x) if r.fun < c0 else (c0, a0)
        return chi(1.0) - cmin, chi(-1.0) - cmin, ahat, cmin

    rows = [prof(lam) for lam in lam_grid]
    binding = np.array([min(r[0], r[1]) for r in rows])
    notex = np.nonzero(binding <= 4.0)[0]
    info = {"grid_um": (lam_grid * 1e6).tolist(), "d_plus": [r[0] for r in rows], "d_minus": [r[1] for r in rows],
            "alpha_hat": [r[2] for r in rows]}
    tang = {}
    for lam in (20e-6, 40e-6, 50e-6, 100e-6):       # information: weak-signal sigma(alpha), as the lab note tabulates
        TY = pat.torque(s, 1.0 / lam)[0].real * st.amp0
        X = np.concatenate([st.T0[:, :, None] * np.eye(3)[None], TY[:, :, None]], axis=2)
        cov = np.linalg.inv(np.einsum("iac,iab,ibd->cd", X, st.W, X))
        th = cov @ np.einsum("iac,iab,ib->c", X, st.W, st.y)
        tang[f"{lam * 1e6:.0f} um"] = {"alpha": float(th[-1]), "sigma": float(np.sqrt(cov[-1, -1]))}
    info["tangent"] = tang
    if len(notex) == 0:
        return None, "every scan value excluded (lambda_cal below 20 um)", info
    i = int(notex.max())
    if i == len(lam_grid) - 1:
        return None, "top scan value not excluded", info
    lam_cal = brentq(lambda lam: min(prof(lam)[:2]) - 4.0, lam_grid[i], lam_grid[i + 1], xtol=1e-10)
    info["binding_sign"] = "+1" if rows[i][0] <= rows[i][1] else "-1"
    return lam_cal, "ok", info


# ============================================================================ C1: kernel from LVUV1's full matrix
def load_lvuv1():
    path = os.path.join(ROOT, "closure_2026_12_19", "LVUV1_lorentz_violating_uv", "lvuv1_uv.py")
    src = open(path).read()
    src = src[:src.index("# Lambda_HL range (addendum A1)")]
    g = {"__name__": "lvuv1lib", "__file__": path}
    saved = sys.argv, sys.stdout
    sys.argv, sys.stdout = [path], open(os.devnull, "w")
    try:
        exec(compile(src, path, "exec"), g)
    finally:
        sys.argv, sys.stdout = saved
    return g


def c1_block(mutate):
    g = load_lvuv1()
    mp = g["mp"]
    mats_uv, bg, a0L, EV_TO_L, NAMES = g["mats_uv"], g["bg"], g["a0L"], g["EV_TO_L"], g["NAMES"]
    BETA, ETAF = g["BETA"], g["ETAF"]
    log(f"  C1 machinery loaded ({time.time() - T0_:.0f} s); mp.dps {mp.mp.dps}; fields {NAMES}")
    iN = NAMES.index("n")

    def Fc(q):
        t = q ** 4
        return (1 - 3 * t) / ((1 + t / 2 - 3 * t * t / 2) if mutate else (1 - t / 2 + 3 * t * t / 2))

    def response(M):
        keep = [i for i in range(10) if any(M[i, j] != 0 for j in range(10))]
        if iN not in keep:
            return None, keep
        Ms = mp.matrix(len(keep), len(keep))
        for a, i in enumerate(keep):
            for b, j in enumerate(keep):
                Ms[a, b] = M[i, j]
        e = mp.matrix(len(keep), 1)
        e[keep.index(iN)] = 1
        try:
            v = mp.lu_solve(Ms, e)
        except ZeroDivisionError:
            return None, keep
        return v[keep.index(iN)], keep

    qs = [mp.mpf("0.1"), mp.mpf("0.5"), mp.mpf(3) ** (-mp.mpf(1) / 4), mp.mpf("0.9"), mp.mpf(2), mp.mpf(5)]
    ths = [mp.mpf(0), mp.mpf("0.3"), mp.pi / 2]
    lams = [LAM_REF, LAM_OLD]
    if SMOKE:
        qs, ths, lams = qs[1:3], ths[1:2], lams[:1]
    worst, n_pts, n_bad, dropped, rows, worst_im = mp.mpf(0), 0, 0, set(), [], mp.mpf(0)
    for foot in FOOT:
        ys = [mp.mpf(0), mp.mpf(1), mp.mpf("1e8"), mp.mpf(G_LAB) / mp.mpf(FOOT[foot])]
        for y in ys:
            for th in ths:
                par = bg(a0L(foot), y=y, beta_v=BETA, etaf=ETAF, gFf=1, mu=0, theta=th)
                for lam_ev in lams:
                    lamv = mp.mpf(lam_ev) * EV_TO_L
                    for q in qs:
                        kk = q * lamv
                        r_uv, keep = response(mats_uv(par, kk, lamv)[0])
                        r_ir, keep0 = response(mats_uv(par, kk, None)[0])
                        n_pts += 1
                        dropped |= {NAMES[i] for i in range(10) if i not in keep}
                        if r_uv is None or r_ir is None or r_ir == 0:
                            n_bad += 1
                            continue
                        ratio = r_uv / r_ir
                        dev = abs(mp.re(ratio) - Fc(q))
                        worst_im = max(worst_im, abs(mp.im(ratio)))
                        worst = max(worst, dev)
                        rows.append({"foot": foot, "y": mp.nstr(y, 6), "theta": mp.nstr(th, 4), "Lambda_eV": lam_ev,
                                     "q": mp.nstr(q, 8), "ratio": mp.nstr(mp.re(ratio), 15), "F": mp.nstr(Fc(q), 15),
                                     "dev": mp.nstr(dev, 4)})
    return {"n_points": n_pts, "n_not_evaluable": n_bad, "max_dev": mp.nstr(worst, 5), "max_dev_float": float(worst),
            "max_im": mp.nstr(worst_im, 3), "fields_dropped_as_zero_rows": sorted(dropped), "rows": rows}


# ============================================================================ C2: extended bodies, real-space sum
TOY_N = 6
TOY_RHO = 21450.0
TOY_B1 = (0.30e-3, 0.50e-3, 28 * DEG, 54e-6)        # r_i, r_o, beta, h
TOY_B2 = (0.31e-3, 0.52e-3, 25 * DEG, 99e-6)
TOY_GAPS = [100e-6, 250e-6]
TOY_KERNELS = ["Newton", "four-pole 12.25 meV", "four-pole 5.1121 meV", "Yukawa alpha=1 38.6 um"]


def toy_mass(b):
    ri, ro, be, h = b
    return TOY_RHO * h * TOY_N * be * (ro ** 2 - ri ** 2) / 2


def toy_kernels(d):
    inv = 1.0 / d
    return [inv, inv * kernel_ratio(d, LAM_REF), inv * kernel_ratio(d, LAM_OLD), inv * (1 + np.exp(-d / LEE_LIMIT))]


def toy_real_space(gap, nodes):
    """torque amplitudes at harmonics N and 3N from a direct sum over node pairs; returns array (2 harmonics, 4 kernels)."""
    nr, nph, nz = nodes
    (a1, b1, be1, h1), (a2, b2, be2, h2) = TOY_B1, TOY_B2
    r1, wr1 = gl(a1, b1, nr)
    p1, wp1 = gl(-be1 / 2, be1 / 2, nph)
    R1, P1 = [x.ravel() for x in np.meshgrid(r1, p1, indexing="ij")]
    W1 = (r1 * wr1)[:, None] * wp1[None, :]
    r2, wr2 = gl(a2, b2, nr)
    p2, wp2 = gl(-be2 / 2, be2 / 2, nph)
    R2 = np.concatenate([np.meshgrid(r2, p2, indexing="ij")[0].ravel()] * TOY_N)
    P2 = np.concatenate([np.meshgrid(r2, p2 + 2 * np.pi * j / TOY_N, indexing="ij")[1].ravel() for j in range(TOY_N)])
    W2 = np.concatenate([((r2 * wr2)[:, None] * wp2[None, :]).ravel()] * TOY_N)
    W12 = W1.ravel()[:, None] * W2[None, :]
    za, wa = gl(0, h1, nz)
    zb, wb = gl(0, h2, nz)
    dz = (gap + za[:, None] + zb[None, :]).ravel()
    wz = (wa[:, None] * wb[None, :]).ravel()
    nang = 16
    U = np.zeros((nang + 1, 4))
    rr = R1[:, None] ** 2 + R2[None, :] ** 2
    r12 = 2 * R1[:, None] * R2[None, :]
    for j in range(nang + 1):
        phi0 = np.pi / TOY_N * j / nang
        d2 = rr - r12 * np.cos(P1[:, None] + phi0 - P2[None, :])
        for zz, ww in zip(dz, wz):
            ks = toy_kernels(np.sqrt(d2 + zz * zz))
            for c in range(4):
                U[j, c] += ww * np.sum(W12 * ks[c])
    U *= -G_SI * TOY_RHO ** 2 * TOY_N                      # N wedges of body 1 by symmetry
    out = np.zeros((2, 4))
    for i, m in enumerate((1, 3)):                           # cosine transform on the half period (trapezoid)
        cj = np.cos(m * np.pi * np.arange(nang + 1) / nang)
        wt = np.ones(nang + 1); wt[0] = wt[-1] = 0.5
        cm = 2.0 / nang * (wt[:, None] * cj[:, None] * U).sum(0)
        out[i] = -m * TOY_N * cm                             # U = sum c_m cos(m N phi0), T_n = -n c_m
    return out


def toy_formula(thin):
    b1 = (toy_mass(TOY_B1),) + TOY_B1
    b2 = (toy_mass(TOY_B2),) + TOY_B2
    pat = Pattern([(TOY_N, b1, b2, 24), (3 * TOY_N, b1, b2, 24)], 50.0, 1.0e6, thin=thin)
    s = np.array(TOY_GAPS)
    return np.array([pat.newton(s)[0], pat.fourpole(s, LAM_REF)[0], pat.fourpole(s, LAM_OLD)[0],
                     pat.yukawa(s, 1.0, LEE_LIMIT)[0]])       # (kernel, gap, harmonic)


def c2_block(thin):
    form = toy_formula(thin)
    base_nodes, fine_nodes = ((6, 8, 3), (8, 10, 4)) if SMOKE else ((14, 18, 7), (20, 26, 10))   # addendum A1
    out = {"nodes": [base_nodes, fine_nodes], "rows": []}
    worst, worst_conv = 0.0, 0.0
    for ig, gap in enumerate(TOY_GAPS):
        base = toy_real_space(gap, base_nodes)
        fine = toy_real_space(gap, fine_nodes)
        log(f"    C2 gap {gap * 1e6:.0f} um real-space sums done ({time.time() - T0_:.0f} s)")
        for ih, n in enumerate((TOY_N, 3 * TOY_N)):
            ref = abs(fine[ih, 0])
            for ik, kn in enumerate(TOY_KERNELS):
                dev = abs(form[ik, ig, ih] - fine[ih, ik]) / ref
                conv = abs(base[ih, ik] - fine[ih, ik]) / ref
                worst, worst_conv = max(worst, dev), max(worst_conv, conv)
                out["rows"].append({"gap_um": gap * 1e6, "harmonic": n, "kernel": kn, "formula_Nm": form[ik, ig, ih],
                                    "real_space_Nm": fine[ih, ik], "dev_over_newton": dev, "conv_over_newton": conv})
                log(f"    C2 gap {gap * 1e6:3.0f} um n={n:2d} {kn:24s} formula {form[ik, ig, ih]: .6e}  real space "
                    f"{fine[ih, ik]: .6e}  dev/Newton {dev:.2e}  node conv {conv:.2e}")
    out["max_dev"], out["max_conv"] = worst, worst_conv
    return out


# ============================================================================ C6: window from CUT1's pinned results
def c6_block(marker):
    d = json.load(open(os.path.join(ROOT, "closure_2026_12_19", "CUT1_uv_cutoff_cherenkov", "cut1_results.json")))
    lo, hi = d["survival"]["0.0051121"], d["survival"]["1.0"]
    flags = all(x["all_survive"] and not x["unresolved"] and not x["unhealthy"] for x in (lo, hi))
    n_lo, n_hi = len(lo["table"]), len(hi["table"])
    scale = max(abs(float(lo["table"][k]["D_m"]) * 0.0051121 ** 2 / float(hi["table"][k]["D_m"]) - 1) for k in hi["table"])
    Dmin = min(float(v["D_m"]) for v in hi["table"].values()) / marker ** 2
    edge = [float(x) for x in d["K3_range_eV"]]
    return {"flags_ok": flags, "entries": [n_lo, n_hi], "max_scaling_dev": scale, "min_D_at_marker_m": Dmin,
            "path_m": 3.086e24, "cut1_range_eV": edge, "marker_below_edge": marker < edge[1]}


# ============================================================================ run
log(f"CUT2  mutate={MUT}  smoke={bool(SMOKE)}  old floor {LAM_OLD * 1e3:.4f} meV = hbar c / 38.6 um")
for z, w in POLES:
    log(f"  pole z = {z.real:+.12f} {z.imag:+.12f} i   w = {w.real:+.12f} {w.imag:+.12f} i")
log(f"  slowest decay Re z = {min(z.real for z, _ in POLES):.9f}: decay length hbar c / (Re z Lambda) = "
    f"{1 / min(z.real for z, _ in POLES):.4f} hbar c / Lambda")
res["poles"] = [[z.real, z.imag, w.real, w.imag] for z, w in POLES]
word = None

if MUT == "M1":
    c1 = c1_block(mutate=True)
    res["C1"] = c1
    ok = c1["n_not_evaluable"] == 0 and c1["max_dev_float"] <= 1e-9
    check("C1", ok, f"max |ratio - F_mut| {c1['max_dev']} over {c1['n_points']} points ({c1['n_not_evaluable']} not evaluable)",
          "max |ratio - F| <= 1e-9 (closed form mutated: lapse sign flipped)")
    bites = c1["max_dev_float"] > 1e-3
    log(f"mutation M1: registered bite C1 {'FAILS as registered (max dev > 1e-3)' if bites else 'DID NOT BITE'}")
elif MUT == "M2":
    c2 = c2_block(thin=True)
    res["C2"] = c2
    ok = c2["max_dev"] <= 1e-4 and c2["max_conv"] <= 1e-5
    check("C2", ok, f"max formula - real space {c2['max_dev']:.3e} of Newton; node convergence {c2['max_conv']:.2e}",
          "<= 1e-4 of the Newtonian amplitude, nodes converged to 1e-5 (formula mutated: thickness factor 1)")
    bites = c2["max_dev"] > 0.1
    log(f"mutation M2: registered bite C2 {'FAILS as registered (disagreement > 0.1 of Newton)' if bites else 'DID NOT BITE'}")
elif MUT == "M3":
    data = load_data()
    pat = lee_pattern(20.0 if SMOKE else 10.0, 1.0e5, 80, 24)
    sb = stat_block(pat, data, k_yukawa1, "M3 Yukawa", variants=False)
    sb.pop("_P_stat")
    res["stat"] = sb
    d_old = sb["P"]["dchi2_old"]
    check("C5", d_old > 25, f"dchi2(old floor) {d_old:.3f} under P with one Yukawa (alpha = +1, range hbar c / Lambda)",
          "> 25 (kernel mutated)")
    bites = d_old < 25
    mk = sb["P"]["marker_eV"]
    log(f"mutation M3: registered bite C5 {'FAILS as registered (dchi2 < 25)' if bites else 'DID NOT BITE'}; "
        f"marker under the mutation: {'%.4f meV' % (mk * 1e3) if mk else sb['P']['marker_status']} (information)")
else:
    data = load_data()
    s = data[0]
    log(f"  data: {len(s)} runs, gaps {s.min() * 1e6:.1f} to {s.max() * 1e6:.1f} um")
    pat = lee_pattern(20.0 if SMOKE else 10.0, 1.0e5, 80, 24)
    log(f"  base pattern built ({time.time() - T0_:.0f} s); k points {len(pat.k)}")
    sb = stat_block(pat, data, k_fourpole, "four-pole")
    stP = sb.pop("_P_stat")
    res["stat"] = sb
    P = sb["P"]
    mk = P["marker_eV"]
    c0 = (278.50 <= P["newton_chi2"] <= 278.53 and np.allclose(P["newton_amp"], [0.84628, 0.88767, 0.88995], atol=1e-4)
          and abs(P["dchi2_old"] - 1227.88) <= 0.5 and mk is not None and 12.20e-3 <= mk <= 12.25e-3)
    check("C0", c0, f"Newton chi2 {P['newton_chi2']:.4f} (282 nominal dof), amplitudes {np.round(P['newton_amp'], 5).tolist()}, "
                    f"dchi2(old floor) {P['dchi2_old']:.3f}, marker {mk * 1e3 if mk else float('nan'):.4f} meV",
          "reproduction (seen before freezing): chi2 in [278.50, 278.53]; amplitudes within 1e-4; dchi2 within 0.5 of 1227.88; "
          "marker in [12.20, 12.25] meV")
    # ---- C4
    patf = lee_pattern(20.0, 1.2e5, 90, 28) if SMOKE else lee_pattern(5.0, 1.5e5, 160, 48)
    log(f"  refined pattern built ({time.time() - T0_:.0f} s); k points {len(patf.k)}")
    sbf = stat_block(patf, data, k_fourpole, "refined", variants=False)
    sbf.pop("_P_stat")
    res["C4_refined_P"] = {k: v for k, v in sbf.items() if k != "P_scan"}
    mkf = sbf["P"]["marker_eV"]
    dmk = abs(mkf - mk) if (mk and mkf) else float("inf")
    dd = abs(sbf["P"]["dchi2_old"] - P["dchi2_old"])
    check("C4", dmk < 0.005e-3 and dd < 0.5, f"marker moves {dmk * 1e3:.2e} meV; dchi2(old floor) moves {dd:.2e}",
          "marker < 0.005 meV and dchi2(old floor) < 0.5 between base and refined quadrature")
    # ---- C3
    lam_cal, cstat, cinfo = calibration(pat, stP, data)
    res["C3"] = {"lambda_cal_m": lam_cal, "status": cstat, **cinfo}
    r_cal = lam_cal / LEE_LIMIT if lam_cal else None
    check("C3", r_cal is not None and 0.85 <= r_cal <= 1.15,
          f"lambda_cal {lam_cal * 1e6 if lam_cal else float('nan'):.3f} um ({cstat}); r = {r_cal if r_cal else float('nan'):.4f}; "
          f"binding sign {cinfo.get('binding_sign')}", "0.85 <= lambda_cal / 38.6 um <= 1.15")
    log("    C3 tangent sigma(alpha) [information]: " + "; ".join(f"{k}: {v['alpha']:.4f} +- {v['sigma']:.4f}"
                                                                   for k, v in cinfo["tangent"].items()))
    # ---- C5
    graded = ["P", "V1 gap errors x2", "V2 52-3000 um", "V3 self-consistent", "V4 s >= 60 um",
              "V6 from scan minimum, 3.84", "V7+ gaps +3 um", "V7- gaps -3 um"]
    d5 = {n: sb[n]["dchi2_old"] for n in graded}
    check("C5", all(v > 25 for v in d5.values()), "dchi2(old floor): " + ", ".join(f"{n.split()[0]} {v:.1f}" for n, v in d5.items()),
          "> 25 under P and each of V1, V2, V3, V4, V6, V7+, V7-")
    # ---- C1
    c1 = c1_block(mutate=False)
    res["C1"] = c1
    check("C1", c1["n_not_evaluable"] == 0 and c1["max_dev_float"] <= 1e-9,
          f"max |ratio - F| {c1['max_dev']} over {c1['n_points']} points ({c1['n_not_evaluable']} not evaluable); "
          f"zero-row fields dropped {c1['fields_dropped_as_zero_rows']}; max |Im ratio| {c1['max_im']}",
          "max |ratio - F(q)| <= 1e-9 over all points, none not evaluable")
    # ---- C2
    c2 = c2_block(thin=False)
    res["C2"] = c2
    c2_eval = c2["max_conv"] <= 1e-5
    check("C2", c2_eval and c2["max_dev"] <= 1e-4,
          f"max formula - real space {c2['max_dev']:.3e} of Newton (16 comparisons); node convergence {c2['max_conv']:.2e}"
          + ("" if c2_eval else "  NOT EVALUABLE (real-space sum not converged)"),
          "<= 1e-4 of the Newtonian amplitude; real-space node counts agree to 1e-5")
    # ---- C6
    c6 = c6_block(mk) if mk else None
    res["C6"] = c6
    c6_ok = bool(c6 and c6["flags_ok"] and c6["entries"] == [32, 32] and c6["max_scaling_dev"] <= 1e-4
                 and c6["min_D_at_marker_m"] > c6["path_m"] and mk < c6["cut1_range_eV"][1])
    check("C6", c6_ok, (f"bracketing grid values surviving/resolved/healthy {c6['flags_ok']}, entries {c6['entries']}; "
                        f"D Lambda^2 scaling dev {c6['max_scaling_dev']:.1e}; min D at marker {c6['min_D_at_marker_m']:.3e} m "
                        f"vs {c6['path_m']:.3e} m; marker {mk * 1e3:.3f} meV vs edge lower bracket {c6['cut1_range_eV'][1]} eV")
          if c6 else "no marker", "CUT1 survival at 0.0051121 and 1 eV; D Lambda^2 equal to 1e-4; D(marker) > 100 Mpc; marker < 2.371 eV")
    # ---- bracket and word
    gd = {c["id"]: c["pass"] for c in checks}
    marks = {n: sb[n]["marker_eV"] for n in graded}
    if r_cal and mk:
        marks["calibration-scaled (marker x r)"] = mk * r_cal
    vals = [v for v in marks.values() if v]
    res["markers_eV"] = marks
    res["bracket_eV"] = [min(vals), max(vals)] if vals else None
    log("  markers (meV): " + ", ".join(f"{n.split(',')[0]}: {v * 1e3:.3f}" if v else f"{n}: none" for n, v in marks.items()))
    log("  information-only markers (meV): " + ", ".join(
        f"{n}: {sb[n]['marker_eV'] * 1e3:.3f}" if sb[n]["marker_eV"] else f"{n}: {sb[n]['marker_status']}"
        for n in ("V5a 120w only", "V5b 18w+54w only")))
    if all(gd[c] for c in ("C0", "C1", "C2", "C3", "C4")) and P["dchi2_old"] < 4:
        word = "CUT2-FLOOR-STANDS"
    elif all(gd.values()):
        word = "CUT2-FLOOR-MOVES" if mk < 2.371 else "CUT2-WINDOW-CLOSES"
    elif all(gd[c] for c in ("C0", "C1", "C2", "C3", "C4", "C5")) and mk and mk >= 2.371:
        word = "CUT2-WINDOW-CLOSES"
    else:
        word = "CUT2-NOT-DECIDED"
    if mk and res["bracket_eV"]:
        edge = res["C6"]["cut1_range_eV"]
        log(f"  floor marker {mk * 1e3:.1f} meV (Delta chi2 = +4, sensitivity marker; bracket {res['bracket_eV'][0] * 1e3:.2f} to "
            f"{res['bracket_eV'][1] * 1e3:.2f} meV); hbar c / Lambda at the marker {HBARC / mk * 1e6:.2f} um")
        log(f"  window as re-graded: [{mk * 1e3:.1f} meV, edge between {edge[1]} and {edge[2]} eV]; width "
            f"{np.log10(edge[1] / mk):.2f} to {np.log10(edge[2] / mk):.2f} dex (was {np.log10(edge[1] / LAM_OLD):.2f} to "
            f"{np.log10(edge[2] / LAM_OLD):.2f})")

npass = sum(c["pass"] for c in checks)
res.update(checks=checks, n_pass=npass, word=word, runtime_s=time.time() - T0_)
if MUT:
    res["mutation_bites"] = bool(bites)
    log(f"CUT2 mutation {MUT}: checks {npass}/{len(checks)}; bites: {bites}   ({time.time() - T0_:.0f} s)")
else:
    log(f"CUT2 checks {npass}/{len(checks)}   WORD: {word}   ({time.time() - T0_:.0f} s)")
open(OUTF, "w").write("\n".join(lines) + "\n")
json.dump(res, open(JSONF, "w"), indent=1, default=str)
sys.exit((1 if bites else 0) if MUT else (0 if npass == len(checks) else 1))
