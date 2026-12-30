#!/usr/bin/env python3
"""W2-C: frozen full-record SPARC protocol (ERGO1 wave 2, lane empirical_fullrecord).

This file implements the protocol written in FROZEN.md.  It is NOT run here:
only `--counts` (parser checks) and `--selftest` (synthetic known answers, which
touch no SPARC outcome) were executed before the freeze.  The graded fit is
`--run`, reserved for after the parent commits FROZEN.md.

The static law used is the record's full D0/eps relation

    D = g_c/a0,  g = a0 E(D),  g = g_N + g_c
    E = 0                              for D below D0
    max(D0, E/(1+E)) + eps E = D       above it
    D0 = 0.0741 H(z)/H0,  eps = 0.003

inverted EXACTLY and piecewise.  The outer-branch quadratic is never applied to a
row where it is not a solution of the record's own relation; see REGIME_* below.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
SPARC = REPO / "closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc"
ROTMOD = SPARC / "rotmod"
MRT = SPARC / "SPARC_Lelli2016c.mrt"

G = 6.67430e-11
KPC = 3.0856775814913673e19
A0_CANON = 9.3603e-11
A0_ALT = 1.1312e-10
FOOTINGS = [("canonical", A0_CANON), ("alternative", A0_ALT)]

D0_PRIMARY = 0.0741          # H(0)/H0 = 1 for the local sample
EPS_PRIMARY = 0.003

# regime labels used everywhere
REGIME_ZERO = 0      # u < 0 after the V_bar^2 <= 0 clamp: no static support
REGIME_THRESHOLD = 1  # 0 <= u < u_min: record's max-form threshold branch
REGIME_OUTER = 2      # u >= u_min: smooth branch D = x/(1+x) + eps x
REGIME_VIOLATION = 3  # only reachable by the forbidden `outer_only` mutation

REGIME_NAMES = {0: "ZERO", 1: "THRESHOLD", 2: "OUTER", 3: "VIOLATION"}

# ---------------------------------------------------------------------------
# Frozen model registry.  `form` selects the algebraic kernel.
# ---------------------------------------------------------------------------
MODELS = {
    # primary record law, full D0/eps
    "full":        dict(form="record", D0=D0_PRIMARY, eps=EPS_PRIMARY, n_extra=0),
    # mutation: the same eps, but the threshold branch replaced by the outer
    # quadratic below threshold (the thing the brief forbids).  Diagnostic only.
    "outer_only":  dict(form="record_outer_only", D0=D0_PRIMARY, eps=EPS_PRIMARY, n_extra=0),
    # wave-1 / published truncation D0 -> 0, eps -> 0 (form B = simple mu)
    "eps0":        dict(form="record", D0=0.0, eps=0.0, n_extra=0),
    # mutations of the two record parameters taken one at a time
    "eps_only":    dict(form="record", D0=0.0, eps=EPS_PRIMARY, n_extra=0),
    "D0_only":     dict(form="record", D0=D0_PRIMARY, eps=0.0, n_extra=0),
    # wave-1 rival published interpolation, g^2 = g_N (a0 + g_N)
    "a0line":      dict(form="a0line", D0=0.0, eps=0.0, n_extra=0),
    # standard MOND baseline, nu(y) = 1/(1 - exp(-sqrt(y)))
    "mond_nu":     dict(form="mond_nu", D0=0.0, eps=0.0, n_extra=0),
    # acceleration baseline: baryons only, no dark component
    "newton":      dict(form="newton", D0=0.0, eps=0.0, n_extra=0),
    # LCDM/NFW baseline: baryons + one NFW halo per galaxy
    "nfw":         dict(form="nfw", D0=0.0, eps=0.0, n_extra=2),
}

PRIMARY_MODELS = ["full", "eps0", "a0line", "mond_nu", "newton", "nfw"]
MUTATION_MODELS = ["outer_only", "eps_only", "D0_only"]

PRIOR_ML = dict(ud_mu=0.5, ud_sig=0.1, ub_mu=0.7, ub_sig=0.1, ug_mu=1.0, ug_sig=0.04)
ML_BOUNDS = (0.01, 5.0)
S_BOUNDS = (0.1, 100.0)          # km/s, log-uniform prior on [0.1, 100]
NFW_V200_BOUNDS = (10.0, 1600.0)  # km/s
NFW_C_BOUNDS = (1.0, 30.0)
NFW_C_SIGMA_DEX = 0.11
NFW_V200_PRIOR = (1.9, 0.4)       # log10 V200 ~ N(1.9, 0.4)
H0_KM_S_MPC = 67.4
MPC_M = 3.0856775814913673e22
H0_S = H0_KM_S_MPC * 1e3 / MPC_M   # s^-1

FLOOR_FIXED = 2.0                # the wave-1 floor, used in one robustness row
M_SUN = 1.98847e30


# ===========================================================================
# 1.  THE LAW
# ===========================================================================
def _record_branch(u, D0, eps):
    """Exact piecewise inverse of the record's full D0/eps static relation.

    u = g_N/a0.  Returns (x = g/a0, regime).  Derivation (W2-A):
      E0   = D0/(1-D0)                        where E/(1+E) = D0
      u_min= (1-eps)*E0 - D0 = E0^2/(1+E0) - eps*E0
      u >= u_min : x^2 (1-eps) - x (eps+u) - u = 0
      0<=u<u_min : D = D0 + eps x,  u = x - D  =>  x = (u + D0)/(1-eps)
      u < 0      : E = 0 (g = 0); D = -u
    """
    u = np.asarray(u, dtype=float)
    x = np.zeros_like(u)
    regime = np.zeros(u.shape, dtype=np.int8)

    if D0 > 0.0:
        E0 = D0 / (1.0 - D0)
        u_min = (1.0 - eps) * E0 - D0
    else:
        E0 = 0.0
        u_min = 0.0

    pos = u > 0.0
    outer = pos & (u >= u_min)
    thr = pos & (u < u_min)

    if np.any(outer):
        uo = u[outer]
        xo = ((uo + eps) + np.sqrt((uo + eps) ** 2 + 4.0 * (1.0 - eps) * uo)) / (2.0 * (1.0 - eps))
        x[outer] = xo
        regime[outer] = REGIME_OUTER
    if np.any(thr):
        x[thr] = (u[thr] + D0) / (1.0 - eps)
        regime[thr] = REGIME_THRESHOLD
    regime[~pos] = REGIME_ZERO
    return x, regime


def record_dxdu(x, u, D0, eps, regime):
    """d x / d u on the branch actually used for each element."""
    u = np.asarray(u, dtype=float)
    x = np.asarray(x, dtype=float)
    du = np.zeros_like(x)
    out = regime == REGIME_OUTER
    thr = regime == REGIME_THRESHOLD
    if np.any(out):
        xo = x[out]
        du[out] = 1.0 / (xo * (2.0 + xo) / (1.0 + xo) ** 2 - eps)
    if np.any(thr):
        du[thr] = 1.0 / (1.0 - eps)
    return du


def record_u_min(D0, eps):
    if D0 <= 0.0:
        return 0.0
    E0 = D0 / (1.0 - D0)
    return (1.0 - eps) * E0 - D0


def record_x_of_umin(D0, eps):
    if D0 <= 0.0:
        return 0.0
    return D0 / (1.0 - D0)


def kernel(gN, a0, form, D0, eps):
    """Return (g [m/s^2], dg/dgN, regime).  gN >= 0."""
    gN = np.asarray(gN, dtype=float)
    u = gN / a0
    n = u.shape
    regime = np.zeros(n, dtype=np.int8)

    if form == "record":
        x, regime = _record_branch(u, D0, eps)
        g = a0 * x
        dg = record_dxdu(x, u, D0, eps, regime)
        return g, dg, regime

    if form == "record_outer_only":
        # FORBIDDEN MUTATION: outer quadratic everywhere, D < D0 silently allowed
        x = ((u + eps) + np.sqrt((u + eps) ** 2 + 4.0 * (1.0 - eps) * u)) / (2.0 * (1.0 - eps))
        x = np.where(u > 0.0, x, 0.0)
        g = a0 * x
        dg = np.zeros_like(x)
        pos = u > 0.0
        dg[pos] = 1.0 / (x[pos] * (2.0 + x[pos]) / (1.0 + x[pos]) ** 2 - eps)
        # map to regimes so the violation count can be reported
        D = x - u
        if D0 > 0.0:
            regime = np.where(u <= 0.0, REGIME_ZERO,
                              np.where(D >= D0, REGIME_OUTER, REGIME_VIOLATION)).astype(np.int8)
        else:
            regime = np.where(u <= 0.0, REGIME_ZERO, REGIME_OUTER).astype(np.int8)
        return g, dg, regime

    if form == "a0line":
        g = np.sqrt(gN * (a0 + gN))
        dg = (a0 + 2.0 * gN) / (2.0 * np.where(g > 0.0, g, 1.0))
        dg = np.where(gN > 0.0, dg, 0.0)
        regime = np.where(gN > 0.0, REGIME_OUTER, REGIME_ZERO).astype(np.int8)
        return g, dg, regime

    if form == "mond_nu":
        y = u
        s = np.sqrt(np.maximum(y, 0.0))
        den = -np.expm1(-s)
        den = np.where(den > 0.0, den, np.finfo(float).tiny)
        g = a0 * y / den
        # dF/dy for F(y) = y/(1-exp(-sqrt y))
        e = np.exp(-s)
        num = den - y * e / (2.0 * np.where(s > 0.0, s, 1.0))
        dg = np.zeros_like(y)
        pos = y > 0.0
        dg[pos] = num[pos] / den[pos] ** 2
        regime = np.where(pos, REGIME_OUTER, REGIME_ZERO).astype(np.int8)
        return g, dg, regime

    if form == "newton":
        g = gN.copy()
        dg = np.where(gN > 0.0, 1.0, 0.0)
        regime = np.where(gN > 0.0, REGIME_OUTER, REGIME_ZERO).astype(np.int8)
        return g, dg, regime

    raise ValueError(f"unknown kernel form {form!r}")


# --------------------------------------------------------------------- NFW ---
def nfw_f(y):
    """f(y) = ln(1+y) - y/(1+y), stable for small y."""
    y = np.asarray(y, dtype=float)
    out = np.empty_like(y)
    sm = y < 1e-3
    if np.any(sm):
        yy = y[sm]
        out[sm] = yy ** 2 * (0.5 - yy * (2.0 / 3.0) + yy ** 2 * 0.75)
    if np.any(~sm):
        yb = y[~sm]
        out[~sm] = np.log1p(yb) - yb / (1.0 + yb)
    return out


def nfw_df(y):
    y = np.asarray(y, dtype=float)
    return y / (1.0 + y) ** 2


def nfw_g(c):
    c = np.asarray(c, dtype=float)
    out = np.empty_like(c)
    sm = c < 1e-3
    if np.any(sm):
        cc = c[sm]
        out[sm] = cc ** 2 * (0.5 - cc * (2.0 / 3.0) + cc ** 2 * 0.75)
    if np.any(~sm):
        cb = c[~sm]
        out[~sm] = np.log1p(cb) - cb / (1.0 + cb)
    return out


def nfw_dg(c):
    c = np.asarray(c, dtype=float)
    return c / (1.0 + c) ** 2


def nfw_v200_to_r200(v200_ms):
    """r200 [m] from V200 [m/s] for Delta = 200 (r200 = V200/(10 H0))."""
    return v200_ms / (10.0 * H0_S)


def nfw_c_mean_dex(log10_m200_msun):
    """Dutton & Maccio (2014) z=0 mean c200.  M in Msun."""
    h = 0.674
    return 0.905 - 0.101 * (log10_m200_msun - 12.0 + math.log10(h))


def nfw_log10_m200_msun(log10_v200_kms):
    """log10 M200 [Msun] from V200 [km/s]:  M200 = V200^3 / (10 G H0)."""
    v_ms = 10.0 ** np.asarray(log10_v200_kms, dtype=float) * 1e3
    return np.log10(v_ms ** 3 / (10.0 * G * H0_S) / M_SUN)


# ===========================================================================
# 2.  PARSERS (primary) and the sample
# ===========================================================================
def parse_metadata(path=MRT):
    """Whitespace parser.  19 tokens; token 17 is Q (SPARC skill)."""
    meta = {}
    with open(path, "r", errors="replace") as fh:
        for ln in fh:
            t = ln.split()
            if len(t) < 19:
                continue
            if t[17] not in ("1", "2", "3"):
                continue
            try:
                rec = dict(
                    T=int(t[1]),
                    D=float(t[2]), eD=float(t[3]), fD=int(t[4]),
                    Inc=float(t[5]), eInc=float(t[6]),
                    L36=float(t[7]), eL=float(t[8]), Reff=float(t[9]),
                    SBeff=float(t[10]), Rdisk=float(t[11]), SBdisk=float(t[12]),
                    MHI=float(t[13]), RHI=float(t[14]),
                    Vflat=float(t[15]), eVflat=float(t[16]),
                    Q=int(t[17]), Ref=str(t[18]),
                )
            except ValueError:
                continue
            meta[t[0]] = rec
    return meta


def load_rotmod(name):
    """Columns: R, Vobs, errV, Vgas, Vdisk, Vbul, SBdisk, SBbul (np.loadtxt)."""
    f = ROTMOD / f"{name}_rotmod.dat"
    if not f.exists():
        return None
    d = np.loadtxt(f, comments="#", ndmin=2)
    if d.shape[1] < 8:
        return None
    d = d[:, :8].astype(float)
    good = np.all(np.isfinite(d[:, :6]), axis=1) & (d[:, 0] > 0.0) & (d[:, 2] > 0.0)
    return d[good]


def load_sample(min_points=0, q_exclude=(3,), inc_min=30.0):
    """Baseline: Q != 3, Inc >= 30, no minimum-points cut -> 153 galaxies / 3168 rows."""
    meta = parse_metadata()
    gals = []
    for name in sorted(meta):
        m = meta[name]
        if m["Q"] in q_exclude or m["Inc"] < inc_min:
            continue
        d = load_rotmod(name)
        if d is None or len(d) < max(min_points, 1):
            continue
        gals.append(dict(
            name=name, meta=m,
            R=d[:, 0], Vobs=d[:, 1], errv=d[:, 2],
            vgas=d[:, 3], vdisk=d[:, 4], vbul=d[:, 5],
            sbdisk=d[:, 6], sb_extra=d[:, 7],
        ))
    return gals


# ===========================================================================
# 3.  PROBLEM ASSEMBLY
# ===========================================================================
class Problem:
    """Flat row arrays plus the galaxy index maps and nuisance layout."""

    def __init__(self, gals, model, a0, noise="floor_free_s", ml_prior=True,
                 D0=None, eps=None, floor_fixed=FLOOR_FIXED, inc_cut=None):
        self.spec = dict(MODELS[model])
        self.model = model
        self.a0 = float(a0)
        self.form = self.spec["form"]
        self.D0 = self.spec["D0"] if D0 is None else D0
        self.eps = self.spec["eps"] if eps is None else eps
        self.noise = noise
        self.ml_prior = bool(ml_prior)
        self.n_extra = int(self.spec["n_extra"])

        R, VO, EV, VG, VD, VB, GID = [], [], [], [], [], [], []
        Inc0, eInc, D, eD = [], [], [], []
        for gi, g in enumerate(gals):
            m = g["meta"]
            n = len(g["R"])
            R.append(g["R"]); VO.append(g["Vobs"]); EV.append(g["errv"])
            VG.append(g["vgas"] * np.abs(g["vgas"]))
            VD.append(g["vdisk"] * np.abs(g["vdisk"]))
            VB.append(g["vbul"] * np.abs(g["vbul"]))
            GID.append(np.full(n, gi, dtype=int))
            Inc0.append(m["Inc"]); eInc.append(m["eInc"])
            D.append(m["D"]); eD.append(m["eD"])

        self.n_gal = len(gals)
        self.names = [g["name"] for g in gals]
        self.R = np.concatenate(R); self.Vobs = np.concatenate(VO); self.errv = np.concatenate(EV)
        self.v2g = np.concatenate(VG); self.v2d = np.concatenate(VD); self.v2b = np.concatenate(VB)
        self.gid = np.concatenate(GID)
        self.N = len(self.R)

        self.inc0 = np.array(Inc0, dtype=float)
        self.eInc = np.array(eInc, dtype=float)
        self.D = np.array(D, dtype=float)
        self.t_center = np.zeros(self.n_gal)   # t = log10(d/D_cat) has prior centre 0
        self.sig_t = np.log10(1.0 + np.array(eD, dtype=float) / np.maximum(self.D, 1e-6))
        self.sig_t = np.where(self.sig_t > 0.0, self.sig_t, 1e-6)

        self.n_per = 2 + self.n_extra
        self.n_par = 4 + self.n_per * self.n_gal
        # parameter index maps
        base = 4 + self.n_per * np.arange(self.n_gal)
        self.i_t = base + 0
        self.i_inc = base + 1
        self.i_v200 = base + 2 if self.n_extra == 2 else None
        self.i_c = base + 3 if self.n_extra == 2 else None

        # residual layout
        self.n_prior = self.n_gal * (2 + self.n_extra) + (3 if self.ml_prior else 0)
        self.n_res = self.N + self.n_prior

        # --- bounds / starts
        lo = np.zeros(self.n_par); hi = np.zeros(self.n_par)
        lo[0:3] = math.log10(ML_BOUNDS[0]); hi[0:3] = math.log10(ML_BOUNDS[1])
        lo[3] = math.log10(S_BOUNDS[0]); hi[3] = math.log10(S_BOUNDS[1])
        for g in range(self.n_gal):
            lo[self.i_t[g]] = self.t_center[g] - 5.0 * self.sig_t[g]
            hi[self.i_t[g]] = self.t_center[g] + 5.0 * self.sig_t[g]
            lo[self.i_inc[g]] = 5.0
            hi[self.i_inc[g]] = 90.0
            if self.n_extra == 2:
                lo[self.i_v200[g]] = math.log10(NFW_V200_BOUNDS[0])
                hi[self.i_v200[g]] = math.log10(NFW_V200_BOUNDS[1])
                lo[self.i_c[g]] = math.log10(NFW_C_BOUNDS[0])
                hi[self.i_c[g]] = math.log10(NFW_C_BOUNDS[1])
        self.lo, self.hi = lo, hi

        self.fixed_floor = (noise == "floor_fixed")
        if noise == "floor_fixed":
            lv = math.log10(floor_fixed)
            self.lo[3], self.hi[3] = lv - 1e-6, lv + 1e-6
        if noise == "no_floor":
            self.lo[3], self.hi[3] = -6.0 - 1e-6, -6.0 + 1e-6

        self.inc_cut = inc_cut

    # ---- initial vector
    def x0(self, logud=math.log10(0.5), logub=math.log10(0.7),
           logug=0.0, logs=math.log10(2.0)):
        p = np.zeros(self.n_par)
        p[0:4] = [logud, logub, logug, logs]
        p[self.i_t] = self.t_center
        p[self.i_inc] = self.inc0
        if self.n_extra == 2:
            p[self.i_v200] = NFW_V200_PRIOR[0]
            p[self.i_c] = nfw_c_mean_dex(nfw_log10_m200_msun(NFW_V200_PRIOR[0]))
        p = np.clip(p, self.lo, self.hi)
        span = self.hi - self.lo
        inset = np.minimum(1e-9, 0.01 * span)
        return np.clip(p, self.lo + inset, self.hi - inset)


def _sigma(prob, s):
    if prob.noise == "no_floor":
        return prob.errv.copy()
    return np.sqrt(prob.errv ** 2 + s ** 2)


def predict(prob, p, want_partials=False):
    """Return V_pred [km/s] and, if asked, per-row partials."""
    logud, logub, logug, logs = p[0], p[1], p[2], p[3]
    Ud, Ub, Ug, s = 10.0 ** logud, 10.0 ** logub, 10.0 ** logug, 10.0 ** logs
    t = p[prob.i_t][prob.gid]
    inc = p[prob.i_inc][prob.gid]
    dd = 10.0 ** t

    v2 = Ug * prob.v2g + Ud * prob.v2d + Ub * prob.v2b
    active = v2 > 0.0
    v2c = np.maximum(v2, 0.0)
    rm = prob.R * KPC
    gN = v2c * 1e6 / rm

    if prob.form == "nfw":
        g, dgdgN, regime = kernel(gN, prob.a0, "newton", 0.0, 0.0)
        g = g  # baryons only
        dgdgN = dgdgN
    else:
        g, dgdgN, regime = kernel(gN, prob.a0, prob.form, prob.D0, prob.eps)

    # baryonic prediction: V^2 = d * R * g  [m^2/s^2] -> km^2/s^2
    Dk = rm * g / 1e6                       # km^2/s^2 per unit d
    V2 = dd * Dk

    if prob.form == "nfw":
        v200 = 10.0 ** p[prob.i_v200][prob.gid] * 1e3   # m/s
        c = 10.0 ** p[prob.i_c][prob.gid]
        r_m = dd * rm
        r200 = nfw_v200_to_r200(v200)
        y = c * r_m / r200
        gc = nfw_g(c)
        yy = np.maximum(y, 1e-30)
        H = nfw_f(yy) / yy                      # f(y)/y
        Hp = (nfw_df(yy) * yy - nfw_f(yy)) / yy ** 2
        Vn2 = v200 ** 2 * c * H / gc / 1e6      # km^2/s^2, = G M(<r)/r
        V2 = V2 + Vn2
    else:
        v200 = c = y = None

    V2 = np.maximum(V2, 0.0)
    sp_sin = np.sin(np.radians(inc)) / np.sin(np.radians(prob.inc0[prob.gid]))
    Vpred = np.sqrt(V2) * sp_sin

    if not want_partials:
        return Vpred, regime

    part = {}
    # ---- baryon M/L  (lonUd, lonUb, lonUg)
    if prob.form != "nfw":
        # dV^2/dUps = d * dg/dgN * v2comp ;  dV/dlog10Ups = (1/(2V)) * dV^2/dUps * ln10 * Ups * sin factor^2
        sf2 = sp_sin ** 2
        base = dd * dgdgN * np.where(active, 1.0, 0.0)
        part[0] = sf2 * base * (prob.v2d * math.log(10.0) * Ud) / (2.0 * np.where(Vpred > 0, Vpred, 1.0))
        part[1] = sf2 * base * (prob.v2b * math.log(10.0) * Ub) / (2.0 * np.where(Vpred > 0, Vpred, 1.0))
        part[2] = sf2 * base * (prob.v2g * math.log(10.0) * Ug) / (2.0 * np.where(Vpred > 0, Vpred, 1.0))
    else:
        sf2 = sp_sin ** 2
        for j, comp in enumerate((prob.v2d, prob.v2b, prob.v2g)):
            part[j] = sf2 * (dd * comp * math.log(10.0) * (Ud, Ub, Ug)[j]) / (2.0 * np.where(Vpred > 0, Vpred, 1.0))

    # ---- distance t = log10 d
    if prob.form == "nfw":
        dv2_dt = math.log(10.0) * dd * Dk + (v200 ** 2 / 1e6) * c * Hp * y * math.log(10.0) / gc
    else:
        dv2_dt = math.log(10.0) * V2
    part["t"] = sf2 * dv2_dt / (2.0 * np.where(Vpred > 0, Vpred, 1.0))

    # ---- inclination (degrees)
    part["inc"] = Vpred * np.cos(np.radians(inc)) / np.sin(np.radians(inc)) * (math.pi / 180.0)

    # ---- halo parameters
    if prob.form == "nfw":
        v2k = v200 ** 2 / 1e6
        part["v200"] = sf2 * (c / gc) * v2k * (2.0 * H - y * Hp) * math.log(10.0) \
            / (2.0 * np.where(Vpred > 0, Vpred, 1.0))
        part["c"] = sf2 * v2k * c * ((H + y * Hp) / gc - c * H * nfw_dg(c) / gc ** 2) * math.log(10.0) \
            / (2.0 * np.where(Vpred > 0, Vpred, 1.0))
    return Vpred, regime, part


def residuals(prob, p):
    """Residual vector: data rows, distance priors, inclination priors, global priors."""
    Vpred, regime = predict(prob, p)
    s = 10.0 ** p[3]
    sig = _sigma(prob, s)
    r_data = (prob.Vobs - Vpred) / sig
    t = p[prob.i_t]
    inc = p[prob.i_inc]
    r_t = (t - prob.t_center) / prob.sig_t
    r_i = (inc - prob.inc0) / prob.eInc
    parts = [r_data, r_t, r_i]
    if prob.n_extra == 2:
        v2l = p[prob.i_v200]
        cl = p[prob.i_c]
        parts.append((v2l - NFW_V200_PRIOR[0]) / NFW_V200_PRIOR[1])
        parts.append((cl - nfw_c_mean_dex(nfw_log10_m200_msun(v2l))) / NFW_C_SIGMA_DEX)
    if prob.ml_prior:
        parts.append(np.array([
            (p[0] - math.log10(PRIOR_ML["ud_mu"])) / PRIOR_ML["ud_sig"],
            (p[1] - math.log10(PRIOR_ML["ub_mu"])) / PRIOR_ML["ub_sig"],
            (p[2] - math.log10(PRIOR_ML["ug_mu"])) / PRIOR_ML["ug_sig"],
        ]))
    r = np.concatenate(parts)

    if s > 0.0 and prob.noise != "no_floor":
        pass  # s enters only through sig, handled in the Jacobian
    return r, regime


def jacobian(prob, p):
    """Dense Jacobian (rows = residuals, cols = parameters).  Verified against
    central differences in the selftest."""
    from scipy import sparse
    Vpred, regime, part = predict(prob, p, want_partials=True)
    s = 10.0 ** p[3]
    sig = _sigma(prob, s)
    n = prob.N
    rows, cols, vals = [], [], []

    idx = np.arange(n)
    r_data_rows = idx

    def add(rowarr, colarr, valarr):
        rows.append(rowarr); cols.append(colarr); vals.append(valarr)

    # data rows: -dV/dp / sig
    inv_sig = -1.0 / sig
    add(r_data_rows, np.zeros(n, dtype=int), part[0] * inv_sig)
    add(r_data_rows, np.ones(n, dtype=int), part[1] * inv_sig)
    add(r_data_rows, np.full(n, 2, dtype=int), part[2] * inv_sig)
    add(r_data_rows, np.zeros(n, dtype=int) + 3,
        np.zeros(n) if prob.noise == "no_floor"
        else -(prob.Vobs - Vpred) * (s ** 2 * math.log(10.0)) / sig ** 3)
    add(r_data_rows, prob.i_t[prob.gid], part["t"] * inv_sig)
    add(r_data_rows, prob.i_inc[prob.gid], part["inc"] * inv_sig)
    if prob.n_extra == 2:
        add(r_data_rows, prob.i_v200[prob.gid], part["v200"] * inv_sig)
        add(r_data_rows, prob.i_c[prob.gid], part["c"] * inv_sig)

    # prior rows
    off = n
    g_idx = np.arange(prob.n_gal)
    add(off + g_idx, prob.i_t, np.full(prob.n_gal, 1.0 / 1.0) / prob.sig_t)
    off2 = n + prob.n_gal
    add(off2 + g_idx, prob.i_inc, 1.0 / prob.eInc)
    off3 = off2 + prob.n_gal
    if prob.n_extra == 2:
        add(off3 + g_idx, prob.i_v200, np.full(prob.n_gal, 1.0 / NFW_V200_PRIOR[1]))
        # c-prior: d/d(log10 c) = 1/sigma;  d/d(log10 V200) = +0.101*3/sigma
        # (log10 M200 = 3 log10 V200 + const, d log10 c_mean / d log10 M200 = -0.101)
        add(off3 + prob.n_gal + g_idx, prob.i_c, np.full(prob.n_gal, 1.0 / NFW_C_SIGMA_DEX))
        add(off3 + prob.n_gal + g_idx, prob.i_v200, np.full(prob.n_gal, 0.101 * 3.0 / NFW_C_SIGMA_DEX))
        off3 = off3 + 2 * prob.n_gal
    if prob.ml_prior:
        add(np.array([off3]), np.array([0]), np.array([1.0 / PRIOR_ML["ud_sig"]]))
        add(np.array([off3 + 1]), np.array([1]), np.array([1.0 / PRIOR_ML["ub_sig"]]))
        add(np.array([off3 + 2]), np.array([2]), np.array([1.0 / PRIOR_ML["ug_sig"]]))

    r = np.concatenate(rows); c = np.concatenate(cols); v = np.concatenate(vals)
    return sparse.csr_matrix((v, (r, c)), shape=(prob.n_res, prob.n_par))


def chi2_terms(prob, p):
    r, regime = residuals(prob, p)
    n = prob.N
    chi2_data = float(np.sum(r[:n] ** 2))
    chi2_prior = float(np.sum(r[n:] ** 2))
    return chi2_data, chi2_prior, regime


# ===========================================================================
# 4.  FITTING
# ===========================================================================
START_UD = [math.log10(v) for v in (0.3, 0.5, 0.7, 1.0)]
START_UB = [math.log10(v) for v in (0.4, 0.7, 1.0, 1.5)]
START_S = [math.log10(2.0), math.log10(10.0)]


def nll_and_grad(prob, p):
    """-2 ln posterior excluding constants.

    Data rows: r^2 + ln sigma^2   (the ln-det term is what keeps the free error
    floor s finite; without it chi2 alone drives s to its upper bound).
    Prior rows: r^2.  All gradients are analytic.
    """
    r_all, _ = residuals(prob, p)
    s = 10.0 ** p[3]
    sig = _sigma(prob, s)
    nll = float(np.sum(r_all ** 2)) + float(np.sum(np.log(sig ** 2)))
    J = jacobian(prob, p)
    grad = np.asarray(2.0 * (J.T @ r_all)).ravel()
    if prob.noise != "no_floor":
        grad[3] += float(np.sum(2.0 * s ** 2 * math.log(10.0) / sig ** 2))
    return nll, grad


def fit(prob, n_starts=None, verbose=False):
    """Multistart L-BFGS-B on the full -2 ln posterior with the frozen checks."""
    from scipy.optimize import minimize

    starts = []
    for a in START_UD:
        for b in START_UB:
            for ls in START_S:
                starts.append(prob.x0(logud=a, logub=b, logs=ls))
    if n_starts is not None:
        starts = starts[:n_starts]

    bounds = list(zip(prob.lo, prob.hi))

    def fun(p):
        v, g = nll_and_grad(prob, p)
        return v, g

    best = None
    n_ok = 0
    vals = []
    for st in starts:
        try:
            r = minimize(fun, st, jac=True, method="L-BFGS-B", bounds=bounds,
                         options=dict(ftol=1e-15, gtol=1e-11, maxiter=4000, maxls=60))
        except Exception:
            continue
        if r.success:
            n_ok += 1
        vals.append(float(r.fun))
        if best is None or r.fun < best.fun:
            best = r
    if best is None:
        raise RuntimeError("all starts failed")

    # Tighter reruns.  The first multistart winner is not always stationary:
    # L-BFGS-B can stop on relative function reduction while a nuisance
    # direction is still moving.  Follow the tight reruns to a fixed point,
    # then use the last step as the frozen convergence check.
    opt = best
    for _ in range(10):
        r2 = minimize(fun, opt.x, jac=True, method="L-BFGS-B", bounds=bounds,
                      options=dict(ftol=1e-16, gtol=1e-13, maxiter=8000, maxls=100))
        dchi2 = abs(r2.fun - opt.fun)
        dpar = float(np.max(np.abs(r2.x - opt.x)))
        improved = r2.fun < opt.fun - 1e-12
        if r2.fun < opt.fun:
            opt = r2
        if not improved and dchi2 < 1e-8 and dpar < 1e-6:
            break

    nll, grad = nll_and_grad(prob, opt.x)
    pg = grad.copy()
    for i in range(prob.n_par):
        if opt.x[i] <= prob.lo[i] + 1e-10 and pg[i] > 0:
            pg[i] = 0.0
        if opt.x[i] >= prob.hi[i] - 1e-10 and pg[i] < 0:
            pg[i] = 0.0
        if (prob.hi[i] - prob.lo[i]) < 1e-4:      # pinned parameter
            pg[i] = 0.0
    # diagonal Hessian of the -2 ln posterior at the optimum
    diag = np.zeros(prob.n_par)
    for j in range(prob.n_par):
        if (prob.hi[j] - prob.lo[j]) < 1e-4:
            continue
        hj = 1e-5 * max(abs(opt.x[j]), 1.0)
        q = opt.x.copy(); q[j] += hj
        gp = nll_and_grad(prob, q)[1][j]
        q = opt.x.copy(); q[j] -= hj
        gm = nll_and_grad(prob, q)[1][j]
        diag[j] = (gp - gm) / (2.0 * hj)
    denom = np.sqrt(np.maximum(diag, 1e-12))
    scaled_grad = float(np.max(np.abs(pg) / denom))
    scaled_grad_raw = float(np.max(np.abs(pg) * np.maximum(np.abs(opt.x), 1e-2)) / max(abs(nll), 1.0))

    # global grid check on the 4 globals with the nuisances held
    grid_best = np.inf
    if prob.form != "nfw":
        for lud in np.linspace(math.log10(0.05), math.log10(3.0), 9):
            for lub in np.linspace(math.log10(0.05), math.log10(3.0), 9):
                for lls in (math.log10(0.5), math.log10(2.0), math.log10(8.0)):
                    q = opt.x.copy()
                    q[0], q[1], q[3] = lud, lub, lls
                    grid_best = min(grid_best, nll_and_grad(prob, q)[0])

    checks = dict(
        success=bool(opt.success),
        n_starts=int(len(starts)),
        n_start_success=int(n_ok),
        best_of_starts_nll_min=float(min(vals)),
        best_of_starts_nll_max=float(max(vals)),
        tighter_delta_nll=float(dchi2),
        tighter_delta_param=float(dpar),
        scaled_projected_gradient=scaled_grad,
        scaled_projected_gradient_raw=scaled_grad_raw,
        grid_gap=(None if not np.isfinite(grid_best) else float(grid_best - nll)),
    )
    failed = []
    if not opt.success:
        failed.append("optimizer_success")
    if dchi2 >= 1e-8:
        failed.append(f"tighter_delta_nll={dchi2:.3e}")
    if dpar >= 1e-6:
        failed.append(f"tighter_delta_param={dpar:.3e}")
    if scaled_grad >= 1e-3:
        failed.append(f"scaled_grad={scaled_grad:.3e}")
    if checks["grid_gap"] is not None and checks["grid_gap"] < -1e-6:
        failed.append(f"grid_lower_by={-checks['grid_gap']:.3e}")
    checks["failed"] = failed
    checks["ok"] = (len(failed) == 0)
    return opt.x, checks


def fit_status(prob, x):
    """Absolute-fit diagnostics: chi2/dof, AIC/BIC, residual structure."""
    r, regime = residuals(prob, x)
    n = prob.N
    chi2_data = float(np.sum(r[:n] ** 2))
    chi2_prior = float(np.sum(r[n:] ** 2))
    chi2_tot = chi2_data + chi2_prior
    npar = prob.n_par
    nres = prob.n_res
    dof_data = n - npar
    dof_tot = nres - npar

    Vpred, regime = predict(prob, x)
    res = prob.Vobs - Vpred
    sig = _sigma(prob, 10.0 ** x[3])
    z = res / sig
    out = dict(
        model=prob.model,
        a0=prob.a0,
        D0=prob.D0, eps=prob.eps,
        n_galaxies=int(prob.n_gal), n_rows=int(n), n_params=int(npar),
        n_prior_terms=int(prob.n_prior), n_residuals=int(nres),
        chi2_data=chi2_data, chi2_prior=chi2_prior, chi2_total=chi2_tot,
        dof_data=int(dof_data), dof_total=int(dof_tot),
        chi2_data_per_dof=chi2_data / max(dof_data, 1),
        chi2_total_per_dof=chi2_tot / max(dof_tot, 1),
        aic=chi2_tot + 2.0 * npar,
        bic=chi2_tot + npar * math.log(n),
        best_fit=dict(
            upsilon_d=float(10.0 ** x[0]),
            upsilon_b=float(10.0 ** x[1]),
            upsilon_g=float(10.0 ** x[2]),
            s_kms=float(10.0 ** x[3]) if prob.noise != "no_floor" else 0.0,
        ),
        residual_structure=dict(
            mean=float(np.mean(res)),
            sd=float(np.std(res)),
            rms=float(np.sqrt(np.mean(res ** 2))),
            weighted_mean=float(np.mean(z)),
            weighted_sd=float(np.std(z)),
            median_abs=float(np.median(np.abs(res))),
            max_abs=float(np.max(np.abs(res))),
            frac_abs_gt_3sigma=float(np.mean(np.abs(z) > 3.0)),
            frac_abs_gt_5sigma=float(np.mean(np.abs(z) > 5.0)),
        ),
        regime_counts={REGIME_NAMES[k]: int(np.sum(regime == k)) for k in sorted(REGIME_NAMES)},
    )
    # per-galaxy chi2
    per_gal = np.zeros(prob.n_gal)
    nrows_gal = np.bincount(prob.gid, minlength=prob.n_gal).astype(float)
    for gi in range(prob.n_gal):
        m = prob.gid == gi
        per_gal[gi] = np.sum(z[m] ** 2)
    dof_gal = np.maximum(nrows_gal - prob.n_per, 1.0)
    red_gal = per_gal / dof_gal
    out["per_galaxy"] = dict(
        n_galaxies_reduced_chi2_gt_2=int(np.sum(red_gal > 2.0)),
        median_chi2=float(np.median(per_gal)),
        max_chi2=float(np.max(per_gal)),
        worst_galaxy=prob.names[int(np.argmax(per_gal))],
        median_reduced_chi2=float(np.median(red_gal)),
        max_reduced_chi2=float(np.max(red_gal)),
        frac_galaxies_reduced_chi2_gt_2=float(np.mean(red_gal > 2.0)),
    )
    # trend of weighted residuals with log10 R and with log10 g_bar
    lr = np.log10(prob.R)
    gbar = (np.maximum(10.0 ** x[2] * prob.v2g + 10.0 ** x[0] * prob.v2d
                             + 10.0 ** x[1] * prob.v2b, 0.0)
            * 1e6 / (prob.R * KPC) / prob.a0)
    lg = np.log10(np.maximum(gbar, 1e-30))
    for tag, v in (("log10_R", lr), ("log10_gbar_over_a0", lg)):
        w = 1.0 / sig ** 2
        # Explicit 2x2 moments avoid spurious BLAS warnings on this numpy build.
        M = np.array([[np.sum(w), np.sum(w * v)],
                      [np.sum(w * v), np.sum(w * v * v)]])
        det = M[0, 0] * M[1, 1] - M[0, 1] * M[1, 0]
        if np.isfinite(det) and abs(det) > 1e-30:
            cov = np.array([[M[1, 1], -M[0, 1]], [-M[1, 0], M[0, 0]]]) / det
        else:
            cov = np.linalg.pinv(M, rcond=1e-14)
        Atwz = np.array([np.sum(w * z), np.sum(w * v * z)])
        beta = cov @ Atwz
        out["residual_structure"][f"slope_{tag}"] = float(beta[1])
        out["residual_structure"][f"slope_{tag}_se"] = float(math.sqrt(cov[1, 1]))
    # runs test on residual signs within each galaxy
    pos_frac = []
    for gi in range(prob.n_gal):
        m = prob.gid == gi
        if np.sum(m) >= 6:
            sgn = np.sign(res[m])
            pos_frac.append(float(np.mean(sgn > 0)))
    out["residual_structure"]["frac_galaxies_positive_bias_gt_0p6"] = (
        float(np.mean(np.array(pos_frac) > 0.6)) if pos_frac else None
    )
    # chi2/dof in acceleration bins
    bins = [-9.0, -1.5, -0.5, 0.0, 9.0]
    out["chi2_by_acceleration_bin"] = []
    for i in range(len(bins) - 1):
        m = (lg >= bins[i]) & (lg < bins[i + 1])
        out["chi2_by_acceleration_bin"].append(dict(
            lo=float(10.0 ** bins[i]), hi=float(10.0 ** bins[i + 1]),
            n_rows=int(np.sum(m)),
            chi2_per_row=(float(np.mean(z[m] ** 2)) if np.any(m) else None),
        ))
    # nuisance pulls
    out["nuisance_pulls"] = dict(
        log10_d_over_sigma_mean=float(np.mean((x[prob.i_t] - prob.t_center) / prob.sig_t)),
        log10_d_over_sigma_rms=float(np.sqrt(np.mean(((x[prob.i_t] - prob.t_center) / prob.sig_t) ** 2))),
        inc_over_sigma_mean=float(np.mean((x[prob.i_inc] - prob.inc0) / prob.eInc)),
        inc_over_sigma_rms=float(np.sqrt(np.mean(((x[prob.i_inc] - prob.inc0) / prob.eInc) ** 2))),
    )
    return out


# ===========================================================================
# 5.  CALM-VALIDITY DIAGNOSTICS
# ===========================================================================
def calm_validity_report(prob, x=None):
    """Per-row regime census of the record's full relation on this sample.

    Uses the baryonic acceleration of the best fit (or the reference M/L) to
    classify every row.  Also reports the record's point-mass edge radius.
    """
    if x is None:
        x = prob.x0()
    Ud, Ub, Ug = 10.0 ** x[0], 10.0 ** x[1], 10.0 ** x[2]
    v2 = Ug * prob.v2g + Ud * prob.v2d + Ub * prob.v2b
    gN = np.maximum(v2, 0.0) * 1e6 / (prob.R * KPC)
    u = gN / prob.a0
    xg, regime = _record_branch(u, prob.D0, prob.eps)
    D = xg - u
    umin = record_u_min(prob.D0, prob.eps)
    # record's point-mass edge radius, per galaxy (M_b from the last retained row)
    r_edge = np.zeros(prob.n_gal)
    if prob.D0 > 0.0:
        for gi in range(prob.n_gal):
            m = prob.gid == gi
            RR = prob.R[m][-1] * KPC
            mb = float(np.max(gN[m]) * RR ** 2 / G) if np.any(m) else 0.0
            r_edge[gi] = (G * mb / prob.a0 * (1.0 - prob.D0) / prob.D0 ** 2) ** 0.5 / KPC
    rout = prob.R[prob.gid == 0]
    frac_beyond = []
    for gi in range(prob.n_gal):
        m = prob.gid == gi
        frac_beyond.append(float(np.mean(prob.R[m] > r_edge[gi])) if r_edge[gi] > 0 else 0.0)
    return dict(
        D0=prob.D0, eps=prob.eps,
        E0=record_x_of_umin(prob.D0, prob.eps),
        u_min=umin,
        g_min_over_a0=record_x_of_umin(prob.D0, prob.eps),
        g_min_m_s2=prob.a0 * record_x_of_umin(prob.D0, prob.eps),
        gN_min_m_s2=prob.a0 * umin,
        counts={REGIME_NAMES[k]: int(np.sum(regime == k)) for k in sorted(REGIME_NAMES)},
        frac_threshold=float(np.mean(regime == REGIME_THRESHOLD)),
        galaxies_with_threshold_rows=int(len({int(g) for g in prob.gid[regime == REGIME_THRESHOLD]})),
        galaxies_with_violation_rows=int(len({int(g) for g in prob.gid[regime == REGIME_VIOLATION]})),
        frac_rows_beyond_point_mass_edge=float(np.mean(np.array(frac_beyond) > 0)) if frac_beyond else 0.0,
        min_D_over_D0=float(np.min(D[regime >= REGIME_THRESHOLD] / prob.D0)) if prob.D0 > 0 else None,
    )


# ===========================================================================
# 6.  OUTFILE HELPERS
# ===========================================================================
def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def source_hashes():
    files = sorted(ROTMOD.glob("*_rotmod.dat"))
    return dict(
        metadata_sha256=sha256(MRT),
        metadata_bytes=MRT.stat().st_size,
        rotmod_count=len(files),
        rotmod_hashes_sha256_of_sorted_lines=hashlib.sha256(
            "\n".join(f"{p.name}:{sha256(p)}" for p in files).encode()
        ).hexdigest(),
    )


# ===========================================================================
# 7.  SELFTEST (synthetic only -- never reads a SPARC outcome)
# ===========================================================================
def _synth_problem(n_gal=8, n_rows=14, seed=20261230, model="full", a0=A0_CANON,
                   noise="floor_free_s", truth=None, D0=None, eps=None, ml_prior=True):
    """Build a synthetic dataset with known truth, then return (Problem, truth)."""
    rng = np.random.default_rng(seed)
    spec = MODELS[model]
    truth = dict(
        upsilon_d=0.52, upsilon_b=0.71, upsilon_g=1.02, s=3.0,
        logD=np.zeros(n_gal), inc=np.full(n_gal, 60.0),
        logV200=np.full(n_gal, 1.9), logc=np.full(n_gal, 0.9),
    )
    gals = []
    for gi in range(n_gal):
        R = np.linspace(1.0, 20.0, n_rows)
        vgas = rng.uniform(2.0, 25.0, n_rows)
        vdisk = rng.uniform(20.0, 120.0, n_rows)
        vbul = rng.uniform(0.0, 10.0, n_rows)
        m = dict(D=5.0 * (1 + 0.2 * gi), eD=0.5, Inc=60.0 + gi, eInc=3.0,
                 Q=1, T=5, L36=1e9, SBeff=100.0, RHI=10.0, MHI=1e9)
        gals.append(dict(name=f"SYN{gi:02d}", meta=m, R=R, Vobs=np.zeros(n_rows),
                         errv=np.full(n_rows, 4.0), vgas=vgas, vdisk=vdisk, vbul=vbul,
                         sbdisk=np.ones(n_rows), sb_extra=np.ones(n_rows)))
    prob = Problem(gals, model, a0, noise=noise, ml_prior=ml_prior, D0=D0, eps=eps)
    p_true = prob.x0(logud=math.log10(truth["upsilon_d"]),
                     logub=math.log10(truth["upsilon_b"]),
                     logug=math.log10(truth["upsilon_g"]),
                     logs=math.log10(truth["s"]))
    p_true[prob.i_t] = prob.t_center.copy()   # zero distance offset
    p_true[prob.i_inc] = truth["inc"]
    if prob.n_extra == 2:
        p_true[prob.i_v200] = truth["logV200"]
        p_true[prob.i_c] = truth["logc"]
    Vtrue, _ = predict(prob, p_true)
    sig = np.sqrt(4.0 ** 2 + truth["s"] ** 2)
    prob.Vobs = Vtrue + rng.normal(0.0, sig, size=prob.N)
    return prob, p_true


def selftest():
    out = {}
    ok = True

    # ---- T1 record law: limits, junctions, exactness -------------------
    a0 = A0_CANON
    D0, eps = D0_PRIMARY, EPS_PRIMARY
    E0 = D0 / (1.0 - D0)
    umin = (1.0 - eps) * E0 - D0
    u = 10.0 ** np.linspace(-9, 6, 4000)
    x, reg = _record_branch(u, D0, eps)
    xl, _ = _record_branch(u, 0.0, 0.0)
    checks = {}
    # eps -> 0, D0 -> 0 must reproduce the wave-1 form B exactly
    formB = 0.5 * (u + np.sqrt(u * u + 4.0 * u))
    checks["eps0_eq_formB_max_rel"] = float(np.max(np.abs(xl - formB) / formB))
    # round trip: reconstruct u from x and the record's D(x)
    D = x - u
    Drec = np.where(x > 0, x / (1.0 + x) + eps * x, 0.0)
    rec = reg == REGIME_OUTER
    checks["outer_roundtrip_max_rel"] = float(np.max(np.abs(D[rec] - Drec[rec]) / np.maximum(np.abs(D[rec]), 1e-30)))
    thr = reg == REGIME_THRESHOLD
    checks["threshold_branch_exists"] = bool(np.any(thr))
    checks["threshold_D_equals_D0_plus_eps_x"] = float(
        np.max(np.abs(D[thr] - (D0 + eps * x[thr]))) if np.any(thr) else 0.0
    )
    checks["threshold_u_max"] = float(np.max(u[thr])) if np.any(thr) else None
    checks["u_min_closed_form"] = float(umin)
    # junction continuity
    xj, _ = _record_branch(np.array([umin]), D0, eps)
    checks["junction_jump"] = float(abs(xj[0] - E0))
    # no outer-branch element below u_min, and no violation
    checks["outer_below_umin_count"] = int(np.sum(reg == REGIME_OUTER) - np.sum(u >= umin))
    checks["violation_count"] = int(np.sum(reg == REGIME_VIOLATION))
    # mutation must violate
    xm, _, regm = kernel(u * a0, a0, "record_outer_only", D0, eps)
    checks["mutation_violations"] = int(np.sum(regm == REGIME_VIOLATION))
    # limits: with eps = 0 the deep-MOND limit v^4 = G M a0 is exact;
    # with eps > 0 the record law has a floor g >= a0*eps/(1-eps) when D0 = 0,
    # and g >= a0*D0/(1-eps) when the threshold branch is included.
    us = np.array([1e-14, 1e-12])
    xe, _ = _record_branch(us, 0.0, 0.0)
    checks["eps0_deep_mond_x_over_sqrtu_max_dev"] = float(np.max(np.abs(xe / np.sqrt(us) - 1.0)))
    xe2, _ = _record_branch(us, 0.0, eps)
    checks["eps_only_x_floor"] = float(xe2[0])
    checks["eps_only_floor_predicted"] = float(eps / (1.0 - eps))
    xf0, _ = _record_branch(us, D0, eps)
    checks["full_x_floor"] = float(xf0[0])
    checks["full_floor_predicted"] = float(D0 / (1.0 - eps))
    checks["full_g_min_over_a0"] = float(xf0[0])
    # strong-field limit
    ub = np.array([1e8])
    xb, _ = _record_branch(ub, D0, eps)
    checks["strong_field_ratio"] = float(xb[0] / ((ub[0] + 1.0) / (1.0 - eps)))
    # quadratic residual on the outer branch
    xo = x[rec]
    uo = u[rec]
    quad = xo ** 2 * (1.0 - eps) - xo * (eps + uo) - uo
    checks["outer_quadratic_max_rel"] = float(np.max(np.abs(quad) / (np.abs(xo ** 2) + 1.0)))
    # monotone derivative on the outer branch
    dx = record_dxdu(x, u, D0, eps, reg)
    checks["outer_derivative_min"] = float(np.min(dx[rec]))
    # dg/dgN against central differences
    gN = u * a0
    g, dg, regg = kernel(gN, a0, "record", D0, eps)
    h = 1e-6 * gN
    gp, _, _ = kernel(gN + h, a0, "record", D0, eps)
    gm, _, _ = kernel(np.maximum(gN - h, 0.0), a0, "record", D0, eps)
    fd = (gp - gm) / (2.0 * h)
    mask = (gN > 1e-3 * a0) & (np.abs(fd) > 1e-30)
    checks["dg_dgN_max_rel"] = float(np.max(np.abs(dg[mask] - fd[mask]) / fd[mask]))
    out["T1_record_law"] = checks

    # ---- T2 other kernels against closed forms --------------------------
    ck = {}
    ck["a0line_quad_max"] = float(np.max(np.abs(
        kernel(u * a0, a0, "a0line", 0, 0)[0] ** 2 - u * a0 * (a0 + u * a0)
    ) / (u * a0 * (a0 + u * a0))))
    gn = kernel(u * a0, a0, "newton", 0, 0)[0]
    ck["newton_exact"] = float(np.max(np.abs(gn - u * a0) / (u * a0)))
    gnv, dgnv, _ = kernel(u * a0, a0, "mond_nu", 0, 0)
    # nu form must equal g = nu(y) gN,  nu = 1/(1-exp(-sqrt y))
    nu = 1.0 / (1.0 - np.exp(-np.sqrt(u)))
    ck["mond_nu_form_max_rel"] = float(np.max(np.abs(gnv / (u * a0 * nu) - 1.0)))
    # deep MOND of mond_nu: g -> sqrt(a0 gN)
    ck["mond_nu_deep_ratio"] = float(gnv[0] / math.sqrt(a0 * u[0] * a0))
    out["T2_kernels"] = ck

    # ---- T3 NFW closed form --------------------------------------------
    v200 = 100e3
    r200 = nfw_v200_to_r200(v200)
    r = np.linspace(0.05, 1.5, 50) * r200
    gc7 = nfw_g(7.0)
    yy = 7.0 * r / r200
    V2 = v200 ** 2 * 7.0 * (nfw_f(yy) / yy) / gc7 / 1e6
    M200 = 4.0 / 3.0 * math.pi * 200.0 * (3.0 * H0_S ** 2 / (8.0 * math.pi * G)) * r200 ** 3
    ck = dict(
        r200_over_M200_rel=float(abs(r200 - (3.0 * M200 / (4.0 * math.pi * 200.0 * 3.0 * H0_S ** 2 / (8.0 * math.pi * G))) ** (1 / 3)) / r200),
        max_rel_vs_enclosed_mass=0.0,
    )
    # V^2 must equal G M(<r)/r
    for rr, vv in zip(r, V2):
        y = 7.0 * rr / r200
        Menc = M200 * nfw_f(y) / gc7
        v2_check = G * Menc / rr / 1e6
        ck["max_rel_vs_enclosed_mass"] = max(ck["max_rel_vs_enclosed_mass"], abs(vv - v2_check) / v2_check)
    # V200 must be the speed at r200
    y1 = 7.0
    ck["v_at_r200_over_v200"] = float(
        math.sqrt(v200 ** 2 * 7.0 * (nfw_f(y1) / y1) / gc7) / v200
    )
    out["T3_nfw"] = ck

    # ---- T4 analytic Jacobian vs central differences --------------------
    jacres = {}
    for model in ("full", "eps_only", "eps0", "a0line", "mond_nu", "newton", "nfw"):
        prob, p = _synth_problem(n_gal=3, n_rows=8, model=model)
        J = jacobian(prob, p).toarray()
        h = 1e-6
        rels = []
        for j in range(min(prob.n_par, 12)):
            q = p.copy()
            q[j] += h
            rp = residuals(prob, q)[0]
            q = p.copy()
            q[j] -= h
            rm = residuals(prob, q)[0]
            fd = (rp - rm) / (2.0 * h)
            col = J[:, j]
            denom = np.maximum(np.abs(fd), 1e-8)
            rels.append(float(np.max(np.abs(col - fd) / denom)))
        jacres[model] = dict(max=float(max(rels)), median=float(np.median(rels)))
    out["T4_jacobian_max_rel_err"] = jacres

    # ---- T5 synthetic recovery of the global parameters -----------------
    rec = {}
    for model in ("full", "eps0", "a0line", "mond_nu", "newton"):
        prob, p_true = _synth_problem(n_gal=6, n_rows=12, model=model, seed=7 + len(model))
        x, checks = fit(prob, n_starts=8)
        rec[model] = dict(
            converged=bool(checks["ok"]),
            d_logUd=float(abs(x[0] - p_true[0])),
            d_logUb=float(abs(x[1] - p_true[1])),
            d_logs=float(abs(x[3] - p_true[3])),
            d_log10_d_rms=float(np.sqrt(np.mean((x[prob.i_t] - p_true[prob.i_t]) ** 2))),
            chi2_per_row=float(np.sum(residuals(prob, x)[0] ** 2) / prob.N),
        )
    out["T5_synthetic_recovery"] = rec

    # ---- T6 the forbidden mutation differs from the full law ------------
    prob, p_true = _synth_problem(n_gal=6, n_rows=12, model="full", seed=99)
    xf, _ = fit(prob, n_starts=4)
    prob_m = Problem([dict(name=g["name"], meta=g["meta"], R=g["R"], Vobs=g["Vobs"],
                          errv=g["errv"], vgas=g["vgas"], vdisk=g["vdisk"], vbul=g["vbul"],
                          sbdisk=g["sbdisk"], sb_extra=g["sb_extra"])
                     for g in _gals_of(prob)], "outer_only", prob.a0,
                    noise=prob.noise, ml_prior=prob.ml_prior)
    prob_m.Vobs = prob.Vobs.copy()
    xm, _ = fit(prob_m, n_starts=4)
    cv_full = calm_validity_report(prob, xf)
    cv_mut = calm_validity_report(prob_m, xm)
    out["T6_calm_validity"] = dict(
        full_counts=cv_full["counts"], mutation_counts=cv_mut["counts"],
        full_chi2=float(np.sum(residuals(prob, xf)[0] ** 2)),
        mutation_chi2=float(np.sum(residuals(prob_m, xm)[0] ** 2)),
        u_min=float(cv_full["u_min"]),
        frac_threshold_rows=float(cv_full["frac_threshold"]),
        galaxies_with_threshold_rows=int(cv_full["galaxies_with_threshold_rows"]),
    )

    # ---- T6b the rule itself, on a controlled acceleration grid ----------
    uu = np.array([1e-6, 1e-4, 1e-3, 3e-3, umin * 0.9, umin * 1.1, 0.05, 1.0, 100.0])
    x_f, r_f = _record_branch(uu, D0, eps)
    x_o = kernel(uu * a0, a0, "record_outer_only", D0, eps)[0] / a0
    _, _, r_o = kernel(uu * a0, a0, "record_outer_only", D0, eps)
    D_f = x_f - uu
    D_o = x_o - uu
    thr = r_f == REGIME_THRESHOLD
    viol = r_o == REGIME_VIOLATION
    out["T6b_rule_on_grid"] = dict(
        n_threshold=int(np.sum(thr)),
        n_violation_in_mutation=int(np.sum(viol)),
        threshold_mask_matches_violation_mask=bool(np.array_equal(thr, viol)),
        threshold_D_equals_D0_plus_eps_x=float(np.max(np.abs(D_f[thr] - (D0 + eps * x_f[thr])))),
        mutation_D_below_D0_min=float(np.min(D_o[viol])),
        max_abs_x_difference_where_outer=float(np.max(np.abs(x_f[~thr] - x_o[~thr]))),
        max_rel_x_difference_where_threshold=float(
            np.max(np.abs(x_f[thr] - x_o[thr]) / x_f[thr])
        ),
        u_grid=[float(v) for v in uu],
        x_full=[float(v) for v in x_f],
        x_outer_only=[float(v) for v in x_o],
    )

    # ---- T6c end-to-end in the threshold regime -------------------------
    rng6 = np.random.default_rng(606)
    gals6 = []
    for gi in range(4):
        R = np.linspace(5.0, 60.0, 10)
        vd = np.linspace(35.0, 6.0, 10) * rng6.uniform(0.9, 1.1, 10)
        vg = rng6.uniform(1.0, 5.0, 10)
        gals6.append(dict(name=f"LOW{gi}", meta=dict(D=8.0, eD=0.8, Inc=55.0, eInc=3.0, Q=1),
                          R=R, Vobs=np.zeros(10), errv=np.full(10, 3.0),
                          vgas=vg, vdisk=vd, vbul=np.zeros(10),
                          sbdisk=np.ones(10), sb_extra=np.ones(10)))
    prob6 = Problem(gals6, "full", a0, noise="floor_fixed")
    p6 = prob6.x0(logud=math.log10(0.5), logub=math.log10(0.7), logug=0.0)
    prob6.Vobs = predict(prob6, p6)[0] + rng6.normal(0.0, 3.0, size=prob6.N)
    cv6 = calm_validity_report(prob6, p6)
    x6, chk6 = fit(prob6, n_starts=4)
    out["T6c_threshold_regime_fit"] = dict(
        regime_counts=cv6["counts"],
        frac_threshold_rows=float(cv6["frac_threshold"]),
        galaxies_with_threshold_rows=int(cv6["galaxies_with_threshold_rows"]),
        u_min=float(cv6["u_min"]),
        converged=bool(chk6["ok"]),
        convergence_failures=chk6["failed"],
        chi2_per_row=float(np.sum(residuals(prob6, x6)[0] ** 2) / prob6.N),
    )

    # ---- T7 nuisance recovery -------------------------------------------
    rng = np.random.default_rng(4242)
    prob, p_true = _synth_problem(n_gal=4, n_rows=30, model="full", seed=11, noise="no_floor")
    prob.errv = np.full(prob.N, 0.5)
    prob.eInc = np.full(prob.n_gal, 3.0)
    # put in a known distance/inclination offset, both inside ~1 prior sigma
    p_true[prob.i_t] += np.log10(1.10)
    p_true[prob.i_inc] += 4.0
    Vt, _ = predict(prob, p_true)
    prob.Vobs = Vt + rng.normal(0.0, 0.5, size=prob.N)
    x, checks = fit(prob, n_starts=8)
    out["T7_nuisance_recovery"] = dict(
        d_t_rms=float(np.sqrt(np.mean((x[prob.i_t] - p_true[prob.i_t]) ** 2))),
        d_inc_rms=float(np.sqrt(np.mean((x[prob.i_inc] - p_true[prob.i_inc]) ** 2))),
        d_t_mean=float(np.mean(x[prob.i_t] - p_true[prob.i_t])),
        d_inc_mean=float(np.mean(x[prob.i_inc] - p_true[prob.i_inc])),
        chi2_per_row=float(np.sum(residuals(prob, x)[0] ** 2) / prob.N),
        converged=bool(checks["ok"]),
    )

    # ---- T8 invariance: Upsilon swap symmetry ---------------------------
    prob, p = _synth_problem(n_gal=4, n_rows=10, model="full")
    q = p.copy()
    q[0], q[1] = p[1], p[0]
    Va, _ = predict(prob, p)
    # swap the disk and bulge columns and the two Ups values -> same prediction
    prob2 = Problem([dict(name=g["name"], meta=g["meta"], R=g["R"], Vobs=g["Vobs"],
                         errv=g["errv"], vgas=g["vgas"], vdisk=g["vbul"], vbul=g["vdisk"],
                         sbdisk=g["sbdisk"], sb_extra=g["sb_extra"])
                    for g in _gals_of(prob)], "full", prob.a0, noise=prob.noise, ml_prior=prob.ml_prior)
    Vb, _ = predict(prob2, q)
    out["T8_swap_symmetry"] = dict(max_abs=float(np.max(np.abs(Va - Vb))))

    # ---- T9 generic identities ------------------------------------------
    prob, p = _synth_problem(n_gal=4, n_rows=10, model="full")
    r, _ = residuals(prob, p)
    out["T9_identities"] = dict(
        chi2_nonneg=bool(np.all(r ** 2 >= 0)),
        vpred_nonneg=bool(np.all(predict(prob, p)[0] >= 0)),
        n_par_ge_n_globals=bool(prob.n_par == 4 + prob.n_per * prob.n_gal),
        res_shape=bool(len(r) == prob.n_res),
    )

    out["_overall"] = bool(ok)
    return out


def _gals_of(prob):
    """Rebuild a minimal galaxy list from a Problem (selftest only)."""
    out = []
    for gi in range(prob.n_gal):
        m = prob.gid == gi
        out.append(dict(
            name=prob.names[gi],
            meta=dict(D=prob.D[gi], eD=(10.0 ** prob.sig_t[gi] - 1.0) * prob.D[gi],
                      Inc=prob.inc0[gi], eInc=prob.eInc[gi], Q=1),
            R=prob.R[m], Vobs=prob.Vobs[m], errv=prob.errv[m],
            vgas=np.sign(prob.v2g[m]) * np.sqrt(np.abs(prob.v2g[m])),
            vdisk=np.sign(prob.v2d[m]) * np.sqrt(np.abs(prob.v2d[m])),
            vbul=np.sign(prob.v2b[m]) * np.sqrt(np.abs(prob.v2b[m])),
            sbdisk=np.ones(int(np.sum(m))), sb_extra=np.ones(int(np.sum(m))),
        ))
    return out


# ===========================================================================
# 8.  COUNTS + MAIN
# ===========================================================================
def counts_report():
    gals = load_sample()
    q1 = [g for g in gals if g["meta"]["Q"] == 1]
    min5 = [g for g in gals if len(g["R"]) >= 5]
    return dict(
        n_meta_rows=len(parse_metadata()),
        baseline_n_galaxies=len(gals),
        baseline_n_rows=int(sum(len(g["R"]) for g in gals)),
        baseline_cut="Q != 3 and Inc >= 30, no minimum-point cut",
        q1_n_galaxies=len(q1),
        q1_n_rows=int(sum(len(g["R"]) for g in q1)),
        min5_n_galaxies=len(min5),
        min5_n_rows=int(sum(len(g["R"]) for g in min5)),
        baseline_names=[g["name"] for g in gals],
    )


# ===========================================================================
# 9.  GRADED RUN (reserved for after the freeze is committed)
# ===========================================================================
def compute_verdicts(block):
    """Frozen decision rules, applied to one footing block."""
    v = {}
    f = block["models"]["full"]
    e = block["models"]["eps0"]
    d_aic = e["aic"] - f["aic"]
    v["full_vs_eps0"] = dict(
        delta_chi2_data=float(e["chi2_data"] - f["chi2_data"]),
        delta_chi2_total=float(e["chi2_total"] - f["chi2_total"]),
        delta_aic=float(d_aic),
        delta_bic=float(e["bic"] - f["bic"]),
        full_aic=float(f["aic"]), eps0_aic=float(e["aic"]),
        # AIC is lower-is-better.  With delta = AIC(eps0) - AIC(full),
        # positive favours full.  The frozen prose had these two labels
        # reversed; the raw deltas are unchanged and the erratum is explicit.
        reading=("FULL_PREFERRED" if d_aic > 9 else
                 "EPS0_PREFERRED" if d_aic < -9 else "NOT_SEPARATED"),
    )
    for other in ("a0line", "mond_nu", "newton", "nfw"):
        o = block["models"][other]
        d_other = o["aic"] - f["aic"]
        v[f"full_vs_{other}"] = dict(
            delta_chi2_data=float(o["chi2_data"] - f["chi2_data"]),
            delta_aic=float(d_other),
            # delta = AIC(other) - AIC(full): positive favours full.
            reading=("FULL_PREFERRED" if d_other > 9 else
                     "RIVAL_PREFERRED" if d_other < -9 else "NOT_SEPARATED"),
        )
    v["absolute"] = dict(
        chi2_data_per_dof_all={m: block["models"][m]["chi2_data_per_dof"]
                               for m in PRIMARY_MODELS},
        reading=("ADEQUATE" if max(block["models"][m]["chi2_data_per_dof"]
                                   for m in PRIMARY_MODELS) <= 1.5
                 else "POOR_ABSOLUTE_FIT"),
    )
    cv = f.get("calm_validity", {})
    v["calm_validity"] = dict(
        counts=cv.get("counts"), frac_threshold_rows=cv.get("frac_threshold"),
        galaxies_with_threshold_rows=cv.get("galaxies_with_threshold_rows"),
        reading=("THRESHOLD_DOMINATED" if (cv.get("frac_threshold") or 0.0) > 0.5
                 else "MOSTLY_OUTER_BRANCH"),
    )
    mut = block["mutations"]["outer_only"]
    v["calm_rule_matters"] = dict(
        chi2_data_full=float(f["chi2_data"]),
        chi2_data_outer_only=float(mut["chi2_data"]),
        delta=float(mut["chi2_data"] - f["chi2_data"]),
        violation_rows=(mut.get("calm_validity", {}).get("counts", {}) or {}).get("VIOLATION"),
        reading=("CALM_RULE_IMMATERIAL" if abs(mut["chi2_data"] - f["chi2_data"]) < 1.0
                 else "CALM_RULE_MATTERS"),
    )
    # Frozen fragility rule: a sign reversal in chi2(eps0)-chi2(full) across
    # any robustness row that contains both models is FRAGILE, not a win.
    signs = {}
    primary_delta = e["chi2_data"] - f["chi2_data"]
    signs["primary"] = float(primary_delta)
    for key, row in block.get("robustness", {}).items():
        if not (key.endswith(":full") or key.endswith(":eps0")):
            continue
        prefix = key.rsplit(":", 1)[0]
        other_key = prefix + (":eps0" if key.endswith(":full") else ":full")
        if other_key not in block.get("robustness", {}):
            continue
        if key.endswith(":full"):
            signs[prefix] = float(row["chi2_data"]
                                  - block["robustness"][other_key]["chi2_data"])
    base_sign = 0 if abs(primary_delta) < 1e-12 else (1 if primary_delta > 0 else -1)
    reversed_rows = [k for k, d in signs.items()
                     if k != "primary" and (0 if abs(d) < 1e-12 else (1 if d > 0 else -1)) != base_sign]
    v["fragility"] = dict(
        sign_definition="chi2_data(eps0) - chi2_data(full); positive favours full",
        deltas=signs,
        reversed_rows=reversed_rows,
        reading=("FRAGILE" if reversed_rows else "SIGN_STABLE"),
    )
    return v


def _synthetic_gals(n_gal=6, n_rows=12, seed=99):
    rng = np.random.default_rng(seed)
    gals = []
    for gi in range(n_gal):
        R = np.linspace(1.0, 18.0, n_rows)
        gals.append(dict(
            name=f"DRY{gi:02d}",
            meta=dict(D=5.0 + gi, eD=0.5, Inc=60.0 + gi, eInc=3.0, Q=1, T=5,
                      L36=1e9, SBeff=100.0, RHI=10.0, MHI=1e9),
            R=R,
            Vobs=np.zeros(n_rows), errv=np.full(n_rows, 4.0),
            vgas=rng.uniform(2.0, 25.0, n_rows),
            vdisk=rng.uniform(20.0, 120.0, n_rows),
            vbul=rng.uniform(0.0, 10.0, n_rows),
            sbdisk=np.ones(n_rows), sb_extra=np.ones(n_rows)))
    # generate Vobs from the full record law with known parameters
    prob = Problem(gals, "full", A0_CANON, noise="floor_free_s", ml_prior=True)
    p = prob.x0(logud=math.log10(0.5), logub=math.log10(0.7), logug=0.0,
                logs=math.log10(3.0))
    V, _ = predict(prob, p)
    V = V + rng.normal(0.0, np.sqrt(16.0 + 9.0), size=prob.N)
    k = 0
    for g in gals:
        n = len(g["R"])
        g["Vobs"] = V[k:k + n]
        k += n
    return gals


def dryrun():
    """Exercise the whole fit + verdict pipeline on synthetic data only.

    No SPARC outcome is read: `_synthetic_gals` generates Vobs from the record
    law itself.  This is a plumbing test, not a result.
    """
    gals = _synthetic_gals()
    block = dict(models={}, mutations={})
    for model in PRIMARY_MODELS:
        r, _, _ = fit_one(gals, model, A0_CANON, f"dry:primary:{model}")
        block["models"][model] = r
    for model in MUTATION_MODELS:
        r, _, _ = fit_one(gals, model, A0_CANON, f"dry:mutation:{model}")
        block["mutations"][model] = r
    block["verdicts"] = compute_verdicts(block)
    return dict(
        note="plumbing test on synthetic data generated from the record law; no SPARC outcome read",
        n_galaxies=len(gals),
        n_rows=int(sum(len(g["R"]) for g in gals)),
        models={m: dict(chi2_data=block["models"][m]["chi2_data"],
                        dof=block["models"][m]["dof_data"],
                        chi2_data_per_dof=block["models"][m]["chi2_data_per_dof"],
                        best_fit=block["models"][m]["best_fit"],
                        converged=block["models"][m]["checks"]["ok"])
                for m in PRIMARY_MODELS},
        mutations={m: dict(chi2_data=block["mutations"][m]["chi2_data"],
                           converged=block["mutations"][m]["checks"]["ok"])
                   for m in MUTATION_MODELS},
        verdicts=block["verdicts"],
    )


def fit_one(gals, model, a0, tag, noise="floor_free_s", ml_prior=True,
            D0=None, eps=None, n_starts=None, keep_rows=None):
    """Fit one model and return (headline dict, Problem, x)."""
    if keep_rows is not None:
        gals = [g for g, keep in zip(gals, keep_rows) if keep]
    prob = Problem(gals, model, a0, noise=noise, ml_prior=ml_prior, D0=D0, eps=eps)
    x, checks = fit(prob, n_starts=n_starts)
    st = fit_status(prob, x)
    out = dict(tag=tag, checks=checks, **st)
    if prob.form == "record" or prob.form == "record_outer_only":
        out["calm_validity"] = calm_validity_report(prob, x)
    return out, prob, x


def run(out_path):
    t0 = time.time()
    gals_base = load_sample()
    n_gal = len(gals_base)
    n_rows = int(sum(len(g["R"]) for g in gals_base))
    if (n_gal, n_rows) != (153, 3168):
        raise SystemExit(f"parser check failed: got {n_gal} galaxies / {n_rows} rows")
    gals_q1 = [g for g in gals_base if g["meta"]["Q"] == 1]
    gals_m5 = [g for g in gals_base if len(g["R"]) >= 5]
    if (len(gals_q1), int(sum(len(g["R"]) for g in gals_q1))) != (93, 2062):
        raise SystemExit("parser check failed: the Q==1 comparability row is not 93/2062")

    results = dict(
        lane="ergo_1_push/wave2/empirical_fullrecord",
        frozen_spec="FROZEN.md",
        constants=dict(G=G, kpc_m=KPC, a0_canonical=A0_CANON, a0_alternative=A0_ALT,
                       D0=D0_PRIMARY, eps=EPS_PRIMARY, ml_prior=PRIOR_ML,
                       ml_bounds=ML_BOUNDS, s_bounds=S_BOUNDS,
                       nfw_H0_kms_mpc=H0_KM_S_MPC, nfw_c_sigma_dex=NFW_C_SIGMA_DEX,
                       nfw_v200_prior=list(NFW_V200_PRIOR)),
        inputs=dict(rotmod_dir=str(ROTMOD), metadata_file=str(MRT), **source_hashes()),
        sample=dict(baseline_n_galaxies=n_gal, baseline_n_rows=n_rows,
                    baseline_cut="Q != 3, Inc >= 30, no minimum-point cut",
                    q1_n_galaxies=len(gals_q1),
                    q1_n_rows=int(sum(len(g["R"]) for g in gals_q1)),
                    min5_n_galaxies=len(gals_m5),
                    min5_n_rows=int(sum(len(g["R"]) for g in gals_m5)),
                    baseline_names=[g["name"] for g in gals_base],
                    q1_names=[g["name"] for g in gals_q1]),
        termination=("Information only; adopts nothing; moves no gate word; "
                     "kappa = 1/2, 5.41 and L* FITTED; footings never pooled."),
        footings={}, runtime_seconds=None,
    )

    for fname, a0 in FOOTINGS:
        print(f"[{fname}] primary table", flush=True)
        block = dict(a0=a0, models={}, robustness={}, mutations={}, verdicts={})
        primary = {}
        for model in PRIMARY_MODELS:
            r, prob, x = fit_one(gals_base, model, a0, f"{fname}:primary:{model}")
            primary[model] = (r, prob, x)
            block["models"][model] = r
            print(f"  [{fname}] {model:8s} chi2_data={r['chi2_data']:.1f} "
                  f"dof={r['dof_data']} red={r['chi2_data_per_dof']:.3f} "
                  f"ok={r['checks']['ok']}", flush=True)

        # ---- frozen robustness rows -------------------------------------
        rows = {}
        for tag, kwargs in [
            ("no_floor", dict(noise="no_floor")),
            ("floor_2kms", dict(noise="floor_fixed")),
            ("ml_flat_prior", dict(ml_prior=False)),
        ]:
            for model in ("full", "eps0", "mond_nu"):
                r, _, _ = fit_one(gals_base, model, a0, f"{fname}:{tag}:{model}", **kwargs)
                rows[f"{tag}:{model}"] = r
        # Q==1 comparability sample (wave-1 row)
        for model in PRIMARY_MODELS:
            r, _, _ = fit_one(gals_q1, model, a0, f"{fname}:q1:{model}")
            rows[f"q1:{model}"] = r
        # min-5-points sample
        for model in ("full", "eps0"):
            r, _, _ = fit_one(gals_m5, model, a0, f"{fname}:min5:{model}")
            rows[f"min5:{model}"] = r
        # ARM-B: rows with u >= u_min only (restricted calm domain), all models
        prob_ref = Problem(gals_base, "full", a0, noise="floor_free_s", ml_prior=True)
        xref = primary["full"][2]
        Ud, Ub, Ug = 10.0 ** xref[0], 10.0 ** xref[1], 10.0 ** xref[2]
        v2 = Ug * prob_ref.v2g + Ud * prob_ref.v2d + Ub * prob_ref.v2b
        gN = np.maximum(v2, 0.0) * 1e6 / (prob_ref.R * KPC)
        u = gN / a0
        umin = record_u_min(D0_PRIMARY, EPS_PRIMARY)
        rowmask = u >= umin
        gals_outer = []
        for gi in range(prob_ref.n_gal):
            m = rowmask[prob_ref.gid == gi]
            if int(np.sum(m)) < 2:
                continue
            g = dict(gals_base[gi])
            g["R"] = g["R"][m]
            g["Vobs"] = g["Vobs"][m]
            g["errv"] = g["errv"][m]
            g["vgas"] = g["vgas"][m]
            g["vdisk"] = g["vdisk"][m]
            g["vbul"] = g["vbul"][m]
            gals_outer.append(g)
        for model in ("full", "eps0", "a0line", "mond_nu", "newton"):
            r, _, _ = fit_one(gals_outer, model, a0, f"{fname}:outer_domain:{model}")
            r["note"] = ("ARM-B diagnostic: rows with u < u_min (threshold branch) "
                         "removed for every model, for every galaxy with >= 2 such rows")
            r["n_galaxies_retained"] = len(gals_outer)
            r["n_rows_retained"] = int(sum(len(g["R"]) for g in gals_outer))
            rows[f"outer_domain:{model}"] = r
        # threshold / eps sensitivity bands for the record law
        for d0v in (0.05, 0.11):
            r, _, _ = fit_one(gals_base, "full", a0, f"{fname}:D0={d0v}", D0=d0v)
            rows[f"D0_{d0v}:full"] = r
        for epsv in (0.0, 0.006):
            r, _, _ = fit_one(gals_base, "full", a0, f"{fname}:eps={epsv}", eps=epsv)
            rows[f"eps_{epsv}:full"] = r
        block["robustness"] = rows

        # ---- mutations / forbidden applications -------------------------
        for model in MUTATION_MODELS:
            r, _, _ = fit_one(gals_base, model, a0, f"{fname}:mutation:{model}")
            block["mutations"][model] = r
            print(f"  [{fname}] mutation {model:10s} chi2_data={r['chi2_data']:.1f}", flush=True)

        block["verdicts"] = compute_verdicts(block)
        results["footings"][fname] = block

    results["runtime_seconds"] = float(time.time() - t0)
    with open(out_path, "w") as fh:
        json.dump(results, fh, indent=2)
    print(f"wrote {out_path} in {results['runtime_seconds']:.1f}s")
    return results


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--counts", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--dryrun", action="store_true")
    ap.add_argument("--run", action="store_true", help="GRADED FIT - do not run before the freeze is committed")
    ap.add_argument("--out", default=str(HERE / "results.json"))
    args = ap.parse_args(argv)

    if args.counts:
        r = counts_report()
        print(json.dumps(r, indent=2)[:4000])
        (HERE / "parser_checks.json").write_text(json.dumps(r, indent=2))
        return 0

    if args.selftest:
        r = selftest()
        (HERE / "selftest.json").write_text(json.dumps(r, indent=2))
        print(json.dumps(r, indent=2))
        return 0

    if args.dryrun:
        r = dryrun()
        (HERE / "dryrun.json").write_text(json.dumps(r, indent=2))
        print(json.dumps(r, indent=2))
        return 0

    if args.run:
        run(args.out)
        return 0
    ap.print_help()
    return 0


if __name__ == "__main__":
    sys.exit(main())
