"""GCR1 library: the F3C gated collapse at the BBN line, spherical, multi-stream (K1(a1) completion).

kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.

Contents
- constants, footings (a0kit), KD1 settings, F1A cosmology, t(a) tables;
- the F3C gate, CP02's pointwise health test and the adopted Pi^6 blend: COPIED VERBATIM from
  ../SLR2a_action_level_keys/slr2a_k5.py (functions gate, healthy, blend_fpp_fp, omega_ratio), not imported (that script
  runs on import);
- the multi-stream shell collapse (units, softening, Hubble start and ramps as in COL1's col1_lib.py / col1_shell.py and
  SLR2a's slr2a_k1.py K1-M1; those files are read, not modified or imported);
- coarse-flow diagnostics (dust-branch Pi, |A|/g), the fold catalogue, the law's point-mass phantom (SLR2a's halo model).
Units kpc, km/s, Msun; time unit kpc/(km/s) = 0.977792 Gyr. Paths relative to this file.
"""
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO / 'a0kit'))
import a0kit  # noqa: E402

NOTE = 'kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.'
G = 4.30091e-6                       # kpc (km/s)^2 / Msun
K = 4 * math.pi * G
TU = 0.977792                        # Gyr per kpc/(km/s)
PI = math.pi
C_SI, G_SI, MPC_M, MSUN_KG = a0kit.C, a0kit.G, a0kit.MPC, a0kit.MSUN
KPC_M = MPC_M / 1e3
PC_MPC = 1e-6
FOOT = a0kit.footings()              # m/s^2
KD1 = json.load(open(REPO / 'closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json'))
F1A = {f: json.load(open(REPO / f'closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_{f}_cold.json'))['pars']
       for f in ('canonical', 'alt')}
LSTAR_PC = {'canonical': 21.7, 'alt': 22.9}
LOGXI = {('canonical', 'raw'): [-2.1, -0.85, 0.4], ('alt', 'raw'): [-2.1, -0.75, 0.6],
         ('canonical', 'blend'): [-0.7, -0.15, 0.4], ('alt', 'blend'): [-0.8, -0.1, 0.6]}
MASSES = [9.5, 10.0, 10.5, 11.0]
ZIS = [10.0, 30.0]
EPS = 1.0
EPS_S = EPS                 # AMENDMENT A1 (a): shells' self-gravity softening equal to the point mass's
N_SHELLS = 2000
U_BAND_LO = (2.0 / 3.0) ** (1.0 / 3.0)          # 0.874: S'' > 0 above it (F3)
U_SWEEP = np.geomspace(0.3, 30.0, 600)


def a0_units(f):
    """a0 in (km/s)^2 / kpc."""
    return FOOT[f] * KPC_M / 1e6


def setting(f):
    s = KD1['footings'][f]['setting']
    b1 = KD1['footings'][f]['B1']
    return dict(I0=s['I0_Mpc-2'], muB1a=b1['mu_B1a'], muB1b=b1['mu_B1b'], Or=b1['Omega_r'])


def thresholds(f):
    """mu (per kpc), m = mu Lstar, eps_bg, rho_d0 (threshold density, Msun/kpc^3, SLR2a's I0 c^2/(8 pi G))."""
    sf = setting(f)
    mu_mpc = sf['muB1b']
    I0 = sf['I0']
    rho_si = I0 / MPC_M ** 2 * C_SI ** 2 / (8 * PI * G_SI)          # kg/m^3
    rho = rho_si * KPC_M ** 3 / MSUN_KG
    return dict(mu_mpc=mu_mpc, mu=mu_mpc / 1e3, m=mu_mpc * LSTAR_PC[f] * PC_MPC, eps_bg=I0 / (2 * mu_mpc ** 2),
                rho_d0=rho, I0=I0, Lstar_mpc=LSTAR_PC[f] * PC_MPC)


# ---------------------------------------------------------------- cosmology
class Cosmo:
    def __init__(self, f=None, source='F1A', eds=False, h_eds=0.674, Or_override=None):
        if eds:
            h, Ob, Od, Or = h_eds, 0.0, 1.0, 0.0
        else:
            if source == 'F1A':
                p = F1A[f]
                h, ob, od = p['h'], p['ob'], p['oc']
            else:
                s = KD1['footings'][f]['setting']
                h, ob, od = s['h'], s['omega_b'], s['omega_d']
            Or = KD1['footings'][f]['B1']['Omega_r'] if Or_override is None else Or_override
            Ob, Od = ob / h ** 2, od / h ** 2
        self.h, self.Ob, self.Od, self.Or = h, Ob, Od, Or
        self.Om = Ob + Od
        self.OL = 1.0 - self.Om - Or
        self.H0 = 0.1 * h                                     # km/s/kpc
        self.rhoc0 = 3 * self.H0 ** 2 / (8 * PI * G)          # Msun/kpc^3
        self.rho_m0 = self.Om * self.rhoc0
        self.rho_d = self.Od * self.rhoc0
        self.fd = self.Od / self.Om
        la = np.linspace(math.log(1e-7), math.log(1.2), 60001)
        a = np.exp(la)
        H = self.H_arr(a)
        f_ = 1.0 / H
        t = np.concatenate([[0.0], np.cumsum(0.5 * (f_[1:] + f_[:-1]) * np.diff(la))])
        a1 = a[0]
        if Or > 0:
            t0 = a1 ** 2 / (2 * self.H0 * math.sqrt(Or))
        else:
            t0 = (2.0 / 3.0) * a1 ** 1.5 / (self.H0 * math.sqrt(self.Om))
        self.la, self.lt = la, np.log(t + t0)

    def H_arr(self, a):
        return self.H0 * np.sqrt(self.Or * a ** -4 + self.Om * a ** -3 + self.OL)

    def H(self, a):
        return float(self.H_arr(np.array([a]))[0])

    def t_of_a(self, a):
        return float(np.exp(np.interp(math.log(a), self.la, self.lt)))

    def a_of_t(self, t):
        return float(np.exp(np.interp(math.log(t), self.lt, self.la)))


def smoothstep(x):
    x = min(max(x, 0.0), 1.0)
    return x * x * (3 - 2 * x)


# ---------------------------------------------------------------- the law's point-mass phantom (SLR2a halo model)
def law_g(gN, a0):
    return 0.5 * (gN + np.sqrt(gN * gN + 4 * gN * a0))


def r_M(Mb, f):
    return math.sqrt(G * Mb / a0_units(f))


def M_ph_law(r, Mb, f):
    a0 = a0_units(f)
    gN = G * Mb / r ** 2
    return r ** 2 * (law_g(gN, a0) - gN) / G


def rho_halo(r, Mb, f):
    rm = r_M(Mb, f)
    x = r / rm
    return Mb * x / (np.sqrt(0.25 + x ** 2) * 4 * PI * rm ** 3 * x ** 2)


def dPhi_J(r, Mb, f):
    """Phi(r_c) - Phi(r), r_c = 60 r_M, from the law's acceleration (SLR2a reading J), (km/s)^2."""
    a0 = a0_units(f)
    rc = 60 * r_M(Mb, f)
    rf = np.geomspace(min(np.min(r), 0.1), rc, 20000)
    gN = G * Mb / rf ** 2
    g = law_g(gN, a0)
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(rf))])
    return np.interp(r, rf, cum[-1] - cum)


# ---------------------------------------------------------------- SLR2a's gate, CP02 health test and blend (COPIED)
_BLEND = {}


def _blend_tables():
    if _BLEND:
        return _BLEND
    import sympy as sp
    form = json.load(open(REPO / 'action_search_2026_11_05/AC21_smooth_3d/iter_6_fast_decay/form.json'))
    qs = sp.symbols('q')
    pieces = [(float(sp.Rational(lo)), float(sp.Rational(hi)), sp.lambdify(qs, sp.sympify(e), 'numpy'))
              for lo, hi, e in form['pieces']]
    QG = np.linspace(0.0, 1.0, 200001)
    FPP = np.zeros_like(QG)
    for lo, hi, fn in pieces:
        mm = (QG >= lo) & (QG <= hi)
        FPP[mm] = fn(QG[mm])
    FP = np.concatenate([[0.0], np.cumsum(0.5 * (FPP[1:] + FPP[:-1]) * np.diff(QG))])
    _BLEND.update(QG=QG, FPP=FPP, FP=FP)
    return _BLEND


def blend_fpp_fp(qv):
    """f''(q) and f'(q) of the adopted blend (f'' = 1, f' = q above q = 1). [SLR2a A3, copied]"""
    b = _blend_tables()
    qv = np.asarray(qv, float)
    fpp = np.where(qv >= 1, 1.0, np.interp(np.minimum(qv, 1), b['QG'], b['FPP']))
    fp = np.where(qv >= 1, qv, np.interp(np.minimum(qv, 1), b['QG'], b['FP']))
    return fpp, fp


def omega_ratio(f):
    st = KD1['footings'][f]['setting']
    h = st['h']
    Od = st['omega_d'] / h ** 2
    OL = 1 - (st['omega_b'] + st['omega_d']) / h ** 2 - KD1['footings'][f]['B1']['Omega_r']
    return Od / OL


def gate(name, u):
    """Return S, logS, log|S'|, logS'' (S'' > 0 points), sgn(S''), with u an ndarray >= 0. [SLR2a, copied; F3/F3C/OFF]"""
    u = np.asarray(u, dtype=float)
    with np.errstate(all='ignore'):
        lu = np.log(u)
        if name in ('F3', 'F3C'):
            logS = -u ** 3
            lSp = math.log(3) + 2 * lu - u ** 3
            a = 9 * u ** 4 - 6 * u
            lSpp = np.log(np.abs(a)) - u ** 3
            sg = np.sign(a)
        elif name == 'OFF':
            logS = np.zeros_like(u)
            lSp = np.full_like(u, -np.inf)
            lSpp = np.full_like(u, -np.inf)
            sg = np.zeros_like(u)
        else:
            raise ValueError(name)
    return np.exp(logS), logS, lSp, lSpp, sg


def healthy(logR, u, eps, lm, gpi, gname, c_zero=False):
    """CP02 principal test, pointwise. Returns (healthy bool array, coercive bool array, extras). [SLR2a, copied]"""
    S, logS, lSp, lSpp, sg = gate(gname, u)
    q = 1.0 + eps
    with np.errstate(all='ignore'):
        lDR = 2 * logR + lSpp
        noncoer = (sg > 0) & (lDR > 2 * lm)
        x = np.clip(2 * lm - lDR, -745, 0)
        L_lhs = 2 * np.log(q) + logS + lSpp + np.log1p(-np.exp(x) + 0.0)
        la = np.log1p(gpi) - logR
        lb = lSp + np.log(q - eps / 2)
        mx = np.maximum(la, lb)
        dd = -np.abs(la - lb)
        lab = mx + np.log1p(-np.exp(dd))
        L_rhs = math.log(2) + 2 * lab
        if c_zero:
            L_rhs = np.full_like(L_lhs, -np.inf)
        ok_nc = L_lhs > L_rhs
    good = (~noncoer) | ok_nc
    return good, ~noncoer, dict(lDR=lDR, L_lhs=L_lhs, L_rhs=L_rhs, S=S, lSp=lSp, lSpp=lSpp, noncoer=noncoer)


def band_test(f, R, xi, bracket='raw', m_mult=1.0, u=None):
    """CP02 test across the gate's band at fixed R (ungated dust density over threshold) and threshold xi.
    eps = R xi eps_bg (the dust-branch clock offset). Returns (all healthy, number unhealthy, first unhealthy u)."""
    th = thresholds(f)
    u = U_SWEEP if u is None else u
    logR = np.full_like(u, math.log(R))
    eps = R * xi * th['eps_bg']
    lm = math.log(th['m']) + 0.5 * math.log(m_mult)
    gpi = th['Lstar_mpc'] ** 2 * th['I0'] * (u * xi) / 4
    lm_i = lm
    if bracket == 'blend':
        qv = u * xi * omega_ratio(f)
        fpp, fp = blend_fpp_fp(qv)
        with np.errstate(all='ignore'):
            lm_i = lm + 0.5 * np.log(fpp)
            gpi = gpi * np.where(qv > 0, fp / np.maximum(qv, 1e-300), 0.0)
    good, _, _ = healthy(logR, u, eps, lm_i, gpi, 'F3C')
    bad = ~good
    return bool(good.all()), int(bad.sum()), (float(u[bad][0]) if bad.any() else None)


# ---------------------------------------------------------------- fold catalogue
C_POL = None          # set by KA5 (dimensionless positive polarization integral of a fold layer)
YUK = math.sqrt(math.pi) / 2


def find_folds(X, r, rho_d, mu, rmin):
    """Local extrema of r(X) (X ascending) at r_c > rmin. Returns dict of arrays: r_c, X_c, rpp, C, Rxi
    (R_min * xi, R in units of the threshold density rho_d0 set by the caller through rho_d0 scaling below)."""
    d = np.diff(r)
    idx = np.where(d[:-1] * d[1:] < 0)[0] + 1
    if len(idx) == 0:
        return None
    X0, X1, X2 = X[idx - 1], X[idx], X[idx + 1]
    r0, r1, r2 = r[idx - 1], r[idx], r[idx + 1]
    s1 = (r1 - r0) / (X1 - X0)
    s2 = (r2 - r1) / (X2 - X1)
    A = (s2 - s1) / (X2 - X0)                       # r = A X^2 + B X + Cc
    rpp = 2 * A
    B = s1 - A * (X0 + X1)
    Cc = r0 - A * X0 ** 2 - B * X0
    with np.errstate(all='ignore'):
        Xc = -B / (2 * A)
        rc = Cc - B * B / (4 * A)
    bad = ~np.isfinite(Xc) | (Xc < X0) | (Xc > X2)
    Xc = np.where(bad, X1, Xc)
    rc = np.where(bad, r1, rc)
    keep = (rc > rmin) & (np.abs(rpp) > 0)
    if not keep.any():
        return None
    Xc, rc, rpp = Xc[keep], rc[keep], np.abs(rpp[keep])
    C = 2 * rho_d * Xc ** 2 / (rc ** 2 * np.sqrt(2 * rpp))          # Msun kpc^-3 kpc^0.5
    nyuk = YUK * C * math.sqrt(mu)                                  # Yukawa-smoothed fold charge at the fold
    qpol = 4 * PI * rc ** 2 * (C_POL if C_POL else 0.0) * C / math.sqrt(mu)
    return dict(rc=rc, Xc=Xc, rpp=rpp, C=C, nyuk=nyuk, qpol=qpol)


# ---------------------------------------------------------------- coarse flow
def coarse(r, mcold, Mpt_tot, rM, th, sigmas=(0.05, 0.1, 0.2), mtot=None, rlo=EPS):
    """Binned cold density (physical, Msun/kpc^3) smoothed in ln r; U = -lap n/(mu^2 rho_d0) (positive part);
    |A|/g with A = (K/mu^2)|dn/dr| (dust branch); g from the total enclosed mass (point + all shells)."""
    edges = np.exp(np.arange(math.log(rlo), math.log(4 * 60 * rM) + 0.05, 0.05))
    cen = np.sqrt(edges[1:] * edges[:-1])
    vol = 4 * PI / 3 * (edges[1:] ** 3 - edges[:-1] ** 3)
    mb, _ = np.histogram(r, edges, weights=mcold)
    n = mb / vol
    mt, _ = np.histogram(r, edges, weights=(mtot if mtot is not None else mcold))
    Menc = Mpt_tot + np.cumsum(mt) - 0.5 * mt + (np.sum(mtot[r < edges[0]]) if mtot is not None else 0.0)
    g = G * Menc / cen ** 2
    mu = th['mu']
    out = dict(r=cen, n=n, g=g)
    for s in sigmas:
        w = int(math.ceil(4 * s / 0.05))
        k = np.exp(-0.5 * ((np.arange(-w, w + 1) * 0.05) / s) ** 2)
        num = np.convolve(n, k, mode='same')
        den = np.convolve(np.ones_like(n), k, mode='same')
        ns = num / den
        sl = np.log(cen)
        n1 = np.gradient(ns, sl)
        n2 = np.gradient(n1, sl)
        lap = (n1 + n2) / cen ** 2
        U = np.maximum(-lap, 0.0) / (mu ** 2 * th['rho_d0'])
        Ag = (K / mu ** 2) * np.abs(n1) / cen / g
        out[f'ns_{s}'] = ns
        out[f'U_{s}'] = U
        out[f'Ag_{s}'] = Ag
    return out


# ---------------------------------------------------------------- the collapse
def collapse(cos, Mb, zi, *, f_th=None, eps=EPS, eps_s=None, N=N_SHELLS, Xmin=None, Xmax=None, seed='instant',
             ramp_gyr=1.0, mode='self', eta=0.05, dt_max_myr=1.0, stop_first_cross=False, fold_every=25,
             snap_gyr=0.5, snap_z=(6.0, 3.0, 2.0, 1.0, 0.5), diag=True, log=print, a_end=1.0, profile_a=()):
    """Multi-stream spherical collapse. mode 'self': shells carry matter (dust + diffuse baryons) and self-gravitate;
    'test': shells are tracers on the uniform background. Returns a summary dict (no large arrays)."""
    T0 = time.time()
    eps_s = eps if eps_s is None else eps_s            # AMENDMENT A1 (a)
    X = np.geomspace(Xmin, Xmax, N)
    dl = math.log(Xmax / Xmin) / (N - 1)
    b = np.concatenate([[X[0] * math.exp(-dl / 2)], np.sqrt(X[1:] * X[:-1]), [X[-1] * math.exp(dl / 2)]])
    m = cos.rho_m0 * 4 * PI / 3 * (b[1:] ** 3 - b[:-1] ** 3)
    mcold = cos.fd * m
    Mcore = cos.rho_m0 * 4 * PI / 3 * b[0] ** 3 if mode == 'self' else 0.0
    a_i = 1.0 / (1.0 + zi)
    t_i = cos.t_of_a(a_i)
    t_end = cos.t_of_a(a_end)
    r = a_i * X
    v = cos.H(a_i) * r
    eps2, es2 = eps * eps, eps_s * eps_s
    tr = ramp_gyr / TU
    H02 = cos.H0 ** 2

    def Mpt(t):
        if seed == 'instant':
            return Mb
        x = (t - t_i) / tr
        if seed == 'ramp_lin':
            return Mb * min(1.0, max(x, 0.0))
        return Mb * smoothstep(x)

    def accel(t, r):
        a = cos.a_of_t(t)
        hom = cos.OL * H02 - cos.Or * H02 * a ** -4
        if mode == 'self':
            o = np.argsort(r, kind='stable')
            ms = m[o]
            cm = np.cumsum(ms) - 0.5 * ms
            Me = np.empty_like(r)
            Me[o] = cm
            # AMENDMENT A1 (a, revised): seed Plummer eps (COL1); dust core and shells exact Gauss outside eps_s,
            # harmonic inside (g = G M r / max(r, eps_s)^3)
            return (-G * Mpt(t) * r / (r * r + eps2) ** 1.5
                    - G * (Mcore + Me) * r / np.maximum(r, eps_s) ** 3 + hom * r)
        return -G * Mpt(t) * r / (r * r + eps2) ** 1.5 - (4 * PI / 3) * G * cos.rho_m0 * a ** -3 * r + hom * r

    snaps = sorted(set([t_i + k * snap_gyr / TU for k in range(1, 200) if t_i + k * snap_gyr / TU < t_end]
                       + [cos.t_of_a(1 / (1 + z)) for z in snap_z if 1 / (1 + z) > a_i and 1 / (1 + z) < a_end]
                       + [cos.t_of_a(ap) for ap in profile_a if a_i < ap < a_end] + [t_end]))
    prof_out = {}
    th = thresholds(f_th) if f_th else None
    rM = r_M(Mb, f_th) if (f_th and Mb > 0) else None
    t = t_i
    acc = accel(t, r)
    turned = np.zeros(N, bool)
    steps = 0
    first_fold = None
    prefold = dict(U=0.0, Ag=0.0, n_checks=0)
    first_center = None
    first_cross = None
    snaps_out = []
    fold_global_min = None
    fold_count_max = 0
    isnap = 0
    next_log = t_i + 1.0 / TU
    dtmax = dt_max_myr * 1e-3 / TU
    while t < t_end - 1e-12:
        reff = np.sqrt(r * r + eps2)
        dt = eta * min(np.min(reff / np.maximum(np.abs(v), 1e-12)), math.sqrt(np.min(reff / np.maximum(np.abs(acc), 1e-30))))
        dt = min(dt, dtmax, snaps[isnap] - t)
        v += 0.5 * dt * acc
        r += dt * v
        neg = r < 0
        if neg.any():
            r[neg] = -r[neg]
            v[neg] = -v[neg]
            if first_center is None:
                first_center = dict(t_since_start_gyr=(t + dt - t_i) * TU, z=1 / cos.a_of_t(t + dt) - 1,
                                    m_cold_min=float(mcold[neg].min()))
        t += dt
        acc = accel(t, r)
        v += 0.5 * dt * acc
        turned |= v <= 0
        steps += 1
        if stop_first_cross and first_cross is None:
            if np.any(np.diff(r) < 0):
                first_cross = dict(t_since_start_gyr=(t - t_i) * TU, z=1 / cos.a_of_t(t) - 1, steps=steps)
                break
        if diag and first_fold is None and steps % fold_every == 0:
            # AMENDMENT A2 item 4: coarse flow at every pre-fold check (added diagnostic; dynamics untouched)
            czp = coarse(r, mcold, Mb + Mcore, rM, th, sigmas=(0.05,), mtot=m)
            selp = (czp['r'] >= 3 * eps) & (czp['r'] <= 60 * rM)
            Up = float(czp['U_0.05'][selp].max()) if selp.any() else 0.0
            Agp = float(np.nanmax(czp['Ag_0.05'][selp])) if selp.any() else 0.0
            fo = find_folds(X, r, cos.rho_d, th['mu'], 3 * eps)
            if fo is None:
                prefold['U'] = max(prefold['U'], Up)
                prefold['Ag'] = max(prefold['Ag'], Agp)
                prefold['n_checks'] += 1
            if fo is not None:
                prefold['U_at_fold_state'] = Up
                prefold['Ag_at_fold_state'] = Agp
                j = int(np.argmin(fo['nyuk']))
                first_fold = dict(t_since_start_gyr=(t - t_i) * TU, z=1 / cos.a_of_t(t) - 1, n_folds=int(len(fo['rc'])),
                                  r_c=float(fo['rc'][j]), X_c=float(fo['Xc'][j]), rpp=float(fo['rpp'][j]),
                                  nyuk=float(fo['nyuk'][j]), Rxi_min=float(fo['nyuk'][j] / th['rho_d0']),
                                  Rxi_max=float(fo['nyuk'].max() / th['rho_d0']))
        if t >= snaps[isnap] - 1e-12:
            a = cos.a_of_t(t)
            rec = dict(t_since_start_gyr=(t - t_i) * TU, z=1 / a - 1)
            for ap in profile_a:
                if abs(a / ap - 1) < 1e-6:
                    oo = np.argsort(r)
                    rgp = np.geomspace(0.5, 5000.0, 141)
                    inf_ = v <= 0
                    prof_out[f'{ap:g}'] = dict(r=rgp.tolist(), Mcold=np.interp(rgp, r[oo], np.cumsum(mcold[oo]) + cos.fd * Mcore,
                                              left=cos.fd * Mcore).tolist(), r_ta_now=float(r[inf_].max()) if inf_.any() else 0.0,
                                              rho_m=cos.rho_m0 * a ** -3)
            if diag:
                cz = coarse(r, mcold, Mb + Mcore, rM, th, mtot=m)
                sel = (cz['r'] >= rM) & (cz['r'] <= 60 * rM)
                sel_in = (cz['r'] >= 3 * eps) & (cz['r'] < rM)
                sel_all = (cz['r'] >= 3 * eps) & (cz['r'] <= 60 * rM)
                for s in (0.05, 0.1, 0.2):
                    rec[f'Umax_rM_60rM_{s}'] = float(cz[f'U_{s}'][sel].max()) if sel.any() else 0.0
                    rec[f'Umax_3eps_rM_{s}'] = float(cz[f'U_{s}'][sel_in].max()) if sel_in.any() else 0.0
                    rec[f'Agmax_3eps_60rM_{s}'] = float(np.nanmax(cz[f'Ag_{s}'][sel_all])) if sel_all.any() else 0.0
                # S2-3 inputs at sigma 0.05: where U is largest on [3 eps, 60 r_M], the smoothed density there
                U5 = cz['U_0.05'].copy()
                U5[~sel_all] = 0.0
                jj = int(np.argmax(U5))
                rec['S23_U_at_max'] = float(U5[jj])
                s10 = (cz['r'] >= rM) & (cz['r'] <= 10 * rM)
                rec['Umin_rM_10rM_0.05'] = float(cz['U_0.05'][s10].min()) if s10.any() else 0.0
                rec['S23_n_over_rhod0_at_max'] = float(cz['ns_0.05'][jj] / th['rho_d0'])
                rec['S23_r_at_max'] = float(cz['r'][jj])
                # all points (for any xi): store pairs (U, n/rho_d0) where U > 1e-6 (compact)
                pts = np.where(sel_all & (cz['U_0.05'] > 1e-6))[0]
                rec['S23_pts'] = [[float(cz['U_0.05'][p]), float(cz['ns_0.05'][p] / th['rho_d0'])] for p in pts]
                fo = find_folds(X, r, cos.rho_d, th['mu'], 3 * eps)
                if fo is not None:
                    rx = fo['nyuk'] / th['rho_d0']
                    rec['folds'] = dict(n=int(len(rx)), Rxi_min=float(rx.min()), Rxi_median=float(np.median(rx)),
                                        Rxi_max=float(rx.max()))
                    fold_global_min = float(rx.min()) if fold_global_min is None else min(fold_global_min, float(rx.min()))
                    fold_count_max = max(fold_count_max, int(len(rx)))
                else:
                    rec['folds'] = dict(n=0)
            snaps_out.append(rec)
            isnap = min(isnap + 1, len(snaps) - 1)
        if t >= next_log:
            log(f'    t {(t - t_i) * TU:6.2f} Gyr since start, z {1 / cos.a_of_t(t) - 1:6.2f}, steps {steps}, '
                f'wall {time.time() - T0:6.1f} s')
            next_log += 1.0 / TU
    out = dict(Mb=Mb, zi=zi, mode=mode, seed=seed, N=N, Xmin=Xmin, Xmax=Xmax, eps=eps, eps_s=eps_s, steps=steps,
               wall_s=time.time() - T0, Mcore=Mcore, fd=cos.fd, first_center=first_center, first_fold=first_fold,
               first_cross=first_cross, snaps=snaps_out, fold_global_Rxi_min=fold_global_min,
               fold_count_max=fold_count_max, profiles_at_a=prof_out, prefold=prefold)
    if stop_first_cross:
        return out
    # ---------------- reads at the end (a = a_end)
    o = np.argsort(r)
    rs = r[o]
    cm_cold = np.cumsum(mcold[o]) + cos.fd * Mcore
    cm_tot = np.cumsum(m[o]) + Mcore
    rg = np.geomspace(0.5, 5000.0, 141)
    out['profile_r'] = rg.tolist()
    out['profile_Mcold'] = np.interp(rg, rs, cm_cold, left=cos.fd * Mcore).tolist()
    out['profile_Mtot'] = (np.interp(rg, rs, cm_tot, left=Mcore) + Mb).tolist()
    # turnaround: largest X turned, with all larger X not turned (K1 definition)
    idx = np.where(turned)[0]
    if len(idx):
        notturned = np.where(~turned)[0]
        k = notturned[0] - 1 if len(notturned) else N - 1
        Xta = math.sqrt(X[k] * X[min(k + 1, N - 1)]) if k >= 0 else 0.0
    else:
        Xta = 0.0
    out['X_ta'] = Xta
    out['Q_ta_over_Mb'] = cos.rho_d * 4 * PI / 3 * Xta ** 3 / Mb if Mb > 0 else 0.0
    inf = v <= 0
    out['r_ta_now'] = float(r[inf].max()) if inf.any() else 0.0
    out['hubble_dev_max'] = float(np.max(np.abs(r / (a_end * X) - 1)))
    out['hubble_dev_max_X_ge_1Mpc'] = float(np.max(np.abs(r / (a_end * X) - 1)[X >= 1000.0])) if (X >= 1000.0).any() else None
    ej = turned & (r > out['r_ta_now'])                                # AMENDMENT A1 (e)
    out['ejected_turned_cold_over_Mb'] = float(mcold[ej].sum() / Mb) if Mb > 0 else float(mcold[ej].sum())
    out['ejected_turned_n'] = int(ej.sum())
    if f_th and Mb > 0:
        rJ = 60 * rM
        sel = (r >= rJ) & (r <= 66 * rJ / 60)
        vol = 4 * PI / 3 * ((66 * rM) ** 3 - rJ ** 3)
        out['delta_ext_60_66rM'] = float(mcold[sel].sum() / vol / cos.rho_d - 1)
        # |A|/g in [60, 66] r_M at the end (sigma 0.05)
        cz = coarse(r, mcold, Mb + Mcore, rM, th, mtot=m)
        selx = (cz['r'] >= rJ) & (cz['r'] <= 66 * rM)
        out['Ag_ext'] = float(np.nanmax(cz['Ag_0.05'][selx])) if selx.any() else None
        out['n_ext_over_rhod0'] = float(np.mean(cz['n'][selx]) / th['rho_d0']) if selx.any() else None
        fo = find_folds(X, r, cos.rho_d, th['mu'], 3 * eps)
        if fo is not None:
            inside = fo['rc'] < rJ
            out['fold_pol_charge_inside_60rM'] = float(fo['qpol'][inside].sum())
            out['n_folds_end'] = int(len(fo['rc']))
        else:
            out['fold_pol_charge_inside_60rM'] = 0.0
            out['n_folds_end'] = 0
    return out


class Log:
    def __init__(self, path):
        self.path = Path(path)
        self.lines = []

    def __call__(self, s=''):
        print(s, flush=True)
        self.lines.append(str(s))
        self.path.write_text('\n'.join(self.lines) + '\n')
