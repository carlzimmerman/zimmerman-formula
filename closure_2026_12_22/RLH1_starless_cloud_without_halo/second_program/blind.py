#!/usr/bin/env python3
"""
RLH1, blind second program.  Written only from CRITERIA.md, FORMULAS.md and
gas_curve.tsv; no other program or output was opened.

Units inside: radius kpc, speed km/s, mass Msun, hydrogen number density per cm^3,
column per cm^2, angle arcsec.  Time unit kpc/(km/s) = 0.9778 Gyr.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import json
import time

import numpy as np
from scipy.interpolate import CubicSpline, RectBivariateSpline, UnivariateSpline
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq, minimize, minimize_scalar
from scipy.stats import chi2 as chi2dist
from scipy.stats import ncx2

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
SRC = ("closure_2026_12_22/"
       "RLH1_starless_cloud_without_halo/gas_curve.tsv")
OUTLINES = []


def say(*a):
    s = " ".join(str(x) for x in a)
    OUTLINES.append(s)
    print(s, flush=True)


# ---------------------------------------------------------------- constants
G_CGS, MSUN, KPC = 6.67430e-8, 1.98841e33, 3.0856775815e21
MP, MH, KB, EV = 1.67262192e-24, 1.6735328e-24, 1.380649e-16, 1.602176634e-12
G = G_CGS * MSUN / KPC / 1e10                 # kpc (km/s)^2 / Msun
TUNIT_S = KPC / 1e5
TUNIT_GYR = TUNIT_S / 3.15576e16
MU, XH, NMEAN = 0.6, 0.752, 10 ** -6.7
LGM = np.log10(NMEAN)
RHO1 = MP / XH * KPC ** 3 / MSUN              # Msun/kpc^3 of all gas for n_H = 1
RHOHI1 = MH * KPC ** 3 / MSUN                 # Msun/kpc^3 of hydrogen for n = 1
SIG2_1 = KB / (MU * MP) / 1e10                # (km/s)^2 per K: P/rho = SIG2_1 T
A0_SI = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
A0 = {k: v * 100 * KPC / 1e10 for k, v in A0_SI.items()}   # (km/s)^2/kpc
ARC = 206264.80625
UVB = {"HM01": (8.34e-14, 1.1e-3), "HM12": (2.27e-14, 5.1e-4), "FG09": (3.99e-14, 7.7e-4)}
RHOCRIT = 3 * 67.77e-3 ** 2 / (8 * np.pi * G)
LN10 = np.log(10.0)

DATA = dict(vla=(1.72e19, 0.35e19), fast=(3.52e18, 0.43e18), flux=(0.160, 0.015),
            width=(30.7, 2.7), dist=(3.6, 0.7))
DATA2 = dict(DATA, flux=(0.147, 0.010), width=(27.6, 2.0))
KEYS = ("vla", "fast", "flux", "width", "dist")

# ---------------------------------------------------------------- the gas
TAB = np.array([[float(q) for q in ln.split()] for ln in open(SRC)
                if ln.strip() and not ln.startswith("#")])
assert TAB.shape == (41, 2)
LG0, LG1, DLG = -9.0, 4.0, 0.002
LGN = np.arange(int(round((LG1 - LG0) / DLG)) + 1) * DLG + LG0


class Gas:
    """all that depends on hydrogen density alone, on a fine even grid of log10 n.

    The table is rounded to 0.01 dex.  The curve is a quartic smoothing spline in
    log T against log n with the rounding error 0.01/sqrt(12) as the weight and a
    target sum of 41 (one per row), so it moves the rows by about their rounding.
    smooth = 0 goes through every row.  Above n = 1 it goes on as a straight line.
    """

    def __init__(self, smooth=1.0, iso=None, tscale=1.0):
        if iso is not None:
            lgT, b, self.resid = np.full_like(LGN, np.log10(iso)), np.zeros_like(LGN), None
        else:
            if smooth > 0:
                sp = UnivariateSpline(TAB[:, 0], TAB[:, 1], w=np.full(41, np.sqrt(12) / 0.01),
                                      k=4, s=41 * smooth)
            else:
                sp = UnivariateSpline(TAB[:, 0], TAB[:, 1], k=3, s=0)
            self.resid = TAB[:, 1] - sp(TAB[:, 0])
            x = np.clip(LGN, TAB[0, 0], TAB[-1, 0])
            b = sp.derivative()(x)
            lgT = sp(x) + b * (LGN - x) + np.log10(tscale)
        self.T = 10 ** lgT
        self.sig2 = SIG2_1 * self.T            # P/rho
        self.gline = 1 + b                     # dlnP/dlnrho along the curve
        self.F = self.sig2 * self.gline        # dP/drho
        cum = np.concatenate([[0], np.cumsum(0.5 * (self.F[1:] + self.F[:-1]) * DLG * LN10)])
        self.h = cum - np.interp(LGM, LGN, cum)   # integral of dP/rho from the cosmic mean
        L = 315614 / self.T
        self.alpha = 1.269e-13 * L ** 1.503 / (1 + (L / 0.522) ** 0.470) ** 1.923
        self.coll = (1.17e-10 * np.sqrt(self.T) * np.exp(-157809 / self.T)
                     / (1 + np.sqrt(self.T / 1e5)))
        self._x = {}

    def neutral(self, fit="A", uvb="HM01"):
        """(neutral share, ln of neutral hydrogen density) on the grid"""
        if (fit, uvb) not in self._x:
            G0, ns = UVB[uvb]
            n = 10 ** LGN
            q = ns / UVB["HM01"][1]            # own choice: densities of B and C move with ns
            if fit == "A":
                f = 0.98 * (1 + (n / ns) ** 1.64) ** -2.28 + 0.02 * (1 + n / ns) ** -0.84
            elif fit == "B":
                y = n / (10 ** -2.56 * q)
                f = 0.99 * (1 + y ** 2.83) ** -1.86 + 0.01 * (1 + y) ** -0.51
            else:
                y = n / (10 ** -2.94 * q)
                f = 0.99 * (1 + y ** 1.29) ** -3.98 + 0.01 * (1 + y) ** -1.09
            A = self.alpha + self.coll
            B = 2 * self.alpha + G0 * f / n + self.coll
            C = self.alpha
            x = 2 * C / (B + np.sqrt(B * B - 4 * A * C))   # the same root, no cancellation
            self._x[(fit, uvb)] = (x, np.log(x * n))
        return self._x[(fit, uvb)]


def look(tab, lgn):
    p = (np.clip(lgn, LG0, LG1 - 2 * DLG) - LG0) / DLG
    i = np.asarray(p).astype(np.int64)
    w = p - i
    return tab[i] * (1 - w) + tab[i + 1] * w


# ---------------------------------------------------------------- the pull
def pull(gN, a0):
    return gN if a0 == 0 else 0.5 * gN + np.sqrt(0.25 * gN * gN + a0 * gN)


def dpull(gN, a0):
    if a0 == 0:
        return np.ones_like(gN)
    return 0.5 + (0.5 * gN + a0) / (2 * np.sqrt(0.25 * gN * gN + a0 * gN))


# ---------------------------------------------------------------- a cloud held by itself
def solve_cloud(n0, a0, gas, n1=0.0, neutral=None, nmean=NMEAN, lgend=LGM,
                h=0.02, smax=8.5, smin=-9.0):
    """RK4 in ln r for many central densities at once.  n1 = the cut of word T;
    neutral = table of ln n_HI when 1.33 x hydrogen alone feeds the pull; a0 = 0: Newton."""
    n0 = np.atleast_1d(np.asarray(n0, float))
    lgcut = np.log10(np.maximum(np.broadcast_to(np.asarray(n1, float), n0.shape), 1e-30))
    lg0 = np.log10(n0)
    s2, F0 = look(gas.sig2, lg0), look(gas.F, lg0)

    def src(lg):
        if neutral is not None:
            return 1.33 * RHOHI1 * np.exp(look(neutral, lg))
        return np.where(lg >= lgcut, RHO1 * (10 ** lg - nmean), 0.0)

    src0 = src(lg0)
    rs = ((60.75 * s2 ** 2 / (4 * np.pi * G * a0 * src0)) ** (1 / 3.) if a0 > 0
          else np.sqrt(s2 / (4 * np.pi * G * src0)))
    lr = np.log(rs) + smin
    r = np.exp(lr)
    M = 4 * np.pi / 3 * src0 * r ** 3
    lg = lg0 - r * pull(G * M / r ** 2, a0) / (F0 * (1.5 if a0 > 0 else 2.0)) / LN10
    ns = int(np.ceil((smax - smin) / h))
    LR = lr[None, :] + h * np.arange(ns + 1)[:, None]
    LG, MM = np.empty((ns + 1, len(n0))), np.empty((ns + 1, len(n0)))
    LG[0], MM[0] = lg, M

    def rhs(l, lg_, M_):
        r_ = np.exp(l)
        g_ = pull(G * np.maximum(M_, 0) / r_ ** 2, a0)
        return -r_ * g_ / look(gas.F, lg_) / LN10, 4 * np.pi * r_ ** 3 * src(lg_)

    last, cut = ns, bool(np.any(lgcut > -29))
    for i in range(ns):
        l = LR[i]
        a1, b1 = rhs(l, lg, M)
        a2, b2 = rhs(l + h / 2, lg + h / 2 * a1, M + h / 2 * b1)
        a3, b3 = rhs(l + h / 2, lg + h / 2 * a2, M + h / 2 * b2)
        a4, b4 = rhs(l + h, lg + h * a3, M + h * b3)
        done = lg < lgend - 0.5                 # stop well after the edge
        nlg = lg + h / 6 * (a1 + 2 * a2 + 2 * a3 + a4)
        nM = M + h / 6 * (b1 + 2 * b2 + 2 * b3 + b4)
        if cut:                                  # the source stops inside this step: do it exactly
            q = np.nonzero((lg >= lgcut) & (nlg < lgcut))[0]
            if len(q):
                y0, y1, d0, d1 = lg[q], nlg[q], h * a1[q], h * a4[q]

                def H(t):                        # cubic through both ends and slopes
                    return ((2 * t ** 3 - 3 * t ** 2 + 1) * y0 + (t ** 3 - 2 * t ** 2 + t) * d0
                            + (3 * t ** 2 - 2 * t ** 3) * y1 + (t ** 3 - t ** 2) * d1)
                lo, hi = np.zeros(len(q)), np.ones(len(q))
                for _ in range(45):
                    m = 0.5 * (lo + hi)
                    up = H(m) >= lgcut[q]
                    lo, hi = np.where(up, m, lo), np.where(up, hi, m)
                add = 0.0
                for u, w in ((0.5 - np.sqrt(0.15), 5 / 18.), (0.5, 8 / 18.), (0.5 + np.sqrt(0.15), 5 / 18.)):
                    t = u * lo
                    add = add + w * 4 * np.pi * np.exp(3 * (l[q] + t * h)) * RHO1 * (10 ** H(t) - nmean)
                nM[q] = M[q] + add * lo * h
        lg, M = np.where(done, lg, nlg), np.where(done, M, nM)
        LG[i + 1], MM[i + 1] = lg, M
        if done.all():
            last = i + 1
            break
    LR, LG, MM = LR[:last + 1], LG[:last + 1], MM[:last + 1]
    redge, medge = np.full(len(n0), np.nan), MM[-1].copy()
    for j in range(len(n0)):
        k = int(np.argmax(LG[:, j] < lgend))
        if LG[k, j] < lgend:
            q = slice(max(k - 2, 0), k + 2)
            le = brentq(CubicSpline(LR[q, j], LG[q, j] - lgend), LR[k - 1, j], LR[k, j])
            redge[j], medge[j] = np.exp(le), CubicSpline(LR[q, j], MM[q, j])(le)
    return dict(lr=LR, lg=LG, M=MM, redge=redge, medge=medge, h=h, n0=n0, rs=rs,
                rout=np.where(np.isfinite(redge), redge, np.exp(LR[-1])))


def solve_halo(M200, c, gas, depth=1.0, X=None, stop=False, nr=500, rmin=2e-3, rmax=350.0):
    """gas of no weight in NFW haloes (arrays M200; one c).  The halo runs on for ever and the
    gas reaches the cosmic mean at infinity.  depth, X, stop: only for the K1 repair test
    (potential times depth; cosmic mean reached at X r200; halo mass stops growing at r200)."""
    M200 = np.atleast_1d(np.asarray(M200, float))
    r200 = (3 * M200 / (800 * np.pi * RHOCRIT)) ** (1 / 3.)
    mc = np.log(1 + c) - c / (1 + c)
    lr = np.linspace(np.log(rmin), np.log(rmax), nr)
    r = np.exp(lr)[:, None]
    phi = G * M200 / mc * np.log1p(c * r / r200) / r
    if X is not None:
        phi = phi - G * M200 / mc * np.log1p(c * X) / (X * r200)
    if stop:
        phi = np.where(r < r200, phi - G * M200 / mc * np.log1p(c) / r200 + G * M200 / r200,
                       G * M200 / r)
    lg = np.interp(phi * depth, gas.h, LGN, left=LG0)
    return dict(lr=np.repeat(lr[:, None], len(M200), 1), lg=lg, h=lr[1] - lr[0],
                rout=r200.copy(), r200=r200, phi0=G * M200 * c / (mc * r200))


def mass_for_n0(n0, c, gas):
    """NFW mass that gives central density n0 at concentration c: phi(0) = h(n0)"""
    mc = np.log(1 + c) - c / (1 + c)
    return (look(gas.h, np.log10(n0)) * mc * (3 / (800 * np.pi * RHOCRIT)) ** (1 / 3.)
            / (G * c)) ** 1.5


# ---------------------------------------------------------------- what a telescope sees
BEAMS = {"vla": (26.3, 52.65 / np.sqrt(8 * np.log(2))),
         "fast": (60.0, 2.9 * 60 / np.sqrt(8 * np.log(2)))}
THG = np.linspace(0, 1500, 6001)
# share of a round Gaussian beam centred at angle THG that falls inside the ring
WIN = {k: ncx2.cdf(A * A / s / s, 2, THG ** 2 / s ** 2) for k, (A, s) in BEAMS.items()}


class Sky:
    def __init__(self, nR, dt, tmax=10.2):
        self.R = np.exp(np.linspace(np.log(0.01), np.log(60.0), nR))
        self.d = np.log(self.R[1] / self.R[0])
        t = np.arange(0, tmax, dt)
        self.sh, self.w = np.sinh(t), np.cosh(t) * dt
        self.w[0] *= 0.5

    def columns(self, sol, lnhi):
        """neutral columns at impact radius 0 and self.R (z = w sinh t, even steps in t)"""
        lr, lg, h = sol["lr"], sol["lg"], sol["h"]
        f = np.where(lg >= LGM - 1e-9, look(lnhi, lg), -300.0)
        R2 = np.concatenate([[0.0], self.R]) ** 2
        out = np.empty((lg.shape[1], len(R2)))
        nmax = len(lr) - 1
        for j in range(lg.shape[1]):
            fj = f[:, j]
            core = np.exp(lr[max(int(np.argmax(fj < fj[0] - np.log(4))), 1), j])
            w = np.sqrt(R2 + (0.5 * core) ** 2)[:, None]
            l = 0.5 * np.log(R2[:, None] + (w * self.sh) ** 2 + 1e-12)
            p = np.clip((l - lr[0, j]) / h, 0, nmax - 1e-9)
            i = p.astype(np.int64)
            p -= i
            v = np.exp(fj[i] * (1 - p) + fj[i + 1] * p)
            v[l > lr[-1, j]] = 0.0
            out[j] = 2 * KPC * w[:, 0] * np.einsum("ij,j->i", v, self.w)
        return out

    def rings(self, col, D):
        res = {}
        th = self.R[None, :] / (np.atleast_1d(D)[:, None] * 1000) * ARC
        for k, (A, _) in BEAMS.items():
            w = np.interp(th, THG, WIN[k], right=0.0) * th ** 2 * self.d * 2 / A ** 2
            w[:, 0] *= 0.5
            inner = np.interp(th[:, 0], THG, WIN[k]) * th[:, 0] ** 2 / A ** 2
            res[k] = np.einsum("jr,dr->jd", col[:, 1:], w) + col[:, :1] * inner[None, :]
        return res

    def proj_mass(self, col, Rlim):
        fac = MH * KPC ** 2 / MSUN
        x, out = np.log(self.R), np.empty((len(col), len(Rlim)))
        for j in range(len(col)):
            cs = CubicSpline(x, 2 * np.pi * col[j, 1:] * self.R ** 2 * fac).antiderivative()
            out[j] = cs(np.log(Rlim)) - cs(x[0]) + np.pi * self.R[0] ** 2 * col[j, 0] * fac
        return out

    def radius_at(self, c, level):
        with np.errstate(divide="ignore"):       # beyond the edge the column is zero
            y = np.log(c[1:])
        if not np.isfinite(level) or y[0] < np.log(level):
            return np.nan
        k = int(np.argmax(y < np.log(level)))
        if k == 0:                               # never falls that far inside the grid
            return np.nan
        q = slice(max(k - 2, 0), k + 2)
        return float(np.exp(brentq(CubicSpline(np.log(self.R[q]), y[q] - np.log(level)),
                                   np.log(self.R[k - 1]), np.log(self.R[k]))))


FINE, FAST = Sky(120, 0.06), Sky(76, 0.09)


def hydrogen(sol, lnhi, gas, Rlim):
    """hydrogen mass in spheres and hydrogen-weighted temperature: whole cloud, and Rlim"""
    lr, lg, h = sol["lr"], sol["lg"], sol["h"]
    y = 4 * np.pi * np.exp(3 * lr) * RHOHI1 * np.where(lg >= LGM - 1e-9, np.exp(look(lnhi, lg)), 0)
    yt = y * look(gas.T, lg)
    z = np.zeros((1, lr.shape[1]))
    c = np.vstack([z, np.cumsum(0.5 * (y[1:] + y[:-1]) * h, 0)]) + y[0] / 3
    ct = np.vstack([z, np.cumsum(0.5 * (yt[1:] + yt[:-1]) * h, 0)]) + yt[0] / 3
    np_ = lr.shape[1]
    mall, tall = np.empty(np_), np.empty(np_)
    m, t = np.empty((np_, len(Rlim))), np.empty((np_, len(Rlim)))
    for j in range(np_):
        x = np.log(sol["rout"][j])
        mall[j] = np.interp(x, lr[:, j], c[:, j])
        tall[j] = np.interp(x, lr[:, j], ct[:, j]) / mall[j]
        m[j] = np.interp(np.log(Rlim), lr[:, j], c[:, j])
        t[j] = np.interp(np.log(Rlim), lr[:, j], ct[:, j]) / m[j]
    return mall, tall, m, t


def vtherm(T):
    return 2 * np.sqrt(2 * np.log(2)) * np.sqrt(KB * T / MH) / 1e5


DG = np.append(np.exp(np.linspace(np.log(1.1), np.log(7.5), 26)), 3.6)  # last one: 3.6 Mpc


def observables(sol, lnhi, gas, D=DG, sky=FINE):
    D = np.atleast_1d(np.asarray(D, float))
    Rap = 5.0 * D / 3.6                          # a fixed angle: 5 kpc at 3.6 Mpc
    col = sky.columns(sol, lnhi)
    rg = sky.rings(col, D)
    mall, tall, msph, tsph = hydrogen(sol, lnhi, gas, Rap)
    mprj = sky.proj_mass(col, Rap)
    return dict(col=col, vla=rg["vla"], fast=rg["fast"], mall=mall, tall=tall, msph=msph,
                tsph=tsph, mprj=mprj, flux=msph / (2.36e5 * D ** 2),
                fluxprj=mprj / (2.36e5 * D ** 2), N0=col[:, 0],
                fwhm=np.array([2 * sky.radius_at(c, c[0] / 2) for c in col]),
                W=vtherm(tall), Wap=vtherm(tsph))


# ---------------------------------------------------------------- fits
def chi_terms(pred, data):
    return np.array([(pred[k] - data[k][0]) / data[k][1] for k in KEYS])


class Fit2:
    """chi^2 over central density and distance from tables on a grid"""

    def __init__(self, n0, ob, flux="flux", width="W"):
        self.x, self.y = np.log10(n0), np.log(DG[:-1])
        nd = len(self.y)

        def mk(z):
            z = np.repeat(z[:, None], nd, 1) if z.ndim == 1 else z[:, :nd]
            return RectBivariateSpline(self.x, self.y, np.log(np.maximum(z, 1e-30)), kx=3, ky=3)
        self.s = [mk(ob["vla"]), mk(ob["fast"]), mk(ob[flux]), mk(ob[width])]

    def pred(self, x, D):
        v = [np.exp(s(x, np.log(D), grid=False)) for s in self.s]
        return dict(zip(KEYS, v + [np.asarray(D, float)]))

    def best(self, data):
        lo, hi = np.array([self.x[0], DG[0]]), np.array([self.x[-1], DG[-2]])
        X, D = np.meshgrid(np.linspace(lo[0], hi[0], 160), np.linspace(lo[1], hi[1], 70),
                           indexing="ij")
        c = (chi_terms(self.pred(X.ravel(), D.ravel()), data) ** 2).sum(0)
        i = int(np.argmin(c))

        def f(p):
            q = np.clip(p, lo, hi)
            return float((chi_terms(self.pred(q[0], q[1]), data) ** 2).sum()
                         + 1e3 * np.sum((np.asarray(p) - q) ** 2))
        m = minimize(f, [X.ravel()[i], D.ravel()[i]], method="Nelder-Mead",
                     options=dict(xatol=1e-5, fatol=1e-7, maxiter=500))
        q = np.clip(m.x, lo, hi)
        return dict(chi2=f(q), n0=float(10 ** q[0]), D=float(q[1]),
                    pred={k: float(v) for k, v in self.pred(q[0], q[1]).items()},
                    at_grid_end=bool(min(q[0] - lo[0], hi[0] - q[0]) < 1e-3))


def wordH(p):
    return "HOLDS" if p >= 0.05 else ("STRAINED" if p >= 0.003 else "FAILS")


def describe(sol, lnhi, gas, D, data):
    """every number at one point, straight from the solution (no tables)"""
    o = observables(sol, lnhi, gas, [D, 3.6])
    pred = dict(vla=o["vla"][0, 0], fast=o["fast"][0, 0], flux=o["flux"][0, 0],
                width=o["W"][0], dist=D)
    t = chi_terms(pred, data)
    return dict(D=float(D), chi2=float((t ** 2).sum()), pulls=[float(v) for v in t],
                pred={k: float(v) for k, v in pred.items()}, MHI_all=float(o["mall"][0]),
                MHI_5kpc=float(o["msph"][0, 1]), MHI_aperture=float(o["msph"][0, 0]),
                MHI_aperture_seen_in_projection=float(o["mprj"][0, 0]),
                N0=float(o["N0"][0]), patch_kpc=float(o["fwhm"][0]), THI=float(o["tall"][0]),
                width_aperture_only=float(o["Wap"][0, 0]))


# ---------------------------------------------------------------- radial modes (word S)
def shells(sol, j, lgn_e, xmin=0.02):
    """nodes of profile j from near the centre to the edge at log density lgn_e"""
    lr, lg, M = sol["lr"][:, j], sol["lg"][:, j], sol["M"][:, j]
    k = int(np.argmax(lg < lgn_e))
    q = slice(max(k - 3, 0), k + 3)
    le = brentq(CubicSpline(lr[q], lg[q] - lgn_e), lr[k - 1], lr[k])
    use = (lr > np.log(sol["rs"][j]) + np.log(xmin)) & (lr < le - 0.3 * sol["h"])
    return (np.exp(np.append(lr[use], le)), np.append(lg[use], lgn_e),
            np.append(M[use], CubicSpline(lr[q], M[q])(le)))


def top_mode(r, lg, M, gas, Gamma, a0, nmean=0.0):
    """
    Largest s^2 for a shell moved by xi(r) exp(s t).

    Shell of fixed enclosed gas m:  r'' = -4 pi r^2 dP/dm - g(M, r).
    First term changes by  2 g xi/r - (1/rho) d(dP)/dr,  dP = -Gamma P (1/r^2) d(r^2 xi)/dr.
    Second term changes by g_xi xi,  g_xi = g'(g_N) (-2 g_N/r - 4 pi G rho_mean); the last
    piece is there because the source is the gas above the mean, M = m - (4 pi/3) r^3 rho_mean.
        s^2 xi = (2 g/r - g_xi) xi + (1/rho) d/dr [Gamma P (1/r^2) d(r^2 xi)/dr].
    Newton: 2g/r - g_xi = 4 g/r.  Weak pull of the law: 3 g/r.
    Centre: xi ~ r.  Edge: fixed outside pressure, dP = 0.
    With q = r^2 xi and v = r^3/3 this is a symmetric tridiagonal problem.
    """
    rho = RHO1 * 10 ** lg
    gN = G * M / r ** 2
    g = pull(gN, a0)
    gx = dpull(gN, a0) * (-2 * gN / r - 4 * np.pi * G * RHO1 * nmean)
    v = r ** 3 / 3
    B = rho / r ** 4 * np.diff(np.concatenate([[0], 0.5 * (v[1:] + v[:-1]), [v[-1]]]))
    GP = Gamma * rho * look(gas.sig2, lg)
    k = np.concatenate([[GP[0] / v[0]], 0.5 * (GP[1:] + GP[:-1]) / np.diff(v), [0.0]])
    d = (2 * g / r - gx) - (k[1:] + k[:-1]) / B
    e = k[1:-1] / np.sqrt(B[1:] * B[:-1])
    n = len(d) - 1
    return eigh_tridiagonal(d, e, eigvals_only=True, select="i", select_range=(n, n))[0]


def heating_time(lg, gas, x, ne_he=2.0, E=5.0):
    """1.5 (n_e + n_H + n_He) k T / (a n_e n_HII E) in kpc/(km/s).
    Own choice: ionised gas gives 1 electron per hydrogen and ne_he = 2 per helium."""
    n, xx, T, nhe = 10 ** lg, look(x, lg), look(gas.T, lg), 0.0825 * 10 ** lg
    ne = (1 - xx) * (n + ne_he * nhe)
    return (1.5 * (ne + n + nhe) * KB * T
            / (look(gas.alpha, lg) * ne * (1 - xx) * n * E * EV)) / TUNIT_S


def growth(r, lg, M, gas, a0, x, nmean=NMEAN, **kw):
    """growth times in Gyr, always on the curve and with the quick/slow rule"""
    gl, t = look(gas.gline, lg), heating_time(lg, gas, x, **kw)
    l0 = top_mode(r, lg, M, gas, gl, a0, nmean)
    if l0 <= 0:
        return np.inf, np.inf
    s0 = np.sqrt(l0)
    s = brentq(lambda q: top_mode(r, lg, M, gas, (gl + 5 / 3. * q * t) / (1 + q * t), a0,
                                  nmean) - q * q, 1e-9 * s0, s0 * (1 + 1e-9), xtol=1e-6 * s0)
    return TUNIT_GYR / s0, TUNIT_GYR / s


def wordS(t):
    return "LASTS" if t > 13.8 else ("FADES" if t >= 1.4 else "SHORT-LIVED")


# ================================================================ the run
def g3(v):
    return "%.3g" % v


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple, np.ndarray)):
        return [clean(v) for v in o]
    if isinstance(o, (bool, np.bool_)):
        return bool(o)
    if isinstance(o, (float, np.floating)):
        return float("%.6g" % o) if np.isfinite(o) else str(float(o))
    if isinstance(o, (int, np.integer)):
        return int(o)
    return o


K1_TARGET = np.array([4.00e5, 3.29e19, 1.48e19, 3.43e18, 27.3, 0.66, 1.5])
K1_NAMES = ["M_HI", "N0", "VLA", "FAST", "width", "R(1e19)", "R(1e18)"]


def k1_numbers(gas, fit, sky=FINE, mass=1.0, c200=5.72, **kw):
    s = solve_halo(7.49e9 * mass, c200, gas, **kw)
    x, ln = gas.neutral(fit)
    o = observables(s, ln, gas, [3.6], sky)
    c = o["col"][0]
    return (np.array([o["msph"][0, 0], c[0], o["vla"][0, 0], o["fast"][0, 0], o["W"][0],
                      sky.radius_at(c, 1e19), sky.radius_at(c, 1e18)]),
            10 ** s["lg"][0, 0], o["mall"][0], float(s["phi0"][0]))


def k2_numbers(gas, fit, sky=FINE, **kw):
    s = solve_halo(5e9, 11.4, gas, **kw)
    x, ln = gas.neutral(fit)
    c = sky.columns(s, ln)[0]
    r, n = np.exp(s["lr"][:, 0]), 10 ** s["lg"][:, 0]
    k = r <= s["r200"][0]
    y = 4 * np.pi * r[k] ** 3 * n[k] * RHO1
    mg = np.sum(0.5 * (y[1:] + y[:-1])) * s["h"]
    n125 = np.exp(np.interp(np.log(1.25), np.log(sky.R), np.log(c[1:])))
    return np.array([mg, c[0], sky.radius_at(c, 1e18), n125]), 10 ** s["lg"][0, 0], float(s["phi0"][0])


def main():
    J = {}
    gas = Gas()
    say("RLH1 blind second program")
    say("temperature curve: quartic smoothing spline of log T on log n; rows moved by at most "
        "%.4f dex, rms %.4f (rounding alone gives 0.0029)" % (abs(gas.resid).max(), gas.resid.std()))
    J["temperature_curve"] = dict(max_shift_dex=abs(gas.resid).max(), rms_shift_dex=gas.resid.std())

    # ------------------------------------------------------------ K1
    say("\n== K1, the authors' halo 7.49e9 Msun, c 5.72, 3.6 Mpc, exactly as written")
    say("printed: " + "  ".join("%s %s" % (a, g3(b)) for a, b in zip(K1_NAMES, K1_TARGET)))
    J["K1"] = {"printed": dict(zip(K1_NAMES, K1_TARGET))}
    for fit in "ABC":
        v, n0, mall, phi0 = k1_numbers(gas, fit)
        ok = np.abs(v / K1_TARGET - 1) <= 0.25
        say("fit %s: " % fit + "  ".join("%s %s%s" % (a, g3(b), "" if o else "*") for a, b, o in
                                         zip(K1_NAMES, v, ok))
            + "  | n0 %.3g  M_HI in r200 %.3g  -> %s" % (n0, mall, "PASS" if ok.all() else "FAIL"))
        J["K1"][fit] = dict(values=dict(zip(K1_NAMES, v)), ratio=v / K1_TARGET, n0=n0,
                            MHI_r200=mall, phi0=phi0, passed=bool(ok.all()))
    say("(* = off by more than 25 per cent.)  Depth of the potential phi(0) = %.0f (km/s)^2" % phi0)

    say("-- what would make K1 pass?  one number moved until the worst of the seven is least")
    fam = (("potential times f", 0.66, 0.80, lambda p: (gas, dict(depth=p))),
           ("cosmic mean at X r200", 1.1, 2.2, lambda p: (gas, dict(X=p))),
           ("gas hotter by tau", 1.2, 1.5, lambda p: (Gas(tscale=p), {})),
           ("halo mass times m", 0.5, 0.8, lambda p: (gas, dict(mass=p))),
           ("halo ends at r200, tau", 1.05, 1.35, lambda p: (Gas(tscale=p), dict(stop=True))))
    J["K1"]["repairs"] = {}
    miss_ = {f: [] for f in "ABC"}
    for name, lo, hi, mk in fam:
        for fit in "ABC":
            def miss(p):
                g_, kw = mk(p)
                q = np.abs(k1_numbers(g_, fit, FAST, **kw)[0] / K1_TARGET - 1)
                return float(np.max(np.where(np.isfinite(q), q, 9)))
            g = np.linspace(lo, hi, 13)
            m = [miss(p) for p in g]
            i = int(np.argmin(m))
            z = minimize_scalar(miss, bounds=(g[max(i - 1, 0)], g[min(i + 1, 12)]),
                                method="bounded", options=dict(xatol=1e-3, maxiter=14))
            miss_[fit].append(z.fun)
            g_, kw = mk(z.x)
            v, n0r = k1_numbers(g_, fit, **kw)[:2]
            kw.pop("mass", None)
            w = k2_numbers(g_, fit, **kw)[0] if name != "halo mass times m" else np.full(4, np.nan)
            k2r = np.array([w[0] / 3e7, w[1] / 1e20, w[2] / 1.25])
            say("   %-22s fit %s: %.3f  worst miss %2.0f per cent %s ratios %s n0 %.3g | K2 then %s" % (
                name, fit, z.x, 100 * z.fun, "passes" if z.fun <= 0.25 else "FAILS ",
                np.round(v / K1_TARGET, 2), n0r, np.round(k2r, 2)))
            J["K1"]["repairs"][name + " " + fit] = dict(value=z.x, worst=z.fun, ratio=v / K1_TARGET,
                                                        n0=n0r, K2_ratio=k2r)
    CH = min("ABC", key=lambda f: max(miss_[f]))
    say("largest miss over the five repairs: %s -> main line: shielding fit %s (B is carried beside it)"
        % ({f: "%.0f per cent" % (100 * max(m)) for f, m in miss_.items()}, CH))
    J["K1"]["chosen"] = CH
    J["K1"]["free_halo"] = {}
    for fit in "ABC":
        def miss2(p):
            v = k1_numbers(gas, fit, FAST, mass=np.exp(p[0]), c200=np.exp(p[1]))[0]
            q = np.abs(np.log(v / K1_TARGET))
            return float(np.max(np.where(np.isfinite(q), q, 9)))
        z = min((minimize(miss2, [np.log(m0), np.log(c0)], method="Nelder-Mead",
                          options=dict(xatol=2e-3, fatol=1e-3, maxiter=90)) for m0, c0 in ((0.62, 5.7), (0.7, 3.5))),
                key=lambda q: q.fun)
        v = k1_numbers(gas, fit, mass=np.exp(z.x[0]), c200=np.exp(z.x[1]))[0]
        say("halo that comes closest to the printed numbers in this program, fit %s: %.3g Msun, c %.3g, ratios %s"
            % (fit, 7.49e9 * np.exp(z.x[0]), np.exp(z.x[1]), np.round(v / K1_TARGET, 2)))
        J["K1"]["free_halo"][fit] = dict(M200=7.49e9 * np.exp(z.x[0]), c=np.exp(z.x[1]), ratio=v / K1_TARGET)
    tw = (27.3 / vtherm(1.0)) ** 2
    say("the printed width 27.3 km/s means hydrogen at %.3g K; on the given curve that is n = %.2g per cm^3; "
        "at n = 5e-3, 1e-2, 2e-2 the curve gives %.3g, %.3g, %.3g K" % (
            tw, 10 ** np.interp(-tw, -gas.T[2300:4500], LGN[2300:4500]), *look(gas.T, np.log10([5e-3, 1e-2, 2e-2]))))

    # ------------------------------------------------------------ K2
    say("\n== K2, halo 5e9 Msun, c 11.4 (wanted: gas 3e7, N0 1e20, 1e18 at 1.25 kpc, factor 2)")
    J["K2"] = {}
    for fit in "ABC":
        w, n0b, phib = k2_numbers(gas, fit)
        q = np.array([w[0] / 3e7, w[1] / 1e20, w[2] / 1.25])
        ok = bool(np.all((q > 0.5) & (q < 2)))
        say("fit %s: gas in r200 %.3g  N0 %.3g  R(1e18) %.3g kpc  N(1.25 kpc) %.3g  n0 %.3g  phi(0) %.0f -> %s"
            % (fit, w[0], w[1], w[2], w[3], n0b, phib, "PASS" if ok else "FAIL"))
        J["K2"][fit] = dict(gas=w[0], N0=w[1], R18=w[2], N125=w[3], n0=n0b, phi0=phib, passed=ok)
    say("K1 and K2 haloes have the same depth (%.0f and %.0f): with the mean reached at infinity "
        "they must have the same central density whatever the temperature curve is" % (phi0, phib))

    # ------------------------------------------------------------ K3
    say("\n== K3, one temperature (1.6e4 K)")
    iso = Gas(iso=1.6e4)
    s2 = SIG2_1 * 1.6e4
    J["K3"] = {}
    for tag, a0, n in (("very weak pull (a0 x 1000), n0 0.01", 1e3 * A0["canonical"], 0.01),
                       ("canonical a0, n0 1e-6", A0["canonical"], 1e-6),
                       ("canonical a0, n0 1e-4", A0["canonical"], 1e-4),
                       ("canonical a0, n0 0.01", A0["canonical"], 0.01)):
        end = max(np.log10(n) - 6.0, -8.9)
        s = solve_cloud([n], a0, iso, nmean=0.0, lgend=end, smax=9)
        x = np.exp(s["lr"][:, 0]) / s["rs"][0]
        xe = s["redge"][0] / s["rs"][0]
        full = s["medge"][0] * (1 + xe ** 1.5) ** 2 / xe ** 3    # carried to infinity
        k = s["lg"][:, 0] > end
        dev = np.max(np.abs(10 ** (s["lg"][k, 0] - np.log10(n)) * (1 + x[k] ** 1.5) ** 3 - 1))
        q = full / (81 * s2 ** 2 / (4 * G * a0))
        ok = abs(q - 1) < 0.02 and dev < 0.02
        say("%-38s mass / (81 sigma^4/4 G a0) = %.4f, largest density miss %.4f -> %s"
            % (tag, q, dev, "PASS" if ok else "outside 2 per cent"))
        J["K3"][tag] = dict(mass_ratio=q, density_miss=dev, passed=bool(ok))

    # ------------------------------------------------------------ K4
    say("\n== K4, stability program")
    s = solve_cloud([1.0], 0.0, iso, nmean=0.0, lgend=-3.0, h=0.005, smax=9)
    lam = lambda C: (lambda q: top_mode(*q, iso, np.ones_like(q[0]), 0.0))(shells(s, 0, -np.log10(C)))
    Cc = brentq(lam, 10, 20, xtol=1e-4)
    say("Newton, one temperature: unstable above density contrast %.3f (14.04) -> %s"
        % (Cc, "PASS" if abs(Cc / 14.04 - 1) < 0.01 else "FAIL"))
    J["K4"] = dict(newton_contrast=Cc)
    CON = [2, 14.04, 1e2, 1e3, 1e4, 1e5, 1e6]
    for tag, a0, ns_ in (("weak pull (a0 x 1000)", 1e3 * A0["canonical"], (0.01,)),
                         ("canonical a0", A0["canonical"], (1e-4, 1e-2, 1e-1))):
        for n in ns_:
            s = solve_cloud([n], a0, iso, nmean=0.0, lgend=np.log10(n) - 6.5, h=0.01, smax=9)
            u = 1 / s2
            row = []
            for C in CON:
                q = shells(s, 0, np.log10(n) - np.log10(C))
                row.append(top_mode(*q, iso, np.ones_like(q[0]), a0) * q[0][-1] ** 2 * u)
            say("law, one temperature, %-22s n0 %.0e: s^2 R^2/sigma^2 at contrast %s = %s" % (
                tag, n, ["%.0e" % C for C in CON], ["%.2f" % z for z in row]))
            J["K4"]["law %s n0 %.0e" % (tag, n)] = dict(contrast=CON, s2=row)
    # the case that matters here: edge at the cosmic mean
    for n in (3e-3, 5e-3, 1e-2, 1e-1):
        s = solve_cloud([n], A0["canonical"], iso, h=0.01)
        q = shells(s, 0, LGM)
        l = top_mode(*q, iso, np.ones_like(q[0]), A0["canonical"], NMEAN)
        say("law, one temperature, canonical a0, edge at the cosmic mean, n0 %.0e: s^2 R^2/sigma^2 = %.2f %s"
            % (n, l * q[0][-1] ** 2 / s2, "(no growing mode)" if l < 0 else "(GROWS, %.0f Gyr)" % (TUNIT_GYR / np.sqrt(l))))
        J["K4"]["law edge at mean n0 %.0e" % n] = l * q[0][-1] ** 2 / s2
    say("time so far %.0f s" % (time.time() - T0))

    # ------------------------------------------------------------ law tables and word H
    N0G = 10 ** np.linspace(-4, 0, 65)
    J["law"], J["H"] = {}, {}
    TABS, BEST = {}, {}
    for foot, a0 in A0.items():
        sol = solve_cloud(N0G, a0, gas)
        J["law"][foot] = dict(n0=N0G, Mgas=sol["medge"], redge_kpc=sol["redge"])
        for uvb, fit in [(u, f) for f in CH + "ABC".replace(CH, "") for u in UVB]:
            x, ln = gas.neutral(fit, uvb)
            o = observables(sol, ln, gas)
            TABS[foot, uvb, fit] = o
            J["law"][foot]["%s fit %s" % (uvb, fit)] = dict(
                MHI_all=o["mall"], MHI_5kpc=o["msph"][:, -1], MHI_5kpc_projected=o["mprj"][:, -1],
                N0=o["N0"], patch_kpc=o["fwhm"], THI=o["tall"], width=o["W"],
                width_5kpc=o["Wap"][:, -1], VLA=o["vla"][:, -1], FAST=o["fast"][:, -1])
        o = TABS[foot, "HM01", CH]
        say("\n== The law, %s, HM01, shielding fit %s (rings at 3.6 Mpc)" % (foot, CH))
        say("   n0      Mgas    edge   M_HI    M_HI<5   N0       patch  T_HI   width  VLA      FAST")
        for j in range(0, 65, 4):
            say("%.2e %.3g %5.1f %.2e %.2e %.2e %5.2f %6.0f %5.1f %.2e %.2e" % (
                N0G[j], sol["medge"][j], sol["redge"][j], o["mall"][j], o["msph"][j, -1], o["N0"][j],
                o["fwhm"][j], o["tall"][j], o["W"][j], o["vla"][j, -1], o["fast"][j, -1]))
    say("\n== Word H (K1 failed, so by the rules no word may be given; these are what it would be)")
    for fit in CH + "ABC".replace(CH, ""):
        say("---- shielding fit %s%s" % (fit, "" if fit == "A" else
                                         " (its densities moved with the shielding density for HM12 and FG09)"))
        x, ln = gas.neutral(fit)
        for foot, a0 in A0.items():
            H = J["H"].setdefault(foot, {})[fit] = {}
            b = Fit2(N0G, TABS[foot, "HM01", fit]).best(DATA)
            s = solve_cloud([b["n0"]], a0, gas, h=0.01)
            d = describe(s, ln, gas, b["D"], DATA)
            p = chi2dist.sf(d["chi2"], 3)
            d.update(n0=b["n0"], p=p, word=wordH(p), Mgas=float(s["medge"][0]),
                     redge=float(s["redge"][0]), chi2_from_tables=b["chi2"],
                     vflat=float((G * s["medge"][0] * a0) ** 0.25))
            H["base"] = d
            BEST[foot, fit] = d
            q = d["pred"]
            say("%s: n0 %.3g, D %.3g Mpc, chi^2 %.2f (tables %.2f), p %.3f -> %s" % (
                foot, b["n0"], b["D"], d["chi2"], b["chi2"], p, wordH(p)))
            say("   VLA %.3g, FAST ring %.3g, flux %.3g, width %.3g | misses in sigma %s" % (
                q["vla"], q["fast"], q["flux"], q["width"], np.round(d["pulls"], 2)))
            say("   gas %.3g Msun, edge %.3g kpc, patch %.3g kpc, true central column %.3g, M_HI %.3g "
                "(%.3g in the aperture), T_HI %.0f, flat speed %.3g" % (
                    d["Mgas"], d["redge"], d["patch_kpc"], d["N0"], d["MHI_all"], d["MHI_aperture"],
                    d["THI"], d["vflat"]))
            words = []
            for tag, uvb, dat, fl, wd, isfr in (
                    ("second measurement", "HM01", DATA2, "flux", "W", 1),
                    ("HM12", "HM12", DATA, "flux", "W", 1),
                    ("FG09", "FG09", DATA, "flux", "W", 1),
                    ("(extra) width from the flux aperture only", "HM01", DATA, "flux", "Wap", 0),
                    ("(extra) flux from a seen-through cylinder", "HM01", DATA, "fluxprj", "W", 0)):
                v = Fit2(N0G, TABS[foot, uvb, fit], fl, wd).best(dat)
                pv = chi2dist.sf(v["chi2"], 3)
                v.update(p=pv, word=wordH(pv))
                H[tag] = v
                if isfr:
                    words.append(wordH(pv))
                q = v["pred"]
                say("   %-43s chi^2 %.2f p %.3f %-8s n0 %.3g D %.3g | %.3g %.3g %.3g %.3g" % (
                    tag, v["chi2"], pv, wordH(pv), v["n0"], v["D"], q["vla"], q["fast"], q["flux"], q["width"]))
            H["FRAGILE"] = any(w != wordH(p) for w in words)
            say("   FRAGILE: %s" % ("yes" if H["FRAGILE"] else "no"))
    say("-- extra: other temperature curves")
    for tag, g_ in (("through every row", Gas(0.0)), ("smoothed three times more", Gas(3.0)),
                    ("1.16 times hotter", Gas(tscale=1.16)), ("1.35 times hotter", Gas(tscale=1.35))):
        for foot, a0 in A0.items():
            nn = 10 ** np.linspace(-3.0, -1.2, 21)
            s = solve_cloud(nn, a0, g_, h=0.03)
            for fit, uvb in (("A", "HM01"), ("B", "HM01")) + ((("A", "HM12"), ("A", "FG09"))
                                                              if tag.startswith("1.16") else ()):
                v = Fit2(nn, observables(s, g_.neutral(fit, uvb)[1], g_, sky=FAST)).best(DATA)
                pv = chi2dist.sf(v["chi2"], 3)
                v.update(p=pv, word=wordH(pv), Mgas=float(np.interp(np.log(v["n0"]), np.log(nn), s["medge"])))
                J["H"][foot][fit]["(extra) curve %s %s" % (tag, uvb)] = v
                say("   %-26s %-9s fit %s %s chi^2 %.2f p %.3f %-8s n0 %.3g D %.3g gas %.3g width %.3g" % (
                    tag, foot, fit, uvb, v["chi2"], pv, wordH(pv), v["n0"], v["D"], v["Mgas"], v["pred"]["width"]))
    say("time so far %.0f s" % (time.time() - T0))

    # ------------------------------------------------------------ cold halo
    say("\n== Cold halo, same data (mass, concentration and distance free, 2 degrees of freedom)")
    J["cold_halo"] = {}
    nn = 10 ** np.linspace(-2.9, -1.1, 19)
    for fit in CH + "".join(f for f in "AB" if f != CH):
        x, ln = gas.neutral(fit)
        keep = {}

        def at_c(lc):
            c = 10 ** lc
            s = solve_halo(mass_for_n0(nn, c, gas), c, gas)
            keep[lc] = Fit2(nn, observables(s, ln, gas, sky=FAST)).best(DATA)
            return keep[lc]["chi2"]
        z = minimize_scalar(at_c, bounds=(0.0, 1.2), method="bounded", options=dict(xatol=3e-3))
        b, c = keep[z.x], 10 ** z.x
        M = float(mass_for_n0(b["n0"], c, gas))
        d = describe(solve_halo(M, c, gas, nr=900), ln, gas, b["D"], DATA)
        p = chi2dist.sf(d["chi2"], 2)
        d.update(M200=M, c=c, n0=b["n0"], p=p, word=wordH(p))
        J["cold_halo"][fit] = d
        q = d["pred"]
        say("fit %s: chi^2 %.2f (tables %.2f), p %.3f; M200 %.3g, c %.3g, n0 %.3g, D %.3g | %.3g %.3g %.3g %.3g"
            % (fit, d["chi2"], b["chi2"], p, M, c, b["n0"], b["D"], q["vla"], q["fast"], q["flux"], q["width"]))
        lo = [k for k in keep if keep[k]["chi2"] < z.fun + 1]
        say("        concentrations tried within 1 of the best chi^2: %.3g to %.3g" % (10 ** min(lo), 10 ** max(lo)))
        if fit == CH:
            m3 = {}
            for M3, c3 in ((7.49e9, 5.72),):
                s = solve_halo(M3, c3, gas)
                o = observables(s, ln, gas)
                cc = [float((chi_terms(dict(vla=o["vla"][0, i], fast=o["fast"][0, i], flux=o["flux"][0, i],
                                            width=o["W"][0], dist=DG[i]), DATA) ** 2).sum()) for i in range(len(DG))]
                say("        the authors' own halo in this program: best chi^2 %.3g" % min(cc))
                J["cold_halo"]["authors_halo_chi2"] = min(cc)

    # ------------------------------------------------------------ neutral gas alone
    say("\n== The law fed by neutral gas alone (1.33 x hydrogen mass)")
    J["neutral_only"] = {}
    nn = 10 ** np.linspace(-3.2, 0.4, 46)
    for foot, a0 in A0.items():
        x, ln = gas.neutral(CH)
        s = solve_cloud(nn, a0, gas, neutral=ln, h=0.03, smax=12)
        o = observables(s, ln, gas)
        v = Fit2(nn, o).best(DATA)
        i = int(np.argmin(abs(np.log(nn / v["n0"]))))
        v.update(p=chi2dist.sf(v["chi2"], 3), redge=float(s["redge"][i]), source=float(s["medge"][i]),
                 chi2_aperture_width=Fit2(nn, o, "flux", "Wap").best(DATA)["chi2"])
        J["neutral_only"][foot] = v
        q = v["pred"]
        say("%s: best chi^2 %.1f (p %.1e; %.1f with the width from the aperture), n0 %.3g, D %.3g | "
            "%.3g %.3g %.3g %.3g | edge %.3g kpc" % (
                foot, v["chi2"], v["p"], v["chi2_aperture_width"], v["n0"], v["D"], q["vla"], q["fast"],
                q["flux"], q["width"], v["redge"]))
    say("time so far %.0f s" % (time.time() - T0))

    # ------------------------------------------------------------ word T
    say("\n== Word T: gas thinner than n1 does not feed the pull")
    J["T"] = {}
    N1 = np.unique(np.concatenate([[1e-6, 1e-5, 5.4e-5, 1.5e-4, 4e-4, 6.6e-4],
                                   10 ** np.arange(-3.4, -2.19, 0.05)]))
    NC = 15
    gridn = np.array([np.linspace(np.log10(max(2e-3, 1.02 * n)), np.log10(2.2e-2), NC) for n in N1])
    lim = chi2dist.isf(0.05, 3)
    for foot, a0 in A0.items():
        big = solve_cloud(10 ** gridn.ravel(), a0, gas, n1=np.repeat(N1, NC), h=0.04, smax=19)
        parts = []
        for i in range(len(N1)):
            k = slice(i * NC, (i + 1) * NC)
            parts.append({q: (v[:, k] if v.ndim == 2 else v[k]) for q, v in big.items()
                          if isinstance(v, np.ndarray)})
            parts[-1]["h"] = big["h"]
        for fit in "AB":
            ln = gas.neutral(fit)[1]
            rows = []
            for i, n in enumerate(N1):
                s = parts[i]
                o = observables(s, ln, gas, sky=FAST)
                f1, f2 = (Fit2(10 ** gridn[i], o, "flux", w).best(DATA) for w in ("W", "Wap"))
                e = [float(np.exp(np.interp(np.log10(f["n0"]), gridn[i], np.log(s["rout"])))) for f in (f1, f2)]
                rows.append(dict(n1=n, chi2=f1["chi2"], width=f1["pred"]["width"], n0=f1["n0"], D=f1["D"],
                                 edge=e[0], chi2_ap=f2["chi2"], width_ap=f2["pred"]["width"], n0_ap=f2["n0"],
                                 D_ap=f2["D"], edge_ap=e[1],
                                 source=float(np.interp(np.log10(f2["n0"]), gridn[i], s["medge"]))))
            R = J["T"].setdefault(foot, {})[fit] = dict(rows=rows)
            say("%s, fit %s\n   n1 | T over all the hydrogen: chi^2, width, edge kpc | over the flux aperture: "
                "chi^2, width, edge kpc, source Msun   (edge above 1e8: never reached)" % (foot, fit))
            for w in rows:
                if (fit == CH and w["n1"] < 2.6e-3) or w["n1"] in (5.4e-5, 4e-4, 6.6e-4):
                    say("   %.2e | %7.2f %5.1f %8.3g | %7.2f %5.1f %8.3g %.3g" % (
                        w["n1"], w["chi2"], w["width"], w["edge"], w["chi2_ap"], w["width_ap"], w["edge_ap"], w["source"]))
            for key, ed, tag in (("chi2", "edge", "all the hydrogen"), ("chi2_ap", "edge_ap", "hydrogen in the flux aperture")):
                # no edge (the density never falls to the cosmic mean within 1e8 kpc) = not held
                y = np.array([w[key] for w in rows])
                has = np.array([w[ed] < 1e8 for w in rows])
                n_T, why = None, ""
                for i in range(len(y)):
                    if y[i] < lim and has[i]:
                        n_T, why, e_T = N1[i], "last cut tried", rows[i][ed]
                        if i + 1 < len(y) and not has[i + 1]:
                            why = "beyond it there is no edge"
                        elif i + 1 < len(y) and y[i + 1] >= lim:
                            t = (lim - y[i]) / (y[i + 1] - y[i])
                            mix = lambda a, b: float(np.exp(np.log(a) * (1 - t) + np.log(b) * t))
                            n_T, e_T, why = mix(N1[i], N1[i + 1]), mix(rows[i][ed], rows[i + 1][ed]), "p = 0.05"
                R[tag] = dict(n1=n_T, edge_kpc=e_T, limit=why)
                say("   densest cut still held, T over %-30s %.3g (%s; the edge is then at %.3g kpc)" % (
                    tag + ":", n_T, why, e_T))
    say("time so far %.0f s" % (time.time() - T0))

    # ------------------------------------------------------------ word S
    say("\n== Word S: fastest radial mode at the best fit")
    J["S"] = {}
    for foot, a0 in A0.items():
        x = gas.neutral("B")[0]
        n0 = BEST[foot, "B"]["n0"]
        c, t = growth(*shells(solve_cloud([n0], a0, gas, h=0.005), 0, LGM), gas, a0, x)
        say("(extra) %s, best fit of shielding fit B, n0 %.3g: %.3g Gyr with the rule -> %s; %.3g Gyr on the curve -> %s"
            % (foot, n0, t, wordS(t), c, wordS(c)))
        J["S"][foot + " fit B"] = dict(rule_Gyr=t, curve_Gyr=c)
    x, ln = gas.neutral(CH)
    for foot, a0 in A0.items():
        n0 = BEST[foot, CH]["n0"]
        s = solve_cloud([n0], a0, gas, h=0.005)
        q = shells(s, 0, LGM)
        c, t = growth(*q, gas, a0, x)
        d = dict(rule_Gyr=t, curve_Gyr=c, word=wordS(t), word_on_curve=wordS(c))
        d["mean_term_left_out"] = growth(*q, gas, a0, x, nmean=0.0)
        d["E_3.9_eV"] = growth(*q, gas, a0, x, E=3.9)[1]
        d["one_electron_per_helium"] = growth(*q, gas, a0, x, ne_he=1.0)[1]
        g0 = Gas(0.0)
        s_ = solve_cloud([n0], a0, g0, h=0.005)
        d["curve_through_every_row"] = growth(*shells(s_, 0, LGM), g0, a0, g0.neutral(CH)[0])
        J["S"][foot] = d
        say("%s: n0 %.3g: growth time %.3g Gyr with the quick/slow rule -> %s; %.3g Gyr always on the curve -> %s"
            % (foot, n0, t, wordS(t), c, wordS(c)))
        say("   rule time with 3.9 eV of heat %.3g, with one electron per helium %.3g, curve through every row %.3g "
            "(on the curve %.3g); mean-density term left out %.3g (on the curve %.3g)" % (
                d["E_3.9_eV"], d["one_electron_per_helium"], d["curve_through_every_row"][1],
                d["curve_through_every_row"][0], d["mean_term_left_out"][1], d["mean_term_left_out"][0]))
        th = heating_time(q[1], gas, x) * TUNIT_GYR
        say("   heating time: %s" % ", ".join("%.3g Gyr at %.3g kpc" % (np.interp(R, q[0], th), R) for R in (0.1, 3, 10, 15, 30, 60)))
    ss = {}
    for foot, a0 in A0.items():
        nn = np.array([3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1])
        s = solve_cloud(nn, a0, gas, h=0.01)
        ss[foot] = [growth(*shells(s, j, LGM), gas, a0, x) for j in range(len(nn))]
        say("%s, other central densities (rule, on the curve; Gyr): %s" % (
            foot, "; ".join("%.0e: %.3g, %.3g" % (n, b, a) for n, (a, b) in zip(nn, ss[foot]))))
        J["S"][foot]["others"] = dict(n0=nn, curve_rule=ss[foot])

    # ------------------------------------------------------------ mutate
    say("\n== MUTATE: a0 times 4")
    J["MUTATE"] = {}
    for foot, a0 in A0.items():
        n0 = BEST[foot, CH]["n0"]
        s = solve_cloud([n0], 4 * a0, gas, h=0.01)
        nn = 10 ** np.linspace(-3.2, -1.2, 25)
        s4 = solve_cloud(nn, 4 * a0, gas, h=0.03)
        v = Fit2(nn, observables(s4, ln, gas, sky=FAST)).best(DATA)
        q = BEST[foot, CH]["Mgas"] / float(s["medge"][0])
        say("%s: gas mass at the same n0 falls %.2f times; best chi^2 %.2f (was %.2f)" % (
            foot, q, v["chi2"], BEST[foot, CH]["chi2"]))
        J["MUTATE"][foot] = dict(mass_falls=q, chi2=v["chi2"])
    say("\nrun time %.0f s wall, %.0f s processor" % (time.time() - T0, time.process_time()))
    with open(os.path.join(HERE, "blind.json"), "w") as f:
        json.dump(clean(J), f, indent=1)
    with open(os.path.join(HERE, "blind.out"), "w") as f:
        f.write("\n".join(OUTLINES) + "\n")


if __name__ == "__main__":
    main()
