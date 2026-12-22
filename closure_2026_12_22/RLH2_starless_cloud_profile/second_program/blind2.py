#!/usr/bin/env python3
"""
RLH2, blind second program: the seven ring averages of J1351+0039.
Written only from rlh_blind2/CRITERIA.md, rlh_blind2/rings.tsv and my own RLH1 program (blind.py);
the temperature table is my own copy from the first job.  No other program or output was opened.

Units inside: radius kpc, speed km/s, mass Msun, hydrogen number density per cm^3,
column per cm^2, angle arcsec.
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
from scipy.special import ive
from scipy.stats import ncx2

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "gas_curve_my_copy.tsv")
RINGS = os.path.join(HERE, "rings.tsv")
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


# ================================================================ RLH2: the rings
def ring_window(tel, a, b):
    """share of a round Gaussian beam centred at angle THG that falls between a and b (arcsec)"""
    s = BEAMS[tel][1]
    q = THG ** 2 / s ** 2
    lo = ncx2.cdf(a * a / s / s, 2, q) if a > 0 else 0.0
    return ncx2.cdf(b * b / s / s, 2, q) - lo


ROWS = [ln.split() for ln in open(RINGS) if ln.strip() and not ln.startswith("#")]
TEL = [q[0].lower() for q in ROWS]
NUM = np.array([[float(v) for v in q[1:]] for q in ROWS])
AB, VAL, ERR = NUM[:, :2] * 60.0, NUM[:, 2], 0.5 * (NUM[:, 4] - NUM[:, 3])
NAMES = ["%s %.3g-%.3g'" % (t.upper(), a, b) for t, (a, b) in zip(TEL, NUM[:, :2])]
WID, DST = (30.7, 2.7), (3.6, 0.7)
CMED, CSIG = np.log10(13.0), 0.16
assert len(ROWS) == 7 and TEL == ["vla"] * 2 + ["fast"] * 5


def windows(shrink=1.0):
    return [(ring_window(t, a * (shrink if t == "vla" else 1), b * (shrink if t == "vla" else 1)),
             (b * b - a * a) * (shrink ** 2 if t == "vla" else 1)) for t, (a, b) in zip(TEL, AB)]


def off_centre(wins, off):
    """FAST rings centred `off` arcsec away from the source: the window averaged over direction"""
    ph = (np.arange(64) + 0.5) * np.pi / 64
    q = np.sqrt(THG[:, None] ** 2 + off ** 2 - 2 * THG[:, None] * off * np.cos(ph))
    return [(np.interp(q, THG, W, right=0.0).mean(1), dA) if t == "fast" else (W, dA) for t, (W, dA) in zip(TEL, wins)]


WINS, WINS_HALF = windows(), windows(0.5)


def ring_means(sky, col, D, wins=WINS):
    """beam-convolved column averaged over each ring: clouds x distances x rings"""
    D = np.atleast_1d(np.asarray(D, float))
    th = sky.R[None, :] / (D[:, None] * 1000) * ARC
    out = np.empty((len(col), len(D), len(wins)))
    for i, (W, dA) in enumerate(wins):
        w = np.interp(th, THG, W, right=0.0) * th ** 2 * sky.d * 2 / dA
        w[:, 0] *= 0.5
        inner = np.interp(th[:, 0], THG, W) * th[:, 0] ** 2 / dA
        out[:, :, i] = np.einsum("jr,dr->jd", col[:, 1:], w) + col[:, :1] * inner[None, :]
    return out


def seen_at(sky, c, D, tel, Rkpc):
    """beam-convolved column AT distance Rkpc from the centre (known answer K)"""
    s, b = BEAMS[tel][1], Rkpc / (D * 1000) * ARC
    th = np.linspace(0, b + 9 * s, 6001)
    N = np.interp(np.log(np.maximum(th, 1e-9) / ARC * D * 1000), np.log(sky.R), c[1:], left=c[0])
    y = N * th / s ** 2 * np.exp(-(th - b) ** 2 / (2 * s * s)) * ive(0, th * b / s ** 2)
    return float(np.sum(0.5 * (y[1:] + y[:-1])) * (th[1] - th[0]))


# noise that is white on the sky before the beam: how much two rings then share (extra run only)
def shared_noise():
    C = np.eye(7)
    for i in range(7):
        for j in range(7):
            if TEL[i] == TEL[j]:
                f = lambda a, b: np.sum(WINS[a][0] * WINS[b][0] * THG)
                C[i, j] = f(i, j) / np.sqrt(f(i, i) * f(j, j))
    return C


CORR = shared_noise()
Q_ALL = np.eye(7)
Q_ODD = np.diag([1.0, 0, 1, 0, 1, 0, 1])
Q_EVEN = np.diag([0.0, 1, 0, 1, 0, 1, 0])
Q_CORR = np.linalg.inv(CORR)


class Obs:
    """what is fitted: ring values (errors always the plotted ones), width, distance, weights, windows"""

    def __init__(self, Q=Q_ALL, wins=None, val=VAL, wid=WID[0], dst=DST[0]):
        self.Q, self.wins, self.val, self.wid, self.dst = Q, WINS if wins is None else wins, val, wid, dst

    def chi2(self, ring, W, D):
        t = (ring - self.val) / ERR
        return (np.einsum("...i,ij,...j->...", t, self.Q, t) + ((W - self.wid) / WID[1]) ** 2
                + ((D - self.dst) / DST[1]) ** 2)


# ---------------------------------------------------------------- haloes that end at r200
def halo_mass(n0, c, gas):
    """mass whose potential (halo mass stops at r200) gives central density n0 at concentration c"""
    mc = np.log(1 + c) - c / (1 + c)
    k = G * (800 * np.pi * RHOCRIT / 3) ** (1 / 3.) * ((c - np.log(1 + c)) / mc + 1)
    return (look(gas.h, np.log10(n0)) / k) ** 1.5


def width_of(sol, ln, gas):
    return vtherm(hydrogen(sol, ln, gas, np.array([5.0]))[1])


class Setup:
    """one gas (temperature factor, background): law clouds for both footings and a grid of haloes"""
    N0L = 10 ** np.linspace(-3.3, -1.2, 36)
    N0H = np.linspace(-2.7, -0.7, 15)
    LC = np.linspace(0.0, 1.9, 20)

    def __init__(self, tau, uvb, fit="A"):
        self.gas, self.tag = Gas(tscale=tau), "gas x %.2f, %s" % (tau, uvb)
        self.ln = self.gas.neutral(fit, uvb)[1]
        self.law = {}
        for foot, a0 in A0.items():
            s = solve_cloud(self.N0L, a0, self.gas)
            self.law[foot] = (s, FINE.columns(s, self.ln), width_of(s, self.ln, self.gas))
        self.halo = []
        for lc in self.LC:
            s = solve_halo(halo_mass(10 ** self.N0H, 10 ** lc, self.gas), 10 ** lc, self.gas, stop=True, nr=350)
            self.halo.append((FAST.columns(s, self.ln), width_of(s, self.ln, self.gas)))

    # ---- the law: tables in central density and distance, then the answer straight from the solution
    def fit_law(self, foot, ob):
        s, col, W = self.law[foot]
        x, y = np.log10(self.N0L), np.log(DG[:-1])
        z = np.log(ring_means(FINE, col, DG[:-1], ob.wins))
        sp = [RectBivariateSpline(x, y, z[:, :, i], kx=3, ky=3) for i in range(7)]
        sw = CubicSpline(x, np.log(W))

        def f(p, D):
            r = np.stack([np.exp(q(p, np.log(D), grid=False)) for q in sp], -1)
            return ob.chi2(r, np.exp(sw(p)), D)
        X, DD = np.meshgrid(np.linspace(x[0], x[-1], 170), np.linspace(1.2, 7.4, 125), indexing="ij")
        c = f(X.ravel(), DD.ravel())
        i = int(np.argmin(c))
        g = lambda p: float(f(np.clip(p[0], x[0], x[-1]), np.clip(p[1], 1.1, 7.5))) + 1e3 * (
            max(x[0] - p[0], p[0] - x[-1], 0) + max(1.1 - p[1], p[1] - 7.5, 0))
        m = minimize(g, [X.ravel()[i], DD.ravel()[i]], method="Nelder-Mead", options=dict(xatol=1e-5, fatol=1e-7))
        n0, D = 10 ** m.x[0], float(m.x[1])
        s = solve_cloud([n0], A0[foot], self.gas, h=0.01)
        d = self.describe(s, D, ob)
        d.update(n0=float(n0), chi2_tables=float(m.fun), Mgas=float(s["medge"][0]), edge_kpc=float(s["redge"][0]))
        return d

    # ---- haloes: coarse grid for the start, then every trial computed afresh
    def fit_halo(self, ob, prior, fixc=None):
        pr = lambda lc: ((lc - CMED) / CSIG) ** 2 if prior else 0.0

        def trial(p, sky=FAST, nr=350):
            lg, lD, lc = p[0], p[1], (p[2] if fixc is None else np.log10(fixc))
            if not (-3.5 < lg < 0.5 and 0.09 < lD < 2.02 and -0.3 < lc < 2.3):
                return 1e6
            s = solve_halo(halo_mass(10 ** lg, 10 ** lc, self.gas), 10 ** lc, self.gas, stop=True, nr=nr)
            r = ring_means(sky, sky.columns(s, self.ln), np.exp(lD), ob.wins)[0, 0]
            return float(ob.chi2(r, width_of(s, self.ln, self.gas)[0], np.exp(lD))) + pr(lc)
        DD, best = DG[:-1], []
        for lc, (col, W) in zip(self.LC, self.halo):
            if fixc is not None and abs(lc - np.log10(fixc)) > 0.06:
                continue
            c = ob.chi2(ring_means(FAST, col, DD, ob.wins), W[:, None], DD[None, :]) + pr(lc)
            i, j = np.unravel_index(int(np.argmin(c)), c.shape)
            best.append((c[i, j], self.N0H[i], np.log(DD[j]), lc))
        best.sort()
        starts = [best[0]] + [b for b in best[1:] if abs(b[3] - best[0][3]) > 0.35][:1]
        zs = []
        for b in starts:
            x0 = np.array(b[1:] if fixc is None else b[1:3])
            sim = np.vstack([x0] + [x0 + np.eye(len(x0))[k] * [0.08, 0.08, 0.12][k] for k in range(len(x0))])
            zs.append(minimize(trial, x0, method="Nelder-Mead",
                               options=dict(initial_simplex=sim, xatol=4e-4, fatol=2e-4, maxiter=400)))
        z = min(zs, key=lambda q: q.fun)
        c = 10 ** z.x[2] if fixc is None else fixc
        M = float(halo_mass(10 ** z.x[0], c, self.gas))
        s = solve_halo(M, c, self.gas, stop=True, nr=900)
        d = self.describe(s, float(np.exp(z.x[1])), ob)
        d.update(n0=float(10 ** z.x[0]), M200=M, c=float(c), chi2_data=d["chi2"], pull_c=float((np.log10(c) - CMED) / CSIG),
                 r200=float(s["r200"][0]), starts=[float(q.fun) for q in zs])
        d["chi2"] += pr(np.log10(c))
        return d

    def describe(self, s, D, ob):
        col = FINE.columns(s, self.ln)
        r = ring_means(FINE, col, D, ob.wins)[0, 0]
        W = float(width_of(s, self.ln, self.gas)[0])
        t = (r - ob.val) / ERR
        return dict(chi2=float(ob.chi2(r, W, D)), D=D, rings=r, miss=t, width=W, miss_width=(W - ob.wid) / WID[1],
                    miss_D=(D - ob.dst) / DST[1], N0=float(col[0, 0]),
                    patch_kpc=float(2 * FINE.radius_at(col[0], col[0, 0] / 2)),
                    MHI=float(hydrogen(s, self.ln, self.gas, np.array([5.0]))[0][0]))


# ================================================================ the run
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


def word1(d):
    return "FAVOURS THE LAW" if d <= -4 else ("FAVOURS THE HALO" if d >= 4 else "CANNOT TELL")


def word2(p):
    return "HOLDS" if p >= 0.05 else ("STRAINED" if p >= 0.003 else "FAILS")


def line(tag, d, p, extra=""):
    say("  %-14s chi^2 %6.2f  p %.3g  n0 %.3g  D %.3g Mpc  %s" % (tag, d["chi2"], p, d["n0"], d["D"], extra))
    say("  %14s misses %s | width %.3g (%+.2f)  D %+.2f | N0 %.3g  patch %.3g kpc  M_HI %.3g" % (
        "", " ".join("%+.2f" % v for v in d["miss"]), d["width"], d["miss_width"], d["miss_D"], d["N0"], d["patch_kpc"], d["MHI"]))


def main():
    J = dict(rings=dict(names=NAMES, value=VAL, error=ERR))
    say("RLH2 blind second program")
    for n, v, e in zip(NAMES, VAL, ERR):
        say("  %-16s %.4g +- %.3g" % (n, v, e))

    # ---------------------------------------------------------- K
    say("\n== K: the authors' halo, 7.49e9 Msun, c 5.72, 3.6 Mpc, beam-convolved curve")
    KP = (("vla", 0.23, 1.57e19), ("vla", 0.69, 9.23e18), ("fast", 0.52, 3.66e18), ("fast", 1.57, 2.12e18))
    J["K"] = {}
    for tau, uvb in ((1.16, "HM01"), (1.0, "HM01"), (1.16, "HM12"), (1.16, "FG09")):
        g_ = Gas(tscale=tau)
        ln = g_.neutral("A", uvb)[1]
        s = solve_halo(7.49e9, 5.72, g_, stop=True, nr=900)
        c = FINE.columns(s, ln)[0]
        q = np.array([seen_at(FINE, c, 3.6, t, R) / v for t, R, v in KP])
        ok = bool(np.all(np.abs(q - 1) <= 0.35))
        say("gas x %.2f, %s: ratios to the drawn curve %s -> %s" % (
            tau, uvb, " ".join("%.3g" % v for v in q), ("PASS" if ok else "FAIL") if (tau, uvb) == (1.16, "HM01") else
            "(for information: %s)" % ("within 35 per cent" if ok else "outside 35 per cent")))
        J["K"]["%.2f %s" % (tau, uvb)] = dict(ratio=q, passed=ok)
        if (tau, uvb) == (1.16, "HM01"):
            r = ring_means(FINE, c[None, :], 3.6)[0, 0]
            W = width_of(s, ln, g_)[0]
            x = float(Obs().chi2(r, W, 3.6))
            say("   the same halo against the seven rings, width and distance: chi^2 %.2f, misses %s, width %.3g; pull of c 5.72 on the relation %.2f"
                % (x, " ".join("%+.2f" % v for v in (r - VAL) / ERR), W, ((np.log10(5.72) - CMED) / CSIG) ** 2))
            J["K"]["authors_halo_on_rings"] = dict(chi2=x, miss=(r - VAL) / ERR, width=W)

    # ---------------------------------------------------------- the runs
    J["runs"] = {}
    main_set = Setup(1.16, "HM01")
    KEEP1, KEEP2 = np.diag([1.0, 0, 1, 1, 1, 1, 1]), np.diag([0.0, 1, 1, 1, 1, 1, 1])
    # extra: the other backgrounds with the gas factor that brings the authors' halo back onto their curve
    tuned = {}
    for uvb in ("HM12", "FG09"):
        def worst(tau):
            g_ = Gas(tscale=tau)
            c = FINE.columns(solve_halo(7.49e9, 5.72, g_, stop=True, nr=500), g_.neutral("A", uvb)[1])[0]
            return max(abs(np.log(seen_at(FINE, c, 3.6, t, R) / v)) for t, R, v in KP)
        z = minimize_scalar(worst, bounds=(1.1, 1.4), method="bounded", options=dict(xatol=2e-3))
        tuned[uvb] = float(z.x)
        say("%s returns the authors' drawn curve with gas x %.3f (worst of the four then off by %.0f per cent)" % (
            uvb, z.x, 100 * (np.exp(z.fun) - 1)))
    J["K"]["tuned_factor"] = tuned
    RUNS = [("main", main_set, Obs(), 7), ("printed temperature", (1.0, "HM01"), Obs(), 7),
            ("HM12", (1.16, "HM12"), Obs(), 7), ("FG09", (1.16, "FG09"), Obs(), 7),
            ("MUTATE (VLA radii halved)", main_set, Obs(wins=WINS_HALF), 7),
            ("every second ring (1st VLA; FAST 1, 3, 5)", main_set, Obs(Q_ODD), 4),
            ("the other rings (2nd VLA; FAST 2, 4)", main_set, Obs(Q_EVEN), 3),
            ("(extra) rings share beam noise", main_set, Obs(Q_CORR), 7),
            ("(extra) HM12, gas factor set by K", (tuned["HM12"], "HM12"), Obs(), 7),
            ("(extra) FG09, gas factor set by K", (tuned["FG09"], "FG09"), Obs(), 7),
            ("(extra) FAST rings centred 20 arcsec off", main_set, Obs(wins=off_centre(WINS, 20.0)), 7),
            ("(extra) FAST rings centred 60 arcsec off", main_set, Obs(wins=off_centre(WINS, 60.0)), 7),
            ("(extra) no VLA rings", main_set, Obs(np.diag([0.0, 0, 1, 1, 1, 1, 1])), 5),
            ("(extra) no FAST rings", main_set, Obs(np.diag([1.0, 1, 0, 0, 0, 0, 0])), 2),
            ("(extra) MUTATE, first VLA ring only", main_set, Obs(KEEP1, WINS_HALF), 6),
            ("(extra) MUTATE, second VLA ring only", main_set, Obs(KEEP2, WINS_HALF), 6)]
    for tag, S, ob, nu in RUNS:
        S = Setup(*S) if isinstance(S, tuple) else S
        R = J["runs"][tag] = {}
        say("\n== %s   [%s]" % (tag, S.tag))
        a, b = S.fit_halo(ob, True), S.fit_halo(ob, False)
        for foot in A0:
            d = S.fit_law(foot, ob)
            p = chi2dist.sf(d["chi2"], nu)
            dA, dB = d["chi2"] - a["chi2"], d["chi2"] - b["chi2"]
            d.update(p=p, minus_haloA=dA, minus_haloB=dB, word1=word1(dA), word2=word2(p))
            R[foot] = d
            line("law, " + foot, d, p, "gas %.3g Msun, edge %.3g kpc (tables %.2f)" % (d["Mgas"], d["edge_kpc"], d["chi2_tables"]))
        for k, d, n in (("haloA", a, nu), ("haloB", b, nu - 1)):
            d["p"] = chi2dist.sf(d["chi2"], n)
            R[k] = d
            line(k, d, d["p"], "M200 %.3g  c %.3g (pull %+.2f)  data alone %.2f" % (d["M200"], d["c"], d["pull_c"], d["chi2_data"]))
        for foot in A0:
            d = R[foot]
            say("  %-9s law minus halo A %+.2f -> %s; law alone %s; law minus halo B %+.2f" % (
                foot, d["minus_haloA"], d["word1"], d["word2"], d["minus_haloB"]))
        if tag == "main":
            R["fixed_c"] = {}
            for c in (3.0, 5.72, 9.0, 13.0, 18.8):
                f = S.fit_halo(ob, False, fixc=c)
                R["fixed_c"][c] = f
                say("  halo at fixed c %-5.3g chi^2 %.2f, M200 %.3g, D %.3g, patch %.3g kpc" % (c, f["chi2"], f["M200"], f["D"], f["patch_kpc"]))
    say("[%.0f s]" % (time.time() - T0))

    # ---------------------------------------------------------- what could this data set tell at all?
    say("\n== (extra) Reach of the test: data without noise made from each picture, same errors")
    J["reach"] = {}
    R = J["runs"]["main"]
    worlds = [("law, " + f, R[f]) for f in A0] + [("halo c %.3g" % c, R["fixed_c"][c]) for c in (5.72, 9.0, 13.0, 18.8)]
    for tag, d in worlds:
        ob = Obs(val=np.array(d["rings"]), wid=d["width"], dst=d["D"])
        a = main_set.fit_halo(ob, True)
        x = {f: main_set.fit_law(f, ob)["chi2"] - a["chi2"] for f in A0}
        say("  world %-15s law minus halo A: canonical %+.2f, alt %+.2f   (halo A fits it with chi^2 %.2f, c %.3g)" % (
            tag, x["canonical"], x["alt"], a["chi2"], a["c"]))
        J["reach"][tag] = dict(x, haloA_chi2=a["chi2"], haloA_c=a["c"])
    m1, m2 = VAL[0], (VAL[0] + 3 * VAL[1]) / 4
    say("MUTATE in plain numbers: mean VLA column inside 26.3 arcsec is %.3g in the data and %.3g after halving the radii" % (m1, m2))
    J["mutate_mean_inside_26arcsec"] = dict(real=m1, mutated=m2)

    # ---------------------------------------------------------- words
    say("\n== Words")
    J["words"] = {}
    for foot in A0:
        m = J["runs"]["main"][foot]
        var = {t: J["runs"][t][foot]["word1"] for t in ("printed temperature", "HM12", "FG09")}   # no second reading given
        frag = any(v != m["word1"] for v in var.values())
        mv = J["runs"]["MUTATE (VLA radii halved)"][foot]["minus_haloA"] - m["minus_haloA"]
        J["words"][foot] = dict(first=m["word1"], fragile=frag, law_alone=m["word2"], variants=var, mutate_shift=mv)
        say("%s: %s%s; law alone %s | variants %s | MUTATE moves the difference by %+.2f -> %s" % (
            foot, m["word1"], ", FRAGILE" if frag else "", m["word2"], var, mv, "PASS" if mv >= 2 else "FAIL"))
    say("share of noise between rings in the extra run: VLA 1-2 %.2f; FAST neighbours %s" % (
        CORR[0, 1], " ".join("%.2f" % CORR[i, i + 1] for i in range(2, 6))))
    say("\nrun time %.0f s wall, %.0f s processor" % (time.time() - T0, time.process_time()))
    with open(os.path.join(HERE, "blind2.json"), "w") as f:
        json.dump(clean(J), f, indent=1)
    with open(os.path.join(HERE, "blind2.out"), "w") as f:
        f.write("\n".join(OUTLINES) + "\n")


if __name__ == "__main__":
    main()
