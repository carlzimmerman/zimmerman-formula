#!/usr/bin/env python3
"""NED4 core: a copy of NED3's ned3_core.py (sha256 d5154e42...) with three additions marked NED4, none of which
changes a result when unused: an explicit threshold grid (cand["lxc"]); the turnaround row TA (cand["ta"], folded
into H7/H9 for the label); the surface margins returned for no TA, TA and the 0.9 bracket (res["surf"]).

NED3's header: a copy of NED2's ned2_core.py (sha256 b4862f0d...) with two changes, both marked NED3:
(1) this header; (2) H8rc takes the minimum over several RC100 cases, each with its own line. Layouts are supplied
from outside, by replacing the settled-surface cases and the KiDS soft-region rows (ned3_run.py); that needs no change
here.

Original header: NED2 core: environments, the nine quantities, and the numeric gates (FROZEN_CRITERIA.md sections 3 and 4).

kappa = 1/2 FITTED; not theory closed. Adopts nothing. A search and a screen, not a construction.
The gate arithmetic is ported (replicated, not executed) from SLR2a's slr2a_k5.py / slr2a_k1.py and SLR2b's
slr2b_screen.py. Record inputs are read read-only: KD1's kd1.json, FLD1's run files, PD1's pd1.json, X14's json.
"""
import os
import sys
import json
import math
import itertools

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
sys.dont_write_bytecode = True
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "a0kit"))
import a0kit  # noqa: E402

np.seterr(all="ignore")
C, G, MPC, MSUN = a0kit.C, a0kit.G, a0kit.MPC, a0kit.MSUN
KPC, PC = MPC / 1e3, MPC / 1e6
GYR = 3.15576e16
AU = 1.495978707e11
MSPC3 = MSUN / PC ** 3                       # kg/m^3 per Msun/pc^3
LN10, LN2 = math.log(10.0), math.log(2.0)
FOOTS = ("canonical", "alt")
RECORD_A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}

PRIMS = ["Pi", "rb", "db", "ts", "No", "eps", "th", "Ac", "tH"]
STATE = {"Pi", "eps", "th", "Ac", "tH"}
DENS = {"rb", "db"}
FORMS = ["E", "P1", "PH", "FERMI", "STEP"]
SPP0 = {"E": 1.0, "P1": 2.0, "PH": 0.75, "FERMI": 0.0, "STEP": 0.0}
GATES = ["W1g", "H1", "H2", "H3", "H4", "H5", "H6", "H7lin", "H7/H9", "H8rc", "H10", "H12", "H13"]
TOL = 1e-9

# twins (FROZEN_CRITERIA section 6); set by the caller before Env is built
MUT = dict(ceil=1.0, fsoft_growth=1.0, swap_edges=False, pole_line=1e6)
# post hoc sensitivity knobs (AMENDMENT A2); the defaults are the frozen values
SENS = dict(no_exp=1.5, forest_lm=(10.0,))

KD1 = json.load(open(REPO / "closure_2026_11_06" / "KD1_unpinned_kq_dust" / "kd1.json"))
_E1 = {"canonical": 0.722, "alt": 0.725}      # SRH1 G1 edge (forest)
_E4 = {"canonical": 1.004, "alt": 1.050}      # SRH1 G4 edge (KiDS)
FSOFT = {"canonical": 1.00, "alt": 0.765}     # MK1 KiDS ceiling
MU_SPARC = {"canonical": 7.08, "alt": 5.62}
LSTAR_PC = {"canonical": 21.7, "alt": 22.9}
SATURN, QSG2_LO, G2RC, ZRC = 6.22e3, 5.6e3, 0.391, 2.29
H5_LINE, H6_LINE, H7_LINE, WEB_LINE = 0.928, 0.835, 0.5, 37.0
MASSES_STATIC = [1e9, 1e10, 1e11, 1e12]
KIDS_M, SPARC_M = [1e10, 1e11, 1e12], [1e9, 1e10, 1e11]
LOGXI = np.round(np.arange(-40.0, 20.0001, 0.1), 2)
NR, NE = 400, 200
KS = np.array([0.05, 1.0, 15.0])

# ---------------------------------------------------------------- CFG556 cosmology: only inside REF-LAYOUT
_h5 = 0.6736
_omb5, _omc5 = 0.02237, 0.1200
_Om5 = (_omb5 + _omc5) / _h5 ** 2
_FB5 = _omb5 / (_omb5 + _omc5)
_RHO_M5 = _Om5 * 2.77536627e11                 # (Msun/h)/(Mpc/h)^3 comoving
_RHOB05 = _omb5 * 2.77536627e11 / 1e18         # Msun/pc^3 physical, z 0
GKM = 4.30091e-9
VST = {"canonical": 265.8, "alt": 288.1}


def _mnfw(x):
    return np.log1p(x) - x / (1 + x)


def _Omz(z):
    return _Om5 * (1 + z) ** 3 / (_Om5 * (1 + z) ** 3 + 1 - _Om5)


def _dta(z):
    return 5.55 + (11.81 - 5.55) * (1 - _Omz(z)) / (1 - _Om5)


_HC = {}


def ref_halo(M, z):
    """FRZ1 / CFG556 halo (M in Msun/h), replicated from slr2b_screen.py. REF-LAYOUT."""
    key = (round(math.log10(M), 8), round(z, 6))
    if key in _HC:
        return _HC[key]
    c = 10.14 * (M / 2e12) ** -0.081 * (1 + z) ** -1.01
    r2 = (3 * M / (4 * math.pi * 200 * _RHO_M5)) ** (1 / 3)
    mc = _mnfw(c)
    d = _dta(z)
    xta = brentq(lambda x: _mnfw(c * x) / mc / x ** 3 - d / 200.0, 1.0, 80.0, xtol=1e-14)
    hb = dict(M=M, c=c, r200=r2, rs=r2 / c, mc=mc, rta=xta * r2, Mta=M * _mnfw(c * xta) / mc,
              res_ta=float(_mnfw(c * xta) / mc / xta ** 3 - d / 200.0))
    _HC[key] = hb
    return hb


# ---------------------------------------------------------------- the law (closed forms of the standing layout)
def law_g(M, r, a0):
    gN = G * M / r ** 2
    return 0.5 * (gN + np.sqrt(gN ** 2 + 4 * gN * a0))


def rho_ph(M, r, a0):
    rM = math.sqrt(G * M / a0)
    x = r / rM
    return M * x / (np.sqrt(0.25 + x ** 2) * 4 * math.pi * rM ** 3 * x ** 2)


def dphi_J(M, r, a0):
    """Int_r^{60 r_M} g dr (reading J: exterior clock falls freely beyond the cap); 0 beyond the cap."""
    rM = math.sqrt(G * M / a0)
    rc = 60 * rM
    r = np.atleast_1d(np.asarray(r, float))
    lo = min(float(r.min()), rc) * 0.999
    rf = np.geomspace(lo, rc, 8000)
    gf = law_g(M, rf, a0)
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (gf[1:] + gf[:-1]) * np.diff(rf))])
    return np.where(r < rc, np.interp(np.minimum(r, rc), rf, cum[-1] - cum), 0.0)


def _l10(x):
    with np.errstate(all="ignore"):
        return np.log10(np.asarray(x, float))


def _L(d):
    return {p: _l10(d[p]) for p in PRIMS}


# ---------------------------------------------------------------- forms
def lnS_form(form, lv):
    """ln S for v = 10**lv (lv = -inf means v = 0, +inf means the gate is shut)."""
    with np.errstate(all="ignore"):
        if form == "STEP":
            return np.where(lv < 0, 0.0, -np.inf)
        v = np.power(10.0, lv)
        if form == "E":
            return -v
        if form == "P1":
            return -np.log1p(v)
        if form == "PH":
            return -0.5 * np.log1p(v)
        if form == "FERMI":
            return LN2 - 2 * v - np.log1p(np.exp(-2 * v))
    raise ValueError(form)


def gate_comp(form, a, u):
    """Composite gate g(u) = S(u^a), u > 0: returns ln g, ln|g'|, ln|g''|, sign(g'') (ported log forms)."""
    u = np.asarray(u, float)
    with np.errstate(all="ignore"):
        lu = np.log(u)
        v = np.exp(a * lu)
        if form == "E":
            lS, l1, l2, s2 = -v, -v, -v, np.ones_like(v)
        elif form == "P1":
            lS, l1, l2, s2 = -np.log1p(v), -2 * np.log1p(v), LN2 - 3 * np.log1p(v), np.ones_like(v)
        elif form == "PH":
            lS, l1, l2, s2 = (-0.5 * np.log1p(v), math.log(0.5) - 1.5 * np.log1p(v),
                              math.log(0.75) - 2.5 * np.log1p(v), np.ones_like(v))
        elif form == "FERMI":
            q = np.log1p(np.exp(-2 * v))
            lS = LN2 - 2 * v - q
            l1 = math.log(4) - 2 * v - 2 * q
            l2 = LN2 + l1 + np.log(np.tanh(v))
            s2 = np.where(v > 0, 1.0, 0.0)
        else:
            raise ValueError(form)
        lg1 = l1 + math.log(a) + (a - 1) * lu
        lA = l2 + 2 * math.log(a) + (2 * a - 2) * lu
        if abs(a - 1) < 1e-12:
            return lS, lg1, lA, s2
        lB = l1 + math.log(a * abs(a - 1)) + (a - 2) * lu
        sB = -1.0 if a > 1 else 1.0
        m = np.maximum(lA, lB)
        inner = s2 * np.exp(lA - m) + sB * np.exp(lB - m)
        return lS, lg1, m + np.log(np.abs(inner)), np.sign(inner)


def healthy(logR, u, eps, lm, gpi, form, a):
    """CP02's principal test, pointwise (ported from slr2a_k5.py::healthy with the composite gate)."""
    lS, lSp, lSpp, sg = gate_comp(form, a, u)
    q = 1.0 + eps
    with np.errstate(all="ignore"):
        lDR = 2 * logR + lSpp
        noncoer = (sg > 0) & (lDR > 2 * lm)
        x = np.clip(2 * lm - lDR, -745, 0)
        L_lhs = 2 * np.log(q) + lS + lSpp + np.log1p(-np.exp(x) + 0.0)
        la = np.log1p(gpi) - logR
        lb = lSp + np.log(q - eps / 2)
        mx = np.maximum(la, lb)
        lab = mx + np.log1p(-np.exp(-np.abs(la - lb)))
        L_rhs = LN2 + 2 * lab
        ok_nc = L_lhs > L_rhs
    return (~noncoer) | ok_nc, noncoer, lDR


def edge_u(base):
    base = np.atleast_1d(np.asarray(base, float))
    p1 = base[:, None] * np.geomspace(1, 1e-12, NE)[None, :]
    st = base * 1e-12
    lo = np.minimum(st, 1e-10)
    t = np.linspace(0, 1, NE)[None, :]
    p2 = np.exp(np.log(st)[:, None] + (np.log(lo) - np.log(st))[:, None] * t)
    return np.concatenate([p1, p2], axis=1)


# ---------------------------------------------------------------- growth (SLR2b's equations, fixed-step RK4)
def rk4_growth(lFg, kfac, om, FB, x0, x1, N, soft_all=False):
    """lFg: (n, 2N+1) log10 F_g on the half-step grid (None = always stiff); kfac: k h in 1/Mpc, shape (nk,).
    Returns ln(delta_m) at every full step, shape (n, nk, N+1), and the step grid x."""
    FC = 1 - FB
    dx = (x1 - x0) / N
    xh = x0 + 0.5 * dx * np.arange(2 * N + 1)
    a = np.exp(xh)
    oma = om / a ** 3 / (om / a ** 3 + 1 - om)
    A = 2 - 1.5 * oma
    nk = len(kfac)
    n = 1 if lFg is None else lFg.shape[0]
    if soft_all:
        Sk = np.zeros((n, nk, 2 * N + 1))
    elif lFg is None:
        Sk = np.ones((n, nk, 2 * N + 1))
    else:
        lk = np.log10(kfac)[:, None] - xh[None, :] / LN10           # log10(k h (1+z)), (1+z) = e^-x
        Sk = 1.0 / (1.0 + np.power(10.0, 2 * (lk[None] - lFg[:, None, :])))
    ai = math.exp(x0)
    y = [np.full((n, nk), ai) for _ in range(4)]
    out = np.empty((n, nk, N + 1))
    out[:, :, 0] = np.log(FC * y[0] + FB * y[2])

    def rhs(yy, j):
        dc, dcp, db, dbp = yy
        return (dcp, -A[j] * dcp + 1.5 * oma[j] * (FC * Sk[:, :, j] * dc + FB * db),
                dbp, -A[j] * dbp + 1.5 * oma[j] * (FC * dc + FB * db))
    for i in range(N):
        j = 2 * i
        k1 = rhs(y, j)
        k2 = rhs([y[m] + 0.5 * dx * k1[m] for m in range(4)], j + 1)
        k3 = rhs([y[m] + 0.5 * dx * k2[m] for m in range(4)], j + 1)
        k4 = rhs([y[m] + dx * k3[m] for m in range(4)], j + 2)
        y = [y[m] + dx / 6 * (k1[m] + 2 * k2[m] + 2 * k3[m] + k4[m]) for m in range(4)]
        out[:, :, i + 1] = np.log(FC * y[0] + FB * y[2])
    return out, x0 + dx * np.arange(N + 1)


# ---------------------------------------------------------------- the environment of one footing
class Env:
    def __init__(self, f):
        self.f = f
        s, b1 = KD1["footings"][f]["setting"], KD1["footings"][f]["B1"]
        self.h, self.omb, self.omd = s["h"], s["omega_b"], s["omega_d"]
        self.Om = (self.omb + self.omd) / self.h ** 2
        self.FB = self.omb / (self.omb + self.omd)
        self.Or = b1["Omega_r"]
        self.OL = 1 - self.Om - self.Or
        self.I0, self.muB1a, self.muB1b = s["I0_Mpc-2"], b1["mu_B1a"], b1["mu_B1b"]
        self.zBBN = 1 / b1["a_BBN"] - 1
        self.a0 = a0kit.footings()[f]
        self.rhoDE = 4 * self.a0 ** 2 / (G * C ** 2)
        self.HDE = math.sqrt(8 * math.pi * G * self.rhoDE / 3)
        self.rhod0 = self.I0 / MPC ** 2 * C ** 2 / (8 * math.pi * G)
        self.rhob0 = self.omb * 2.77536627e11 * MSUN / MPC ** 3
        self.H0 = 100 * self.h * 1e3 / MPC
        self.E1, self.E4 = (_E4[f], _E1[f]) if MUT["swap_edges"] else (_E1[f], _E4[f])
        self.FSOFT = FSOFT[f]
        self.lstar = LSTAR_PC[f] * PC / MPC                      # Mpc
        self._fld()
        self._blocks()

    # ---- FLD1 (read-only), SRH1's interpolation as in slr2b_screen.py
    def _fld(self):
        fld = REPO / "fable52_push" / "FLD1_fold_reach" / "runs"
        self.fmass = [6.5, 7, 8, 9, 9.4, 10, 10.45, 10.7, 10.9, 11.2, 11.5, 12]
        self.ser = {M: np.array(json.load(open(fld / f"hubble_{self.f}_M{M:g}_zi10_N2400.json"))["series"])
                    for M in self.fmass}
        self.s30 = np.array(json.load(open(fld / f"hubble_{self.f}_M10.45_zi30_N2400.json"))["series"])
        self._c = {}
        S = self.s30
        o = np.argsort(S[:, 0])
        self._t30, self._rta30 = S[o, 0], np.maximum.accumulate(S[o, 3])
        oz = np.argsort(S[:, 1])
        self._z30, self._tz30, self._rf30 = S[oz, 1], S[oz, 0], S[oz, 2]
        self._rta20 = float(np.interp(20.0, self._z30, S[oz, 3]))
        self.t_full = float(np.interp(0.0, self._z30, self._tz30))

    @staticmethod
    def _at_z(S, z, col):
        o = np.argsort(S[:, 1])
        return float(np.interp(z, S[o, 1], S[o, col]))

    def _rmass(self, z, lM, col):
        key = (round(z, 6), col)
        if key not in self._c:
            self._c[key] = np.array([self._at_z(self.ser[M], z, col) for M in self.fmass])
        R, MS = self._c[key], self.fmass
        if lM < MS[0]:
            return float(R[0] * 10 ** ((lM - MS[0]) / 3))
        if lM > MS[-1]:
            return float(R[-1] * 10 ** ((lM - MS[-1]) / 3))
        if np.any(R <= 0):
            return float(np.interp(lM, MS, R))
        return float(10 ** np.interp(lM, MS, np.log10(R)))

    def rfold(self, z, lM):
        return self._rmass(z, lM, 2)

    def rta(self, z, lM):
        return self._rmass(z, lM, 3)

    def ts_ub(self, fgrid, z):
        """Upper bound (Gyr) on the time since turnaround at r = f R_fold(z): t(z) - first t with R_ta >= r,
        from the z_i 30 run of log M_b 10.45 (SLR2b A1; R_ta floored at its z 20 value)."""
        tz = float(np.interp(z, self._z30, self._tz30))
        r = np.asarray(fgrid, float) * float(np.interp(z, self._z30, self._rf30))
        rta_run = np.maximum(self._rta30, self._rta20)
        tinv = np.array([0.0 if x <= self._rta20 else
                         (np.inf if x > rta_run[-1] else float(self._t30[np.searchsorted(rta_run, x)])) for x in r])
        return np.clip(tz - tinv, 0.0, None)

    # ---- REF-LAYOUT: outer baryons of the reference layout (slr2b_screen.py: halo_for_Mb, rho_out, delta_b)
    def _xsh(self, z):
        if not hasattr(self, "_xt"):
            pd1 = json.load(open(REPO / "closure_2026_11_09" / "PD1_phantom_is_dust" / "pd1.json"))
            self._xt = {zk: float(np.median([r["share_over_Mb"] for r in pd1[self.f]["share_tables"][zk]]))
                        for zk in ("z0.0", "z1.0")}
        return self._xt["z0.0"] if z < 1 else self._xt["z1.0"]

    def ref_delta_b(self, z, lMb, r_kpc):
        """delta_b(r) of the reference layout's outer baryons and the mask r <= its turnaround radius."""
        key = ("inv", round(z, 6))
        lmg = np.linspace(8.0, 15.5, 1501)
        if key not in self._c:
            self._c[key] = np.array([math.log10((1 - _FB5) * ref_halo(10 ** lm, z)["Mta"] / self._xsh(z) / _h5)
                                     for lm in lmg])
        hb = ref_halo(10 ** float(np.interp(lMb, self._c[key], lmg)), z)
        Mb_h = 10 ** lMb * _h5
        rc = np.asarray(r_kpc, float) * 1e-3 * _h5 * (1 + z)
        x = rc / hb["rs"]
        rho = (_FB5 * hb["Mta"] - Mb_h) / hb["Mta"] * hb["M"] / hb["mc"] / (4 * math.pi * hb["rs"] ** 3) / (x * (1 + x) ** 2)
        return rho / (_FB5 * _RHO_M5), rc <= hb["rta"]

    # ---- FRW values
    def Ez(self, z):
        z = np.asarray(z, float)
        return np.sqrt(self.Om * (1 + z) ** 3 + self.Or * (1 + z) ** 4 + self.OL)

    def frw(self, z):
        z = np.atleast_1d(np.asarray(z, float))
        hz = self.H0 * self.Ez(z) / self.HDE
        zero = np.zeros_like(z)
        d = dict(Pi=zero, rb=self.rhob0 * (1 + z) ** 3 / self.rhoDE, db=np.ones_like(z), ts=zero, No=zero,
                 eps=self.I0 * (1 + z) ** 3 / (2 * self.muB1b ** 2), th=hz, Ac=zero, tH=hz)
        return dict(z=z, L=_L(d))

    def _state_at(self, M, r, z):
        """Closed forms of the standing layout at radius r (m) around mass M (kg), epoch z."""
        eps_bg = self.I0 * (1 + z) ** 3 / (2 * self.muB1b ** 2)
        return dict(Pi=rho_ph(M, r, self.a0) / self.rhoDE, eps=eps_bg + dphi_J(M, r, self.a0) / C ** 2,
                    Ac=law_g(M, r, self.a0) / self.a0, th=np.zeros_like(r),
                    tH=np.full_like(r, self.H0 * float(self.Ez(z)) / self.HDE))

    def _hist_at(self, lM, r_kpc, z):
        rf, rt = self.rfold(z, lM), self.rta(z, lM)
        no = np.where(r_kpc < rt, (rt / r_kpc) ** SENS["no_exp"] - 1.0, 0.0)
        ts = self.ts_ub(r_kpc / rf, z) * GYR * self.HDE
        return dict(ts=ts, No=no)

    def _blocks(self):
        B = {}
        # early FRW: 40 log redshifts 1090 .. z_BBN plus z 3400
        zp1 = np.unique(np.concatenate([np.geomspace(1091.0, 1 + self.zBBN, 40), [3401.0]]))
        B["early"] = self.frw(zp1 - 1)
        B["early"]["lline"] = np.log10(np.minimum(self.muB1b, self.muB1a * (zp1 / 3401.0) ** 1.5))
        B["early"]["i3400"] = int(np.argmin(np.abs(zp1 - 3401.0)))
        B["seed"] = self.frw([1000.0, 300.0, 100.0, 52.0, 36.0])
        B["web"] = self.frw(np.geomspace(31.0, 3.2, 24) - 1)
        B["pole"] = self.frw(np.geomspace(1.0, 3401.0, 60) - 1)
        self.gN = int(math.ceil(math.log(101.0) / 0.01))
        self.gx0 = -math.log(101.0)
        self.gdx = -self.gx0 / self.gN
        xh = self.gx0 + 0.5 * self.gdx * np.arange(2 * self.gN + 1)
        B["grow"] = self.frw(np.exp(-xh) - 1)
        B["grow"]["lkph15"] = np.log10(15.0 * self.h) - xh / LN10
        # static halos (SLR2a)
        self.static = []
        eps_bg = self.I0 / (2 * self.muB1b ** 2)
        tH0 = self.H0 * float(self.Ez(0.0)) / self.HDE
        for Mb in MASSES_STATIC:
            M = Mb * MSUN
            rM = math.sqrt(G * M / self.a0)
            rc = 60 * rM
            r = np.geomspace(1 * KPC, rc, NR)
            rho = rho_ph(M, r, self.a0)
            rf = np.geomspace(r[0], rc, 20 * NR)
            gf = law_g(M, rf, self.a0)
            cum = np.concatenate([[0.0], np.cumsum(0.5 * (gf[1:] + gf[:-1]) * np.diff(rf))])
            dJ = np.interp(r, rf, cum[-1] - cum)
            dI = G * M * (math.sqrt(3600.25) + 0.5) / rc + dJ
            rr0 = 4 * math.pi * G * rho / C ** 2 * MPC ** 2 / (self.I0 / 2)
            com = dict(Pi=rho / self.rhoDE, rb=np.full(NR, np.nan), db=np.full(NR, np.nan), ts=np.full(NR, np.nan),
                       No=np.full(NR, np.nan), th=np.zeros(NR), Ac=law_g(M, r, self.a0) / self.a0, tH=np.full(NR, tH0))
            self.static.append(dict(Mb=Mb, r=r, rc=rc, rM=rM, dJ=dJ, dI=dI, rr0=rr0,
                                    LJ=_L(dict(com, eps=eps_bg + dJ / C ** 2)),
                                    LI=_L(dict(com, eps=eps_bg + dI / C ** 2))))
        # KiDS soft region (SLR2b): z 0.3, log M_b 10.75 / 11.0, 30 kpc .. E4 R_fold; four gas brackets
        zk = 0.3
        beta, rcb = 0.43, 5.0
        norm = quad(lambda r: 4 * math.pi * r * r * (1 + (r / rcb) ** 2) ** (-1.5 * beta), 0, 200.0,
                    epsabs=0, epsrel=1e-12)[0]
        self.beta_norm = norm
        rbar = _RHOB05 * (1 + zk) ** 3
        parts = {p: [] for p in PRIMS}
        self.kids_edges = {}
        for lM in (10.75, 11.0):
            edge = self.E4 * self.rfold(zk, lM)
            self.kids_edges[lM] = edge
            rk = np.geomspace(30.0, edge, 40)
            st = self._state_at(10 ** lM * MSUN, rk * KPC, zk)
            hi = self._hist_at(lM, rk, zk)
            rb = [mst / norm * (1 + (rk / rcb) ** 2) ** (-1.5 * beta) / 1e9 for mst in (2.3e10, 1.0e11, 1.8e11)]
            rb.append(self.ref_delta_b(zk, lM, rk)[0] * rbar)                     # B2, REF-LAYOUT
            rb = np.array(rb)                                                    # Msun/pc^3, (4, 40)
            for p in STATE:
                parts[p].append(np.broadcast_to(st[p], (4, 40)))
            for p in ("ts", "No"):
                parts[p].append(np.broadcast_to(hi[p], (4, 40)))
            parts["rb"].append(rb * MSPC3 / self.rhoDE)
            parts["db"].append(rb / rbar)
        B["kids"] = dict(L=_L({p: np.concatenate(parts[p], axis=1) for p in PRIMS}))
        self.kids_rb_band = {n: (float(np.concatenate([q[i] for q in parts["rb"]]).min() * self.rhoDE / MSPC3),
                                 float(np.concatenate([q[i] for q in parts["rb"]]).max() * self.rhoDE / MSPC3))
                             for i, n in enumerate(("B1_low", "B1_central", "B1_high", "B2"))}
        # settled-surface grids
        self.surf = []
        cases = [("kids", 0.3, lM) for lM in (10.75, 10.9, 11.0)] + [("forest", z, lf) for z in (2.2, 2.5, 2.8) for lf in SENS["forest_lm"]] \
            + [("rc", ZRC, 10.45)]
        for kind, z, lM in cases:
            fg = np.unique(np.concatenate([np.geomspace(0.05, 3.0, 48), [self.E1, self.E4, G2RC]]))
            rk = fg * self.rfold(z, lM)
            st = self._state_at(10 ** lM * MSUN, rk * KPC, z)
            hi = self._hist_at(lM, rk, z)
            db, incap = self.ref_delta_b(z, lM, rk)
            d = dict(st, **hi, db=db, rb=db * _RHOB05 * (1 + z) ** 3 * MSPC3 / self.rhoDE)
            self.surf.append(dict(kind=kind, z=z, lM=lM, f=fg, incap=incap, L=_L(d)))
        # Solar System probe (SLR2a A2: galactic values at 8 kpc of a 5e10 halo; the Sun's field at Saturn in Ac)
        M5 = 5e10 * MSUN
        r8 = np.array([8 * KPC])
        st = self._state_at(M5, r8, 0.0)
        st["Ac"] = st["Ac"] + G * MSUN / (9.58 * AU) ** 2 / self.a0
        lM5 = math.log10(5e10)
        d = dict(st, rb=np.array([np.nan]), db=np.array([np.nan]), ts=np.array([self.t_full * GYR * self.HDE]),
                 No=np.array([(self.rta(0.0, lM5) / 8.0) ** 1.5 - 1.0]))
        B["ss"] = dict(L=_L(d))
        self.blk = B
        # growth reference (always stiff)
        ref, self.gxs = rk4_growth(None, KS * self.h, self.Om, self.FB, self.gx0, 0.0, self.gN)
        self.gref = ref[0]


def fine_surf(env):
    """AMENDMENT A2 (post hoc): the settled-surface cases on 3,000 log radii from 0.02 to 3 R_fold."""
    if not hasattr(env, "_surf_fine"):
        out = []
        for c in env.surf:
            z, lM = c["z"], c["lM"]
            fg = np.unique(np.concatenate([np.geomspace(0.02, 3.0, 3000), [env.E1, env.E4, G2RC]]))
            rk = fg * env.rfold(z, lM)
            st = env._state_at(10 ** lM * MSUN, rk * KPC, z)
            hi = env._hist_at(lM, rk, z)
            db, incap = env.ref_delta_b(z, lM, rk)
            d = dict(st, **hi, db=db, rb=db * _RHOB05 * (1 + z) ** 3 * MSPC3 / env.rhoDE)
            out.append(dict(kind=c["kind"], z=z, lM=lM, f=fg, incap=incap, L=_L(d)))
        env._surf_fine = out
    return env._surf_fine


def logx(L, key):
    out = 0.0
    with np.errstate(all="ignore"):
        for p, e in key.items():
            out = out + e * L[p]
    return np.asarray(out, float) if key else None


ASSIGN = sorted(set(itertools.permutations(["COLD", "COLD", "WEB", "WEB", "SOFT", "SOFT"])))
REAL_ASSIGN = ASSIGN.index(("COLD", "COLD", "WEB", "WEB", "SOFT", "SOFT"))   # blocks: early seed web forest kids rc


def _interp_out(env, lnD, z):
    """ln D at redshift z from the step grid (linear in x)."""
    x = -math.log(1 + z)
    t = (x - env.gx0) / env.gdx
    i = min(int(math.floor(t + 1e-12)), env.gN - 1)
    w = t - i
    return (1 - w) * lnD[..., i] + w * lnD[..., i + 1]


def growth_margins(env, lF):
    """lF: (n, 2N+1) log10 F on the growth grid. Returns margins (n, 3) for H5, H6, H7lin and the raw values."""
    lFg = np.maximum(lF, math.log10(env.FSOFT * MUT["fsoft_growth"]))
    n = lFg.shape[0]
    vals = np.ones((n, 3))
    need = ~((lFg - env.blk["grow"]["lkph15"][None, :]).min(axis=1) >= 2.0)
    if need.any():
        out, _ = rk4_growth(lFg[need], KS * env.h, env.Om, env.FB, env.gx0, 0.0, env.gN)
        r2 = lambda k, z: np.exp(2 * (_interp_out(env, out[:, k, :], z) - _interp_out(env, env.gref[k], z)))
        vals[need, 0] = np.mean([r2(0, z) for z in (0.5, 1.0, 2.0, 3.0)], axis=0)
        vals[need, 1] = r2(1, 0.0)
        vals[need, 2] = r2(2, 2.5)
    lines = np.array([H5_LINE, H6_LINE, H7_LINE])
    return np.log10(vals / lines[None, :]), vals


def w1a(env, lnS_list, mus, reading):
    """SLR2a's integrated ceilings on the static halos. Returns margin (n_mu, n_c) in dex of mu."""
    n_c = lnS_list[0].shape[0]
    base = {"kids": np.full(n_c, np.inf), "sparc": np.full(n_c, np.inf)}
    for st, lnS in zip(env.static, lnS_list):
        dP = st["dJ"] if reading == "J" else st["dI"]
        r = st["r"]
        w = dP * r ** 2
        dr = np.diff(r)
        cw = np.concatenate([[0.0], np.cumsum(0.5 * (w[1:] + w[:-1]) * dr)])
        Sw = np.exp(lnS) * w[None, :]
        cS = np.concatenate([np.zeros((n_c, 1)), np.cumsum(0.5 * (Sw[:, 1:] + Sw[:, :-1]) * dr[None, :], axis=1)], axis=1)
        for which, ms, lim in (("kids", KIDS_M, min(MPC, st["rc"])), ("sparc", SPARC_M, 30 * KPC)):
            if st["Mb"] in ms:
                sel = r <= lim * (1 + 1e-12)
                with np.errstate(all="ignore"):
                    lr = np.log10(cw[sel][1:])[None, :] - np.log10(cS[:, sel][:, 1:])
                base[which] = np.minimum(base[which], np.nanmin(lr, axis=1))
    out = np.empty((len(mus), n_c))
    for i, mu in enumerate(mus):
        out[i] = 0.5 * np.minimum(base["kids"] + 2 * math.log10(env.FSOFT * MUT["ceil"] / mu),
                                  base["sparc"] + 2 * math.log10(MU_SPARC[env.f] * MUT["ceil"] / mu))
    return out


def h12_halo(env, form, a, mu, reading, xi, sel=None):
    """CP02's principal test over the four static halos and their edge shells, for a pure-Pi key g(u) = S(u^a).
    Returns (healthy flag per xi, log10 of the stiffness multiplier that would make every point coercive)."""
    if sel is not None:
        xi = xi[sel]
    lm = math.log(mu * env.lstar)
    eps_bg = env.I0 / (2 * mu ** 2)
    H = np.ones(len(xi), bool)
    lFneed = np.full(len(xi), -np.inf)
    lxi = np.log(xi)[:, None]
    for st in env.static:
        dP = st["dJ"] if reading == "J" else st["dI"]
        eps_r = eps_bg + dP / C ** 2
        rr0 = st["rr0"]
        u = rr0[None, :] / xi[:, None]
        logR = np.log(1.0 + 2 * mu ** 2 * (dP / C ** 2) / env.I0)[None, :] - lxi
        gpi = env.lstar ** 2 * env.I0 * rr0 / 4
        good_i, nc_i, lDR_i = healthy(logR, u, eps_r[None, :], lm, gpi[None, :], form, a)
        ue = edge_u(rr0[-1] / xi)
        logRe = np.full_like(ue, math.log(1.0 + 2 * mu ** 2 * (dP[-1] / C ** 2) / env.I0)) - lxi
        gpie = env.lstar ** 2 * env.I0 * (ue * xi[:, None]) / 4
        good_e, nc_e, lDR_e = healthy(logRe, ue, eps_r[-1], lm, gpie, form, a)
        H &= good_i.all(axis=1) & good_e.all(axis=1)
        lF = np.maximum(np.where(nc_i, lDR_i, -np.inf).max(axis=1), np.where(nc_e, lDR_e, -np.inf).max(axis=1)) - 2 * lm
        lFneed = np.maximum(lFneed, lF)
    return H, lFneed / LN10


def _ranges(mask, grid):
    out, i, n = [], 0, len(mask)
    while i < n:
        if mask[i]:
            j = i
            while j + 1 < n and mask[j + 1]:
                j += 1
            out.append([round(float(grid[i]), 3), round(float(grid[j]), 3)])
            i = j + 1
        else:
            i += 1
    return out


def grade(env, cand, full=False, want_null=True):
    """Grade one candidate on one footing. cand: key {quantity: power}, form, optional mu_list / special / table."""
    key, form, special = cand["key"], cand["form"], cand.get("special")
    prims = set(key)
    state_only = prims <= STATE and special not in ("ORACLE", "RANDOM")
    has_dens, has_ts = bool(prims & DENS), "ts" in prims
    piw = key.get("Pi", 0.0)
    pure_pi = prims == {"Pi"} and piw > 0
    smooth = form in ("E", "P1", "PH", "FERMI")
    mus = np.array(cand.get("mu_list") or [env.muB1b, 10 * env.muB1b], float)
    lmu = np.log10(mus)
    n_mu, n_br = len(mus), (4 if has_dens else 1)
    B = env.blk
    rng = np.random.default_rng(cand.get("seed", 0)) if special == "RANDOM" else None

    def lx(L, shape):
        if special == "RANDOM":
            return rng.uniform(-10, 10, size=shape)
        v = logx(L, key)
        return np.zeros(shape) if v is None else np.broadcast_to(v, shape).copy() if v.shape != shape else v

    LX = {n: lx(B[n]["L"], B[n]["z"].shape) for n in ("early", "seed", "grow", "web")}
    LX["ss"] = lx(B["ss"]["L"], (1,))
    vk = lx(B["kids"]["L"], (4, 80))
    LXk = vk if has_dens or special == "RANDOM" else vk[:1]
    if special == "RANDOM":
        LXk = vk[:n_br]
    surf_cases = fine_surf(env) if cand.get("fine") else env.surf          # A2 option; default as frozen
    LXs = [lx(c["L"], c["f"].shape) for c in surf_cases]
    LXJ = LXI = None
    if state_only:
        LXJ = [lx(st["LJ"], (NR,)) for st in env.static]
        LXI = [lx(st["LI"], (NR,)) for st in env.static]
    res = dict(label=None, first_fail=None, margin=None, depth=None, notg=[], flags=[], best=None, window=None)
    # a key that is 0/0 somewhere it is read has no value there (AMENDMENT A1)
    used = [("FRW", LX["early"]), ("FRW", LX["seed"]), ("FRW", LX["grow"]), ("the Solar System probe", LX["ss"])]
    used += [("the static halo", a) for a in (LXJ or [])] if state_only else \
        [("the KiDS soft region", LXk)] + [("the settled-surface grid", a) for a in LXs]
    if has_dens:
        used = [u_ for u_ in used if u_[0] != "the Solar System probe"]
    for nm, arr in used:
        if np.isnan(arr).any():
            res.update(label=f"ILL-DEFINED (0/0 on {nm})", first_fail="ILL", depth=-1, margin=float("nan"))
            res["null"] = np.zeros(len(ASSIGN), bool)
            res["nconfig"] = 0
            return res
    # threshold grid
    if cand.get("lxc") is not None:                                         # NED4: explicit threshold grid
        lXc = np.asarray(cand["lxc"], float)
    elif special in ("ORACLE",) or not key or form in ("ONE", "ZERO"):
        lXc = np.array([0.0])
    elif pure_pi and special is None:
        lXc = piw * (LOGXI + math.log10(env.rhod0 / env.rhoDE))
    else:
        allv = np.concatenate([a.ravel() for _, a in used] + [LXk.ravel()] + [a.ravel() for a in LXs])
        fin = allv[np.isfinite(allv)]
        if fin.size == 0:
            lXc = np.array([0.0])
        else:
            lo, hi = float(fin.min()) - 30.0, float(fin.max()) + 3.0
            step = 0.1 * max(1, int(math.ceil((hi - lo) / 0.1 / 1500.0)))
            lXc = np.arange(lo, hi + 0.5 * step, step)
    n_c = len(lXc)
    res["nconfig"] = n_mu * n_br * n_c

    def bl(name, a, case=None):
        """ln S on a block: shape a.shape[:-1] + (n_c, P)."""
        shape = a.shape[:-1] + (n_c, a.shape[-1])
        if form == "ONE":
            return np.zeros(shape)
        if form == "ZERO":
            return np.full(shape, -np.inf)
        if special == "ORACLE":
            if name in ("early", "seed", "grow", "web", "pole"):
                return np.zeros(shape)
            if name == "surf":
                return np.broadcast_to(np.where(case["f"] <= 1.5 / (1 + case["z"]), -np.inf, 0.0), shape).copy()
            return np.full(shape, -np.inf)
        return lnS_form(form, a[..., None, :] - lXc[:, None])

    def lF_of(lnS):                                     # (..., n_c, P) -> (n_mu, ..., n_c, P)
        return lmu.reshape((n_mu,) + (1,) * lnS.ndim) + 0.5 * lnS[None] / LN10

    full3 = (n_mu, n_br, n_c)
    M = {}
    # ---- W1g
    lFk = lF_of(bl("kids", LXk))                          # (n_mu, n_br, n_c, 80)
    if state_only:
        lnSJ = [bl("static", a) for a in LXJ]
        M["W1g"] = w1a(env, lnSJ, mus, "J")[:, None, :]
    else:
        M["W1g"] = math.log10(env.FSOFT * MUT["ceil"]) - lFk.max(axis=-1)
    for Lx, ceil_ in cand.get("extra_soft", []):                            # A2 option: extra soft probes
        ax = lx(Lx, Lx["Pi"].shape)
        mx_ = (math.log10(ceil_) - lF_of(bl("ss", ax))).min(axis=-1)[:, None, :]
        M["W1g"] = np.minimum(np.broadcast_to(M["W1g"], full3), mx_)
    if cand.get("t02") is not None:                                          # A2 option: SV5's T0.2 on the mean background
        Lz, zg = cand["t02"]
        lFz = np.maximum(lF_of(bl("web", lx(Lz, zg.shape))), math.log10(env.FSOFT))
        zA = np.where(lFz < math.log10(2 * math.pi / 1.0), zg, -1.0).max(axis=-1)
        zB = np.where(lFz < math.log10(2 * math.pi / 3.0), zg, -1.0).max(axis=-1)
        mt_ = np.where((zA <= 0.75) & (zB <= 0.25), 1.0, -1.0)[:, None, :]
        M["W1g"] = np.minimum(np.broadcast_to(M["W1g"], full3), mt_)
    # ---- early rows
    lFe = lF_of(bl("early", LX["early"]))                 # (n_mu, n_c, P)
    d = lFe - B["early"]["lline"][None, None, :]
    M["H1"], M["H2"], M["H3"] = d[:, None, :, 0], d[:, None, :, 1:-1].min(axis=-1), d[:, None, :, -1]
    lFs = lF_of(bl("seed", LX["seed"]))
    M["H13"] = lFs[:, None, :, :2].min(axis=-1) - math.log10(QSG2_LO)
    M["H4"] = lFs[:, None, :, 2:].min(axis=-1) - math.log10(QSG2_LO)
    # ---- settled surface
    surf_lF = [lF_of(bl("surf", a, c)) for a, c in zip(LXs, surf_cases)]    # (n_mu, n_c, P) each
    if not state_only:
        fset = {}
        for c, lFc in zip(surf_cases, surf_lF):
            soft = lFc <= math.log10(env.FSOFT) + TOL
            if has_dens:
                soft = soft & c["incap"][None, None, :]
            val_ = np.where(soft, c["f"][None, None, :], 0.0).max(axis=-1)
            if c["kind"] == "rc":                                           # NED3: each RC100 case carries its own line
                val_ = val_ * (G2RC / c.get("line", G2RC))
            fset.setdefault(c["kind"], []).append(val_)
            if c["kind"] == "kids" and "rta_f" in c:                        # NED4: R_ta / R_set at each lens mass
                with np.errstate(all="ignore"):
                    fset.setdefault("ta", []).append(np.log10(c["rta_f"] / val_))
        fK, fF, fR = np.min(fset["kids"], axis=0), np.max(fset["forest"], axis=0), np.min(fset["rc"], axis=0)   # NED3
        with np.errstate(all="ignore"):
            if has_ts:
                M["H7/H9"] = np.log10(fK / env.E4)[:, None, :]
            else:
                M["H7/H9"] = np.log10(np.minimum(fK / env.E4, env.E1 / fF))[:, None, :]
            M["H8rc"] = np.log10(fR / G2RC)[:, None, :]
            # NED4: surface margins without TA, with TA (R_set <= R_ta) and with the 0.9 bracket
            if "ta" in fset:
                ta0 = np.min(fset["ta"], axis=0)[:, None, :]
                res["_surf_parts"] = {"none": np.minimum(M["H7/H9"], M["H8rc"]),
                                      "1.0": np.minimum(np.minimum(M["H7/H9"], M["H8rc"]), ta0),
                                      "0.9": np.minimum(np.minimum(M["H7/H9"], M["H8rc"]), ta0 + math.log10(0.9))}
                if cand.get("ta") is not None:
                    M["H7/H9"] = np.minimum(M["H7/H9"], ta0 + math.log10(cand["ta"]))
            else:
                res["_surf_parts"] = {"none": np.minimum(M["H7/H9"], M["H8rc"])}
        if has_ts:
            res["flags"].append("H7/H9, H8rc NOT DECIDED (the surface is an upper bound)")
    else:
        res["notg"] += ["H7/H9", "H8rc"]
    # ---- H10
    if has_dens:
        res["notg"].append("H10")
    else:
        M["H10"] = (math.log10(SATURN) - lF_of(bl("ss", LX["ss"])))[:, None, :, 0]
    # ---- H12, FRW part
    pole = np.full((n_mu, 1, n_c), np.inf)
    if abs(piw - 0.5) < 1e-12 and form not in ("ONE", "ZERO") and special is None:
        pole[:] = -99.0
    elif abs(piw - 1.0) < 1e-12 and SPP0.get(form, 0.0) > 0 and special is None:
        rest = {p: e for p, e in key.items() if p != "Pi"}
        lR = logx(B["pole"]["L"], rest)
        lR = np.zeros(60) if lR is None else lR
        zp1 = 1 + B["pole"]["z"]
        with np.errstate(all="ignore"):
            lk = (lmu[:, None, None] + 0.5 * math.log10(2 / SPP0[form]) + lXc[None, :, None]
                  + math.log10(env.rhoDE / env.rhod0) - lR[None, None, :] - 3 * np.log10(zp1)[None, None, :])
        pole = (np.nanmin(lk, axis=-1) - math.log10(MUT["pole_line"]))[:, None, :]
    M["H12"] = pole
    halo_part = pure_pi and smooth and piw >= 1 and special is None
    if not halo_part:
        res["notg"].append("H12 static halo")
    # ---- walk the gates in order (twice: as frozen, and with the REF-LAYOUT rows switched off, AMENDMENT A1 item 7)
    lazy = {}
    per_gate = {}

    def need(g, alive):
        if g in ("H5", "H6", "H7lin") and "grow" not in lazy:
            lazy["grow"] = True
            lFg_all = lF_of(bl("grow", LX["grow"]))                      # (n_mu, n_c, 2N+1)
            use = np.ones((n_mu, n_c), bool) if full else alive.any(axis=1)
            mg = np.full((n_mu, n_c, 3), np.inf)
            gv = np.full((n_mu, n_c, 3), np.nan)
            if use.any():
                mg[use], gv[use] = growth_margins(env, lFg_all[use])
            for k_, nm in enumerate(("H5", "H6", "H7lin")):
                M[nm] = mg[:, None, :, k_]
            res["growth_vals"] = gv
        if g == "H12" and halo_part and "halo" not in lazy:
            lazy["halo"] = True
            hm = np.full((n_mu, n_c), np.inf)
            xi = 10.0 ** LOGXI
            for i, mu in enumerate(mus):
                sel = np.ones(n_c, bool) if full else alive[i].any(axis=0)
                if sel.any():
                    Hh, nd = h12_halo(env, form, piw, mu, "J", xi, sel)
                    hm[i, sel] = np.where(Hh, 1.0, -np.maximum(nd, 1e-3))
            res["h12_parts"] = dict(pole_best=float(np.max(pole)), halo_any=bool((hm > 0).any()))
            M["H12"] = np.minimum(M["H12"], hm[:, None, :])

    def walk(skip, alive, record):
        out = dict(first_fail=None, depth=len(GATES), margin=None, best=None)
        for gi, g in enumerate(GATES):
            if g in skip:
                continue
            need(g, alive)
            m = M.get(g)
            if m is None:
                continue
            m = np.broadcast_to(m, full3)
            ok = m >= -TOL
            if record:
                per_gate[g] = dict(any_pass=bool(ok.any()), best=float(np.max(np.where(np.isnan(m), -np.inf, m))))
            new = alive & ok
            if not new.any():
                if out["first_fail"] is None:
                    mm = np.where(alive, m, -np.inf)
                    idx = np.unravel_index(int(np.argmax(mm)), full3)
                    out.update(first_fail=g, depth=gi, margin=float(mm[idx]),
                               best=dict(mu_fac=float(mus[idx[0]] / env.muB1b), bracket=int(idx[1]),
                                         log10_Xc=float(lXc[idx[2]])))
                    if not full:
                        break
                continue
            if out["first_fail"] is None:
                alive = new
        out["alive"] = alive
        return out

    start = np.ones(full3, bool)
    if cand.get("br_only") is not None and has_dens:                        # A2 option: one gas bracket only
        start[:, [b_ for b_ in range(n_br) if b_ != cand["br_only"]], :] = False
    w0 = walk((), start, True)
    if state_only or special is not None:
        res["noref"] = None                                # identical by construction (no REF-LAYOUT row is read)
    else:
        a0_ = np.ones(full3, bool)
        if has_dens:
            a0_[:, 3, :] = False
        w1 = walk(("H7/H9", "H8rc"), a0_, False)
        res["noref"] = dict(first_fail=w1["first_fail"], depth=w1["depth"], margin=w1["margin"])
    alive = w0["alive"]
    res.update(first_fail=w0["first_fail"], depth=w0["depth"], margin=w0["margin"], best=w0["best"])
    if "_surf_parts" in res:                                                # NED4
        wns = walk(("H7/H9", "H8rc"), start.copy(), False)
        surf = {}
        for nm_, arr_ in res.pop("_surf_parts").items():
            if wns["first_fail"] is not None:
                surf[nm_] = dict(margin=None, other_row=wns["first_fail"])
            else:
                mm_ = np.where(wns["alive"], np.broadcast_to(arr_, full3), -np.inf)
                ix_ = np.unravel_index(int(np.argmax(mm_)), full3)
                surf[nm_] = dict(margin=float(mm_[ix_]), lXc=float(lXc[ix_[2]]), mu_fac=float(mus[ix_[0]] / env.muB1b))
        res["surf"] = surf
    res["per_gate"] = per_gate
    if res["first_fail"] is None:
        res["depth"] = len(GATES)
        mins = np.full(full3, np.inf)
        for g in GATES:
            if g in M:
                mins = np.minimum(mins, np.broadcast_to(M[g], full3))
        mm = np.where(alive, mins, -np.inf)
        idx = np.unravel_index(int(np.argmax(mm)), full3)
        res["margin"] = float(mm[idx])
        res["best"] = dict(mu_fac=float(mus[idx[0]] / env.muB1b), bracket=int(idx[1]), log10_Xc=float(lXc[idx[2]]))
        a_c = alive[0].any(axis=0) if alive[0].any() else alive.any(axis=(0, 1))
        grid = LOGXI if (pure_pi and special is None) else lXc
        res["window"] = dict(unit="log10 xi (cosmic cold density today)" if (pure_pi and special is None) else "log10 X_c",
                             mu_fac=1.0 if alive[0].any() else 10.0, ranges=_ranges(a_c, grid))
        part = []
        if state_only:
            part.append("H7/H9, H8rc NOT GATED")
        if has_ts:
            part.append("H7/H9, H8rc NOT DECIDED")
        if state_only:                                   # FRAGILE: no threshold passes with the clock held to infinity
            okI = np.ones(full3, bool)
            for g in GATES:
                if g in M and g not in ("W1g", "H12"):
                    okI &= np.broadcast_to(M[g], full3) >= -TOL
            okI &= np.broadcast_to(pole, full3) >= -TOL
            okI &= (w1a(env, [bl("static", a) for a in LXI], mus, "I")[:, None, :] >= -TOL)
            if halo_part and okI.any():
                xi = 10.0 ** LOGXI
                for i, mu in enumerate(mus):
                    sel = okI[i].any(axis=0)
                    if sel.any():
                        Hh, _ = h12_halo(env, form, piw, mu, "I", xi, sel)
                        okI[i][:, sel] &= Hh[None, :]
            if not okI.any():
                res["flags"].append("FRAGILE (no threshold passes with the clock held to infinity)")
        res["label"] = ("PARTIAL (W1 ONLY; " + "; ".join(part) + ")") if part else "SURVIVOR PENDING AUDIT"
    else:
        res["label"] = f"FAILS AT {res['first_fail']}"
    # ---- shuffled-gate null: six regime blocks, three requirement types, all 90 assignments
    if want_null:
        blocks = []
        blocks.append((lFe.min(-1)[:, None, :], lFe.max(-1)[:, None, :]))
        blocks.append((lFs.min(-1)[:, None, :], lFs.max(-1)[:, None, :]))
        lFw = lF_of(bl("web", LX["web"]))
        blocks.append((lFw.min(-1)[:, None, :], lFw.max(-1)[:, None, :]))
        fo = [lFc[:, :, c["f"] > env.E1 * (1 + 1e-12)] for c, lFc in zip(surf_cases, surf_lF) if c["kind"] == "forest"]
        fo = np.concatenate(fo, axis=-1)
        blocks.append((fo.min(-1)[:, None, :], fo.max(-1)[:, None, :]))
        blocks.append((lFk.min(-1), lFk.max(-1)))
        crc = [(c, lFc) for c, lFc in zip(surf_cases, surf_lF) if c["kind"] == "rc"][0]
        prc = crc[1][:, :, int(np.argmin(np.abs(crc[0]["f"] - G2RC)))]
        blocks.append((prc[:, None, :], prc[:, None, :]))
        okt = {"COLD": [np.broadcast_to(lo >= math.log10(QSG2_LO) - TOL, full3) for lo, hi in blocks],
               "WEB": [np.broadcast_to(lo >= math.log10(WEB_LINE) - TOL, full3) for lo, hi in blocks],
               "SOFT": [np.broadcast_to(hi <= math.log10(env.FSOFT) + TOL, full3) for lo, hi in blocks]}
        nul = np.zeros(len(ASSIGN), bool)
        for ia, asg in enumerate(ASSIGN):
            acc = okt[asg[0]][0]
            for b_ in range(1, 6):
                acc = acc & okt[asg[b_]][b_]
                if not acc.any():
                    break
            nul[ia] = bool(acc.any())
        res["null"] = nul
    return res
