#!/usr/bin/env python3
"""SHK1 core: equations of state and one conservative finite-volume scheme (MUSCL-minmod, HLL, SSP-RK2) for
  d_t Pi + div(Pi v) = 0,  d_t v + v.grad v = -grad h,  h = F'(Pi)
under closure A (conserved Pi, Pi v) or closure B (conserved Pi, covariant w = grad phase; d_t w + grad B = 0,
B = |v|^2/2 + h). Geometries: 'planar' (1-D), 'sph' (1-D spherical = 2-D with one theta cell and no theta sweep),
'axi' (2-D axisymmetric r, theta). Criteria: FROZEN_CRITERIA.md (3e06b62bc3).
SHR1 COPY (of SHK1 blob 3b60cf6b): adds EOS 'zero' and closure B's central flux inside theta_flux 'anti'; nothing else. Written for this lane; no code of
MS3 / MSC1 / BL2D1-3 imported or run. kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import json, os
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = os.environ.get("SHR_MUT", "")   # SHR1 known-answer mutation twins only: eos | eosx | geom | geom2d | cons
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
FORM = json.load(open(os.path.join(ROOT, "action_search_2026_11_05", "AC21_smooth_3d", "iter_6_fast_decay",
                                   "form.json")))

# ---------------------------------------------------------------- the blend f'', f', f (exact polynomial pieces)
_q, _t = sp.Symbol("q"), sp.Symbol("t")
BLEND = []   # (lo, hi, coeffs of f'' in t=q-lo, coeffs of f', coeffs of f), f'(0) = f(0) = 0
_c1, _c0 = sp.Integer(0), sp.Integer(0)
for lo, hi, e in FORM["pieces"]:
    lo_, hi_ = sp.Rational(lo), sp.Rational(hi)
    ex = sp.expand(sp.sympify(e, locals={"q": _q}).subs(_q, _t + lo_))
    f1 = sp.integrate(ex, (_t, 0, _t)) + _c1
    f0 = sp.integrate(f1, (_t, 0, _t)) + _c0
    BLEND.append((float(lo_), float(hi_), [float(c) for c in sp.Poly(ex, _t).all_coeffs()],
                  [float(c) for c in sp.Poly(f1, _t).all_coeffs()], [float(c) for c in sp.Poly(f0, _t).all_coeffs()]))
    _c1, _c0 = f1.subs(_t, hi_ - lo_), f0.subs(_t, hi_ - lo_)
F1_ONE, F0_ONE = float(_c1), float(_c0)
assert abs(F1_ONE - 1.0) < 1e-12, F1_ONE      # f'(1) = 1 (as in bl3.py)


def blend_exact(Q, which):
    """which 0: f'', 1: f', 2: f (exact pieces; q >= 1: f'' = 1, f' = q, f = q^2/2 + f(1) - 1/2)."""
    Q = np.asarray(Q, float)
    out = np.empty_like(Q)
    hi = Q >= 1.0
    out[hi] = (1.0, Q[hi], 0.5 * Q[hi] ** 2 + F0_ONE - 0.5)[which] if which else 1.0
    for lo, hi_, c2, c1, c0 in BLEND:
        m = (Q >= lo) & (Q < hi_) if lo > 0 else (Q < hi_)
        if np.any(m):
            out[m] = np.polyval((c2, c1, c0)[which], np.maximum(Q[m], 0.0) - lo)
    return out


# fast tables on q in [0, 1] (linear interpolation; error <= max|f'''| dq^2 / 8 ~ 1e-10)
NQ = 1_000_000
_QT = np.linspace(0.0, 1.0, NQ + 1)
_TAB = np.stack([blend_exact(_QT, 0), blend_exact(_QT, 1), blend_exact(_QT, 2)])


def blend_tab(Q):
    Q = np.maximum(np.asarray(Q, float), 0.0)
    x = np.minimum(Q, 1.0) * NQ
    k = np.minimum(x.astype(np.int64), NQ - 1)
    w = x - k
    T = _TAB[:, k] * (1 - w) + _TAB[:, k + 1] * w
    hi = Q >= 1.0
    if np.any(hi):
        T[0, hi] = 1.0; T[1, hi] = Q[hi]; T[2, hi] = 0.5 * Q[hi] ** 2 + F0_ONE - 0.5
    return T


class EOS:
    """kind: 'form' (F = b^2 f(Pi/b)), 'm6' (h = Pi^5), 'gamma14' (p = Pi^1.4), 'twin' (form with h - 0.5 Pi),
    'burgers' (h = Pi^2). Methods return h, F, p, c2 (c2 = Pi h', may be < 0 only for 'twin')."""

    def __init__(self, kind, b=0.0, exact=False):
        self.kind, self.b, self.exact = kind, b, exact
        self.peaks = []
        if kind == "form":
            q = np.linspace(1e-4, 1.0, 200001)
            c2 = q * blend_exact(q, 0)
            i = np.where((c2[1:-1] > c2[:-2]) & (c2[1:-1] >= c2[2:]))[0] + 1
            self.peaks = [float(q[j] * b) for j in i]        # local maxima of c in Pi
            self.vall = [float(q[j] * b) for j in np.where((c2[1:-1] < c2[:-2]) & (c2[1:-1] <= c2[2:]))[0] + 1]

    def all(self, P):
        P = np.maximum(np.asarray(P, float), 0.0)
        k, b = self.kind, self.b
        if k in ("form", "twin", "twin2"):
            T = np.stack([blend_exact(P / b, i) for i in range(3)]) if self.exact else blend_tab(P / b)
            h = b * T[1]; F = b * b * T[2]; c2 = P * T[0]
            if k == "twin":
                h = h - 0.5 * P; F = F - 0.25 * P * P; c2 = c2 - 0.5 * P
            if k == "twin2":   # DEPARTURES D3 (information twin)
                h = h - 2.0 * P; F = F - P * P; c2 = c2 - 2.0 * P
        elif k == "m6":
            h = P ** 5; F = P ** 6 / 6.0; c2 = 5.0 * P ** 5
        elif k == "gamma14":
            h = 3.5 * P ** 0.4; F = 2.5 * P ** 1.4; c2 = 1.4 * P ** 0.4
        elif k == "burgers":
            h = P ** 2; F = P ** 3 / 3.0; c2 = 2.0 * P ** 2
        elif k == "zero":   # SHR1: pressureless; closure B's v equation is then inviscid Burgers (known answer KA-S1)
            h = 0.0 * P; F = 0.0 * P; c2 = 0.0 * P
        else:
            raise ValueError(k)
        if MUT == "eosx" or (MUT == "eos" and not self.exact):
            h, F, c2 = 1.02 * h, 1.02 * F, 1.02 * c2
        return h, F, P * h - F, c2

    def h(self, P): return self.all(P)[0]
    def p(self, P): return self.all(P)[2]

    def c(self, P):
        return np.sqrt(np.abs(self.all(P)[3]))

    def cmax(self, P1, P2):
        """largest |c| over Pi in [min, max] (exact for monotone pieces via the local maxima; twin: 9 samples)."""
        lo, hi = np.minimum(P1, P2), np.maximum(P1, P2)
        if self.kind in ("twin", "twin2"):
            return np.max(np.stack([self.c(lo + (hi - lo) * s) for s in np.linspace(0, 1, 9)]), axis=0)
        cm = np.maximum(self.c(lo), self.c(hi))
        for pk in self.peaks:
            m = (lo < pk) & (hi > pk)
            if np.any(m):
                cm = np.where(m, np.maximum(cm, float(self.c(np.array([pk]))[0])), cm)
        return cm

    def gnl(self, P):
        """1 + dln c / dln Pi (exact pieces)."""
        P = np.asarray(P, float)
        if self.kind == "form":
            Q = P / self.b; f2 = blend_exact(Q, 0)
            d = (blend_exact(Q * (1 + 1e-6), 0) - blend_exact(Q * (1 - 1e-6), 0)) / (2e-6 * Q)
            return 1.5 + 0.5 * Q * d / f2
        return {"m6": 3.5, "gamma14": 1.2, "burgers": 2.0}[self.kind] + 0 * P


# ---------------------------------------------------------------- data (BL3 / BL2D1)
Pi0f = lambda a: np.where(a > 1.0, np.tanh(2.5 * (a - 1)) + 0.1 * np.sin(2 * (a - 1)), 0.0)
v0f = lambda a: 0.1 * np.cos(1.3 * (a - 1)) + 0.05


def Pl(l, x):
    return {0: np.ones_like(x), 1: x, 2: 0.5 * (3 * x * x - 1)}[l]


def dPl_dth(l, th):
    return {0: 0 * th, 1: -np.sin(th), 2: -3 * np.cos(th) * np.sin(th)}[l]


def minmod(a, b):
    return np.where(a * b > 0, np.where(np.abs(a) < np.abs(b), a, b), 0.0)


DRY = 1e-9


class Solver:
    """State on (Nr, Nth). geom 'planar' | 'sph' | 'axi'. closure 'A' | 'B'.
    bc_r: 'copy' | 'periodic' | callable(t, r_ghost_lo, r_ghost_hi) -> ((Pi, v) lo, (Pi, v) hi).
    theta_flux: 'hll' | 'central' (twin)."""

    def __init__(self, eos, closure, geom, r_faces, nth=1, bc_r="copy", theta_flux="hll", cfl=0.4):
        self.E, self.cl, self.geom, self.bc_r, self.thf, self.cfl = eos, closure, geom, bc_r, theta_flux, cfl
        rf = np.asarray(r_faces, float); self.rf = rf; self.rc = 0.5 * (rf[1:] + rf[:-1]); self.dr = np.diff(rf)
        self.Nr = len(self.rc); self.Nth = nth
        if geom == "planar":
            self.gp = 1.0 / self.dr; self.gm = 1.0 / self.dr
        else:
            V = (rf[1:] ** 3 - rf[:-1] ** 3) / 3.0
            self.gp = rf[1:] ** 2 / V; self.gm = rf[:-1] ** 2 / V        # A_+/V, A_-/V (theta factor cancels)
        if (MUT == "geom" and geom in ("sph", "axi")) or (MUT == "geom2d" and geom == "axi"):
            self.gp = 1.0 / self.dr; self.gm = 1.0 / self.dr
        self.gp = self.gp[:, None]; self.gm = self.gm[:, None]
        self.idr = (1.0 / self.dr)[:, None]
        if geom == "axi":
            tf = np.linspace(0.0, np.pi, nth + 1); tf[-1] = np.pi
            self.tf, self.tc, self.dth = tf, 0.5 * (tf[1:] + tf[:-1]), np.pi / nth
            st = np.sin(tf); st[0] = 0.0; st[-1] = 0.0
            dcos = np.cos(tf[:-1]) - np.cos(tf[1:])
            rad = (rf[1:] ** 2 - rf[:-1] ** 2) / 2.0 / ((rf[1:] ** 3 - rf[:-1] ** 3) / 3.0)
            self.tp = rad[:, None] * (st[1:] / dcos)[None, :]          # A_theta,+/V
            self.tm = rad[:, None] * (st[:-1] / dcos)[None, :]
            self.vol = ((rf[1:] ** 3 - rf[:-1] ** 3) / 3.0)[:, None] * dcos[None, :]
        else:
            self.tc = np.array([0.5 * np.pi]); self.dth = np.pi
            self.vol = (((rf[1:] ** 3 - rf[:-1] ** 3) / 3.0) * 2.0 if geom == "sph" else self.dr)[:, None]
        self.rcc = self.rc[:, None]
        self.t = 0.0
        self.minPi_seen = 0.0
        self.acc = dict(Fq=0.0, Fm=0.0, Fe=0.0, Sm=0.0)   # accumulated boundary fluxes / sources (1-D bookkeeping)

    # ---- state
    def set_state(self, Pi, vr, vt=None):
        Pi = np.asarray(Pi, float).reshape(self.Nr, self.Nth)
        vr = np.asarray(vr, float).reshape(self.Nr, self.Nth)
        vt = np.zeros_like(vr) if vt is None else np.asarray(vt, float).reshape(self.Nr, self.Nth)
        self.Pi = Pi.copy()
        if self.cl == "A":
            self.q1, self.q2 = Pi * vr, Pi * vt
        else:
            self.q1, self.q2 = vr.copy(), vt * self.rcc
        self.vr, self.vt = vr.copy(), vt.copy()   # not used for A (recomputed)

    def prim(self, Pi=None, q1=None, q2=None):
        Pi = self.Pi if Pi is None else Pi; q1 = self.q1 if q1 is None else q1; q2 = self.q2 if q2 is None else q2
        if self.cl == "A":
            den = np.sqrt(Pi ** 4 + np.maximum(Pi ** 4, DRY ** 4))
            with np.errstate(invalid="ignore", divide="ignore"):
                vr = np.where(Pi >= DRY, q1 / np.where(Pi > 0, Pi, 1.0), np.sqrt(2.0) * Pi * q1 / den)
                vt = np.where(Pi >= DRY, q2 / np.where(Pi > 0, Pi, 1.0), np.sqrt(2.0) * Pi * q2 / den)
            vr = np.where(Pi > 0, vr, 0.0); vt = np.where(Pi > 0, vt, 0.0)
            return Pi, vr, vt
        return Pi, q1, q2 / self.rcc

    # ---- fluxes
    def hll(self, PL, PR, uL, uR, tL, tR, normal):
        """normal velocity u, tangential t. Returns flux components (charge, normal-cons, tangential-cons) and
        face pressures pL, pR, using the exact-for-identical-states HLL form."""
        hL, _, pL, _ = self.E.all(PL); hR, _, pR, _ = self.E.all(PR)
        cm = self.E.cmax(PL, PR)
        SL = np.minimum(np.minimum(uL, uR) - cm, 0.0); SR = np.maximum(np.maximum(uL, uR) + cm, 0.0)
        D = SR - SL; Dz = D <= 0
        D = np.where(Dz, 1.0, D)
        a = np.where(Dz, 0.0, (SR + SL) / D); bb = np.where(Dz, 0.0, SL * SR / D)
        if self.cl == "A":
            FL = (PL * uL, PL * uL * uL + pL, PL * uL * tL); FR = (PR * uR, PR * uR * uR + pR, PR * uR * tR)
            UL = (PL, PL * uL, PL * tL); UR = (PR, PR * uR, PR * tR)
            out = [0.5 * (fl + fr) - 0.5 * a * (fr - fl) + bb * (ur - ul) for fl, fr, ul, ur in zip(FL, FR, UL, UR)]
            return out, pL, pR
        BL = 0.5 * (uL * uL + tL * tL) + hL; BR = 0.5 * (uR * uR + tR * tR) + hR
        f0 = 0.5 * (PL * uL + PR * uR) - 0.5 * a * (PR * uR - PL * uL) + bb * (PR - PL)
        f1 = 0.5 * (BL + BR) - 0.5 * a * (BR - BL) + bb * (uR - uL)
        return [f0, f1, None], pL, pR

    def ghost_r(self, Pi, vr, vt, t):
        if self.bc_r == "periodic":
            g = lambda X: np.concatenate([X[-2:], X, X[:2]], axis=0)
            return g(Pi), g(vr), g(vt)
        if self.bc_r == "copy":
            g = lambda X: np.concatenate([X[:1], X[:1], X, X[-1:], X[-1:]], axis=0)
            return g(Pi), g(vr), g(vt)
        (Plo, vlo), (Phi, vhi) = self.bc_r(t)
        z = np.zeros((2, self.Nth))
        g = lambda X, lo, hi: np.concatenate([lo[:, None] + z, X, hi[:, None] + z], axis=0)
        return g(Pi, Plo, Phi), g(vr, vlo, vhi), g(vt, 0 * Plo, 0 * Phi)

    def rhs(self, Pi, q1, q2, t, book=False):
        Pi_, vr, vt = self.prim(Pi, q1, q2)
        G = self.ghost_r(Pi_, vr, vt, t)
        # radial MUSCL
        faces = []
        for X in G:
            s = minmod(X[1:-1] - X[:-2], X[2:] - X[1:-1])          # slopes for cells 1..N+2 (ghost-padded)
            L = X[1:-2] + 0.5 * s[:-1]; R = X[2:-1] - 0.5 * s[1:]   # faces between padded cells 1|2 ... N+1|N+2
            faces.append((L, R))
        (PL, PR), (uL, uR), (tL, tR) = faces
        PL = np.maximum(PL, 0.0); PR = np.maximum(PR, 0.0)
        Fr, pL, pR = self.hll(PL, PR, uL, uR, tL, tR, "r")
        _, _, pc, _ = self.E.all(Pi_)
        # faces index k = 0..N : face k is the left face of cell k
        if MUT == "cons":
            F0 = Fr[0].copy(); F0[-1] = F0[-1] * (1.0 + 1e-9)
            dPi = -(self.gp * F0[1:] - self.gm * F0[:-1])
        else:
            dPi = -(self.gp * Fr[0][1:] - self.gm * Fr[0][:-1])
        if self.cl == "A" and self.geom == "planar":
            dq1 = -(Fr[1][1:] - Fr[1][:-1]) * self.idr
            dq2 = 0.0 * q2
        elif self.cl == "A":
            dq1 = -(self.gp * (Fr[1][1:] - pc) - self.gm * (Fr[1][:-1] - pc))
            dq2 = -(self.gp * Fr[2][1:] - self.gm * Fr[2][:-1]) if self.geom == "axi" else 0.0 * q2
        else:
            dq1 = -(Fr[1][1:] - Fr[1][:-1]) * self.idr
            dq2 = 0.0 * q2
        if self.geom == "axi":
            dPi, dq1, dq2 = self.theta(Pi_, vr, vt, pc, dPi, dq1, dq2)
        if book:
            self.book = (Fr, pc, Pi_, vr)
        return dPi, dq1, dq2

    def theta(self, Pi, vr, vt, pc, dPi, dq1, dq2):
        # mirror ghosts across the axes (v_theta flips)
        def gt(X, sgn):
            return np.concatenate([sgn * X[:, 1::-1], X, sgn * X[:, :-3:-1]], axis=1)
        G = (gt(Pi, 1.0), gt(vt, -1.0), gt(vr, 1.0))
        if self.thf == "central":
            P_, u_, t_ = G
            PL, PR, uL, uR, tL, tR = P_[:, 1:-2], P_[:, 2:-1], u_[:, 1:-2], u_[:, 2:-1], t_[:, 1:-2], t_[:, 2:-1]
        else:
            fc = []
            for X in G:
                s = minmod(X[:, 1:-1] - X[:, :-2], X[:, 2:] - X[:, 1:-1])
                fc.append((X[:, 1:-2] + 0.5 * s[:, :-1], X[:, 2:-1] - 0.5 * s[:, 1:]))
            (PL, PR), (uL, uR), (tL, tR) = fc
            PL = np.maximum(PL, 0.0); PR = np.maximum(PR, 0.0)
        if self.thf == "central":
            hL, _, pL, _ = self.E.all(PL); hR, _, pR, _ = self.E.all(PR)
            if self.cl == "A":
                Ft = [0.5 * (PL * uL + PR * uR), 0.5 * (PL * uL * uL + pL + PR * uR * uR + pR),
                      0.5 * (PL * uL * tL + PR * uR * tR)]
            else:
                Ft = [0.5 * (PL * uL + PR * uR), 0.5 * (0.5 * (uL * uL + tL * tL) + hL + 0.5 * (uR * uR + tR * tR) + hR), None]
        elif self.thf == "anti":   # DEPARTURES D3: HLL with the dissipation sign reversed
            Fh, _, _ = self.hll(PL, PR, uL, uR, tL, tR, "t")
            hL, _, pL, _ = self.E.all(PL); hR, _, pR, _ = self.E.all(PR)
            if self.cl == "A":
                Fc = [0.5 * (PL * uL + PR * uR), 0.5 * (PL * uL * uL + pL + PR * uR * uR + pR), 0.5 * (PL * uL * tL + PR * uR * tR)]
            else:   # SHR1: closure B's own central flux (charge, Bernoulli); SHK1's line used A's momentum flux here
                Fc = [0.5 * (PL * uL + PR * uR), 0.5 * (0.5 * (uL * uL + tL * tL) + hL + 0.5 * (uR * uR + tR * tR) + hR), None]
            Ft = [2 * c - h if c is not None else None for c, h in zip(Fc, Fh)]
        else:
            Ft, _, _ = self.hll(PL, PR, uL, uR, tL, tR, "t")
        # Ft[0] charge, Ft[1] normal (theta) momentum / B, Ft[2] tangential (= radial) momentum flux
        dPi = dPi - (self.tp * Ft[0][:, 1:] - self.tm * Ft[0][:, :-1])
        if self.cl == "A":
            dq2 = dq2 - (self.tp * (Ft[1][:, 1:] - pc) - self.tm * (Ft[1][:, :-1] - pc)) - Pi * vr * vt / self.rcc
            dq1 = dq1 - (self.tp * Ft[2][:, 1:] - self.tm * Ft[2][:, :-1]) + Pi * vt * vt / self.rcc
        else:
            dq2 = dq2 - (Ft[1][:, 1:] - Ft[1][:, :-1]) / self.dth
        return dPi, dq1, dq2

    def dt_cfl(self):
        Pi, vr, vt = self.prim()
        c = self.E.c(Pi)
        sr = float(np.max(np.abs(vr) + c))
        dt = self.cfl * float(np.min(self.dr)) / max(sr, 1e-30)
        if self.geom == "axi":
            st = float(np.max((np.abs(vt) + c) / self.rcc))
            dt = min(dt, self.cfl * self.dth / max(st, 1e-30))
        return dt

    def step(self, dt, book=False):
        P0, a0, b0 = self.Pi, self.q1, self.q2
        k1 = self.rhs(P0, a0, b0, self.t, book=book)
        if book: self._bookkeep(0.5 * dt)
        P1 = P0 + dt * k1[0]; a1 = a0 + dt * k1[1]; b1 = b0 + dt * k1[2]
        self.minPi_seen = min(self.minPi_seen, float(P1.min()))
        P1 = np.maximum(P1, 0.0)
        k2 = self.rhs(P1, a1, b1, self.t + dt, book=book)
        if book: self._bookkeep(0.5 * dt)
        P2 = 0.5 * (P0 + P1 + dt * k2[0]); a2 = 0.5 * (a0 + a1 + dt * k2[1]); b2 = 0.5 * (b0 + b1 + dt * k2[2])
        self.minPi_seen = min(self.minPi_seen, float(P2.min()))
        self.Pi = np.maximum(P2, 0.0); self.q1 = a2; self.q2 = b2
        if self.cl == "A":
            self.q1 = np.where(self.Pi > 0, self.q1, 0.0); self.q2 = np.where(self.Pi > 0, self.q2, 0.0)
        self.t += dt

    def _bookkeep(self, w):
        """1-D bookkeeping (sph / planar): accumulated outer-minus-inner boundary fluxes x area, and the
        well-balanced pressure source sum; for charge, momentum (A form) and energy."""
        Fr, pc, Pi, v = self.book
        if self.geom == "sph":
            Ao, Ai = self.rf[-1] ** 2, self.rf[0] ** 2; dA = (self.rf[1:] ** 2 - self.rf[:-1] ** 2)
        else:
            Ao, Ai = 1.0, 1.0; dA = np.zeros(self.Nr)
        Fq = Ao * Fr[0][-1, 0] - Ai * Fr[0][0, 0]
        h, F, p, _ = self.E.all(Pi[:, 0]); vv = v[:, 0]; P = Pi[:, 0]
        mo = lambda k: P[k] * vv[k] ** 2 + p[k]
        en = lambda k: (0.5 * P[k] * vv[k] ** 2 + F[k] + p[k]) * vv[k]
        self.acc["Fq"] += w * Fq
        self.acc["Fm"] += w * ((Ao * Fr[1][-1, 0] - Ai * Fr[1][0, 0]) if self.cl == "A" else (Ao * mo(-1) - Ai * mo(0)))
        self.acc["Fe"] += w * (Ao * en(-1) - Ai * en(0))
        self.acc["Sm"] += w * float(np.sum(pc[:, 0] * dA))

    def totals(self):
        Pi, vr, vt = self.prim()
        _, F, p, _ = self.E.all(Pi)
        V = self.vol if self.geom != "sph" else self.vol / 2.0   # 1-D: per steradian-free measure r^2 dr
        Pm = self.q1 if self.cl == "A" else Pi * vr
        return dict(Q=float(np.sum(Pi * V)), P=float(np.sum(Pm * V)), W=float(np.sum(self.q1 * self.dr[:, None])),
                    E=float(np.sum((0.5 * Pi * (vr ** 2 + vt ** 2) + F) * V)), Pabs=float(np.sum(np.abs(Pm) * V)),
                    Wabs=float(np.sum(np.abs(self.q1) * self.dr[:, None])))

    def advance_to(self, T, book=False, every=None):
        while self.t < T - 1e-14:
            dt = min(self.dt_cfl(), T - self.t)
            self.step(dt, book=book)
            if every is not None: every(self)
            if not np.all(np.isfinite(self.Pi)) or not np.all(np.isfinite(self.q1)):
                return False
        return True


# ---------------------------------------------------------------- 1-D diagnostics (graded quantities)
def front_and_transitions(r, Pi, rmax=1.6, thr=1e-6):
    on = Pi > thr * max(float(Pi.max()), 1e-300)
    sel = r <= rmax
    tr = int(np.sum(on[sel][1:] != on[sel][:-1]))
    idx = np.where(on)[0]
    if len(idx) == 0: return np.nan, tr
    i = idx[0]
    if i == 0: return float(r[0]), tr
    T = thr * float(Pi.max())
    rf = r[i - 1] + (T - Pi[i - 1]) / (Pi[i] - Pi[i - 1]) * (r[i] - r[i - 1])
    return float(rf), tr


def shocks(r, v, Pi, lo, hi):
    """section 5 detector: clusters of cells with d6 >= 0.005 and d6 >= 0.75 d12 in [lo, hi]."""
    n = len(v)
    if n < 20: return []
    d6 = np.full(n, 0.0); d12 = np.full(n, 0.0)
    d6[3:-3] = v[:-6] - v[6:]; d12[6:-6] = v[:-12] - v[12:]
    sh = (d6 >= 0.005) & (d6 >= 0.75 * d12) & (r >= lo) & (r <= hi)
    sh[:6] = False; sh[-6:] = False
    idx = np.where(sh)[0]
    if len(idx) == 0: return []
    groups, cur = [], [idx[0]]
    for k in idx[1:]:
        if k - cur[-1] <= 3: cur.append(k)
        else: groups.append(cur); cur = [k]
    groups.append(cur)
    out = []
    for g in groups:
        g = np.array(g); w = d6[g]
        pos = float(np.sum(w * r[g]) / np.sum(w))
        a, b = max(g[0] - 6, 0), min(g[-1] + 6, n - 1)
        pr = float(max(Pi[a], Pi[b]) / max(min(Pi[a], Pi[b]), 1e-300))
        out.append(dict(r=pos, dv=float(np.max(d12[g])), pi_ratio=pr, ncell=int(len(g))))
    return out
