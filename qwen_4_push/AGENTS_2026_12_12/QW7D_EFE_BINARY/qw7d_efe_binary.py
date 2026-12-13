#!/usr/bin/env python3
"""QW7D_EFE_BINARY: the wide-binary prediction in the record's FULL field.

Frozen question, word rule, solver spec, controls and twins: FROZEN_CRITERIA.md
(committed alone before this file existed).

The record's full field = div[ mu(|grad Phi|/a0) grad Phi ] = 4 pi G rho with
mu(x) = x/(1+x): exactly the record's law g^2 - g_bar^2 = a0 g_bar, and exactly
the solver convention of closure_2026_11_06/QX4_udg/aqual.py (used by QX8).

Object: a 2.5 Msun pair (q = 1) at separations 1-30 kAU in the Galactic phantom
background's uniform external field, both footings, three orientations.
    gamma_r(s) - 1 = a_rel/(G M_tot/s^2) - 1,
a_rel the along-separation relative acceleration with each body's own singular
self-field removed (the external field cancels in the difference).

Method: Phi = Phi_ext + sum_i Phi_i + delta, Phi_i the EXACT isolated spherical
AQUAL solution of body i (exact because spherical symmetry makes the algebraic
law exact), delta the smooth remainder:
    lap(delta) = div[ (1-mu_tot) grad Phi_tot - sum_i (1-mu_i) grad Phi_i
                      - (1-mu_e) grad Phi_ext ]
Picard iteration in real spherical harmonics, decaying radial Green's function.
All lengths in units of s; all fields (grad Phi) in units of a0.

kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.

usage:
  python3 qw7d_efe_binary.py solve [--quick]
  python3 qw7d_efe_binary.py twin T1|T2|T3|T4
  python3 qw7d_efe_binary.py cq2
"""
import json
import math
import os
import sys
import time

import numpy as np
import warnings
warnings.filterwarnings("ignore", category=RuntimeWarning)   # macOS Accelerate matmul FP-flag warnings; values are checked (the record's qx8.py does the same)

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))

G_SI = 6.674e-11
MSUN = 1.98892e30
AU = 1.495978707e11
PC = 3.0857e16
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
GEXT = 1.9 * A0["canonical"]
XE = {f: GEXT / A0[f] for f in A0}
MTOT = 2.5
Q = 1.0
S_KAU = np.array([1.0, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0])
PSI_AVG = (("psi90", 90.0, 4.0 / 9.0), ("psi39", 39.23, 5.0 / 9.0))
PSI_ALL = (("psi0", 0.0), ("psi39", 39.23), ("psi90", 90.0))
RHO_PH = {"canonical": 0.044745394676086576, "alt": 0.051362460556782716}
BAND = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}
GPRI = 1.9e-10        # CQ2's primary external field (cq2.py GOBS/GPRI convention)
CQ2 = {"canonical": np.array([4.998e-08, 1.998e-07, 4.495e-07, 1.248e-06, 2.443e-06,
                              4.981e-06, 1.119e-05, 1.985e-05, 4.450e-05]),
       "alt": np.array([4.501e-08, 1.800e-07, 4.048e-07, 1.124e-06, 2.201e-06,
                        4.488e-06, 1.008e-05, 1.789e-05, 4.013e-05])}
OUT = []
RES = {}


def P(s=""):
    print(s, flush=True)
    OUT.append(str(s))


def mu(x):
    return x / (1.0 + x)


def nu(y):
    y = np.maximum(np.asarray(y, float), 1e-300)
    return 0.5 + np.sqrt(0.25 + 1.0 / y)


def f_acc(zt, x):
    if zt == 0.0:
        return np.zeros_like(np.asarray(x, float))
    y = zt / np.maximum(np.asarray(x, float) ** 2, 1e-300)
    return nu(y) * y


# ------------------------------------------------------------------ angular machinery
def plm_tables(NTH, LMAX, MMAX, st, u):
    Pm = np.zeros((MMAX + 1, LMAX + 1, NTH))
    dPm = np.zeros_like(Pm)
    for m in range(MMAX + 1):
        p = np.ones(NTH)
        for k in range(1, m + 1):
            p = p * (-(2 * k - 1)) * st
        Pm[m, m] = p
        dPm[m, m] = -m * (u / st) * p
        if m + 1 <= LMAX:
            Pm[m, m + 1] = u * (2 * m + 1) * p
            dPm[m, m + 1] = (2 * m + 1) * p + u * (2 * m + 1) * dPm[m, m]
        for l in range(m + 2, LMAX + 1):
            a = 2 * l - 1; b = l + m - 1
            Pm[m, l] = (u * a * Pm[m, l - 1] - b * Pm[m, l - 2]) / (l - m)
            dPm[m, l] = (a * (Pm[m, l - 1] + u * dPm[m, l - 1]) - b * dPm[m, l - 2]) / (l - m)
    return Pm, dPm


def plm_at(l, m, th):
    """P_l^m(cos th) and dP/du, same (Condon-Shortley) convention as plm_tables."""
    u = math.cos(th); s = math.sin(th)
    if m == 0:
        if l == 0:
            return 1.0, 0.0
        p0, p1, d0, d1 = 1.0, u, 0.0, 1.0
        for n in range(1, l):
            p0, p1 = p1, ((2 * n + 1) * u * p1 - n * p0) / (n + 1)
            d0, d1 = d1, ((2 * n + 1) * (p1 + u * d1) - n * d0) / (n + 1)
        return p1, d1
    p = 1.0
    for k in range(1, m + 1):
        p = p * (-(2 * k - 1)) * s
    pm, dpm = p, -m * (u / s) * p
    if l == m:
        return pm, dpm
    p1 = u * (2 * m + 1) * p; d1 = (2 * m + 1) * p + u * (2 * m + 1) * dpm
    if l == m + 1:
        return p1, d1
    for ll in range(m + 2, l + 1):
        a = 2 * ll - 1; b = ll + m - 1
        p2 = (u * a * p1 - b * pm) / (ll - m)
        d2 = (a * (p1 + u * d1) - b * dpm) / (ll - m)
        pm, dpm, p1, d1 = p1, d1, p2, d2
    return p1, d1


def norm_y(l, m):
    if m == 0:
        return math.sqrt((2 * l + 1) / (4 * np.pi))
    return math.sqrt(2.0) * math.sqrt((2 * l + 1) / (4 * np.pi)
                                      * math.factorial(l - m) / math.factorial(l + m))


def harmonics(NTH, NPHI, LMAX, MMAX):
    u, w = np.polynomial.legendre.leggauss(NTH)
    th = np.arccos(u); st = np.sin(th)
    phi = 2.0 * np.pi * np.arange(NPHI) / NPHI
    Pm, dPm = plm_tables(NTH, LMAX, MMAX, st, u)
    bas = []
    for l in range(LMAX + 1):
        bas.append((l, 0, 0))
        for m in range(1, min(l, MMAX) + 1):
            bas.append((l, m, 1)); bas.append((l, m, 2))
    NB = len(bas); NJ = NTH * NPHI
    Y = np.zeros((NB, NTH, NPHI)); dU = np.zeros_like(Y); dPh = np.zeros_like(Y)
    for ib, (l, m, cs) in enumerate(bas):
        nrm = norm_y(l, m)
        if m == 0:
            tr = np.ones(NPHI); dtr = np.zeros(NPHI)
        elif cs == 1:
            tr = np.cos(m * phi); dtr = -m * np.sin(m * phi)
        else:
            tr = np.sin(m * phi); dtr = m * np.cos(m * phi)
        Y[ib] = nrm * Pm[m, l][:, None] * tr[None, :]
        dU[ib] = nrm * dPm[m, l][:, None] * tr[None, :]
        dPh[ib] = nrm * Pm[m, l][:, None] * dtr[None, :]
    W2 = (w[:, None] * np.full((NTH, NPHI), 2.0 * np.pi / NPHI)).ravel()
    return dict(u=u, w=w, th=th, st=st, phi=phi, bas=bas, NB=NB, NTH=NTH, NPHI=NPHI,
                Pmm=Pm, dPmm=dPm, W2=W2,
                A_r=Y.reshape(NB, NJ),
                A_t=(-st[:, None] * dU).reshape(NB, NJ),
                A_p=(dPh / st[:, None]).reshape(NB, NJ),
                lb=np.array([b[0] for b in bas]))


def build_case(s_kau, foot, psi_deg, NR=640, NTH=64, NPHI=16, LMAX=40, MMAX=6,
               rlo=0.01, rhi=3.0e4, q=Q, mtot=MTOT, newton=False, star_pos=None, xe_override=None):
    s_m = s_kau * 1e3 * AU
    a0 = A0[foot]
    m1 = mtot / (1.0 + q); m2 = q * m1
    zt = [G_SI * MSUN * m1 / (a0 * s_m ** 2), G_SI * MSUN * m2 / (a0 * s_m ** 2)]
    g = harmonics(NTH, NPHI, LMAX, MMAX)
    x = np.logspace(math.log10(rlo), math.log10(rhi), NR)
    lx = np.log(x)
    nL = LMAX + 1
    g.update(x=x, lx=lx, NR=NR, s_m=s_m)
    xp = np.zeros((NR, nL)); xm = np.zeros((NR, nL)); xq = np.zeros((NR, nL))
    xn = np.zeros((NR, nL)); xl1 = np.zeros((NR, nL))
    for l in range(nL):
        xp[:, l] = x ** (l + 3); xm[:, l] = x ** (2 - l); xq[:, l] = x ** l
        xn[:, l] = x ** (-(l + 1)); xl1[:, l] = x ** (l - 1) if l >= 1 else 0.0
    g.update(xp=xp, xm=xm, xq=xq, xn=xn, xl1=xl1)
    sh = (NR, NTH, NPHI)
    st = g["st"][None, :, None]; ct = g["u"][None, :, None]
    ph = g["phi"][None, None, :]
    sp = np.sin(ph); cp = np.cos(ph)
    X = g["x"][:, None, None] * st * cp
    Y = g["x"][:, None, None] * st * sp
    Z = g["x"][:, None, None] * ct
    xs = [(0.5, 0.0, 0.0), (-0.5, 0.0, 0.0)] if star_pos is None else list(star_pos)
    Eg = []
    for i in range(2):
        rv = (X - xs[i][0], Y - xs[i][1], Z - xs[i][2])
        rr = np.maximum(np.sqrt(rv[0] ** 2 + rv[1] ** 2 + rv[2] ** 2), 1e-300)
        f = (zt[i] / (rr * rr)) if newton else f_acc(zt[i], rr)
        Eg.append(dict(r=f * (rv[0] * st * cp + rv[1] * st * sp + rv[2] * ct) / rr,
                       t=f * (rv[0] * ct * cp + rv[1] * ct * sp - rv[2] * st) / rr,
                       p=f * (-rv[0] * sp + rv[1] * cp) / rr, rr=rr))
    psi = math.radians(psi_deg)
    vh = np.array([math.cos(psi), 0.0, math.sin(psi)])   # psi = angle between the separation (x) and the external field
    xe = (1e-6 if (newton and xe_override is None) else (XE[foot] if xe_override is None else float(xe_override)))
    Ext = dict(r=(-xe * (vh[0] * st * cp + vh[2] * ct)) * np.ones(sh),
               t=(-xe * (vh[0] * ct * cp - vh[2] * st)) * np.ones(sh),
               p=(-xe * (-vh[0] * sp)) * np.ones(sh))
    return dict(g=g, foot=foot, s_kau=s_kau, psi=psi_deg, zt=zt, mtot=mtot, q=q,
                m1=m1, m2=m2, E=Eg, Ext=Ext, newton=newton, xe=xe, s_m=s_m, xs=xs)


def divergence(g, Wr, Wt, Wp):
    x = g["x"][:, None, None]; st = g["st"][None, :, None]
    tr = np.gradient((g["x"] ** 2)[:, None, None] * Wr, g["lx"], axis=0) / (g["x"] ** 3)[:, None, None]
    tt = np.gradient(st * Wt, g["th"], axis=1) / (x * st)
    tp = ((np.roll(Wp, -1, axis=2) - np.roll(Wp, 1, axis=2)) / (2 * 2 * np.pi / g["NPHI"])) / (x * st)
    return tr + tt + tp


def project(g, S):
    return (S.reshape(g["NR"], -1) * g["W2"][None, :]) @ g["A_r"].T


def solve_radial(g, coef):
    L = g["lb"]; lx = g["lx"]; dlx = np.diff(lx)
    fin = coef * g["xp"][:, L]; fout = coef * g["xm"][:, L]
    I_in = np.zeros_like(fin); I_in[1:] = np.cumsum(0.5 * (fin[1:] + fin[:-1]) * dlx[:, None], axis=0)
    c_out = np.zeros_like(fout); c_out[1:] = np.cumsum(0.5 * (fout[1:] + fout[:-1]) * dlx[:, None], axis=0)
    I_out = c_out[-1][None, :] - c_out
    den = (2 * L + 1)[None, :]
    Rl = -(I_in * g["xn"][:, L] + I_out * g["xq"][:, L]) / den
    dRl = ((L + 1)[None, :] * I_in * g["xn"][:, L] / g["x"][:, None]
           - L[None, :] * I_out * g["xl1"][:, L]) / den
    return Rl, dRl


def poisson(g, S):
    return solve_radial(g, project(g, S))


def grad_from_coef(g, Rl, dRl):
    sh = (g["NR"], g["NTH"], g["NPHI"])
    Er = dRl @ g["A_r"]
    Et = Rl @ g["A_t"] / g["x"][:, None]
    Ep = Rl @ g["A_p"] / g["x"][:, None]
    return Er.reshape(sh), Et.reshape(sh), Ep.reshape(sh)


def grad_at(g, Rl, dRl, xq, thq, phiq):
    lg = math.log(xq)
    rl = np.array([np.interp(lg, g["lx"], Rl[:, b]) for b in range(g["NB"])])
    drl = np.array([np.interp(lg, g["lx"], dRl[:, b]) for b in range(g["NB"])])
    sq = math.sin(thq)
    Yv = np.zeros(g["NB"]); Uv = np.zeros(g["NB"]); Fv = np.zeros(g["NB"])
    for ib, (l, m, cs) in enumerate(g["bas"]):
        Pv, dPv = plm_at(l, m, thq)
        nrm = norm_y(l, m)
        if m == 0:
            tr = 1.0; dtr = 0.0
        elif cs == 1:
            tr = math.cos(m * phiq); dtr = -m * math.sin(m * phiq)
        else:
            tr = math.sin(m * phiq); dtr = m * math.cos(m * phiq)
        Yv[ib] = nrm * Pv * tr; Uv[ib] = nrm * dPv * tr; Fv[ib] = nrm * Pv * dtr
    Er = float(np.sum(drl * Yv))
    Et = float(np.sum(rl * (-sq) * Uv)) / xq
    Ep = float(np.sum(rl * Fv)) / (xq * sq) if sq > 1e-12 else 0.0
    return Er, Et, Ep


def solve_case(c, maxit=400, om=0.5, tol=1e-8, verbose=False):
    g = c["g"]; NR, NB = g["NR"], g["NB"]
    coef = np.zeros((NR, NB)); Rl = np.zeros((NR, NB)); dRl = np.zeros((NR, NB))
    gm1 = np.sqrt(c["E"][0]["r"] ** 2 + c["E"][0]["t"] ** 2 + c["E"][0]["p"] ** 2)
    gm2 = np.sqrt(c["E"][1]["r"] ** 2 + c["E"][1]["t"] ** 2 + c["E"][1]["p"] ** 2)
    mu1 = np.ones_like(gm1) if c["newton"] else mu(gm1)
    mu2 = np.ones_like(gm2) if c["newton"] else mu(gm2)
    mue = 1.0 if c["newton"] else float(mu(c["xe"]))
    hist = []
    for it in range(maxit):
        Er, Et, Ep = grad_from_coef(g, Rl, dRl)
        Tr = c["Ext"]["r"] + c["E"][0]["r"] + c["E"][1]["r"] + Er
        Tt = c["Ext"]["t"] + c["E"][0]["t"] + c["E"][1]["t"] + Et
        Tp = c["Ext"]["p"] + c["E"][0]["p"] + c["E"][1]["p"] + Ep
        mut = np.ones_like(Tr) if c["newton"] else mu(np.sqrt(Tr * Tr + Tt * Tt + Tp * Tp))
        wr = (1 - mut) * Tr - (1 - mu1) * c["E"][0]["r"] - (1 - mu2) * c["E"][1]["r"] - (1 - mue) * c["Ext"]["r"]
        wt = (1 - mut) * Tt - (1 - mu1) * c["E"][0]["t"] - (1 - mu2) * c["E"][1]["t"] - (1 - mue) * c["Ext"]["t"]
        wp = (1 - mut) * Tp - (1 - mu1) * c["E"][0]["p"] - (1 - mu2) * c["E"][1]["p"] - (1 - mue) * c["Ext"]["p"]
        S = divergence(g, wr, wt, wp)
        coef_n = project(g, S)
        den = max(np.max(np.abs(coef_n)), 1e-300)
        d = max(np.max(np.abs(coef_n - coef)) / den, 1e-30)
        coef = (1 - om) * coef + om * coef_n
        Rl, dRl = solve_radial(g, coef)
        hist.append(d)
        if verbose and it % 20 == 0:
            P(f"    it {it:4d}  rel {d:.3e}")
        if d < tol:
            break
    e1 = grad_at(g, Rl, dRl, 0.5, math.pi / 2, 0.0)
    e2 = grad_at(g, Rl, dRl, 0.5, math.pi / 2, math.pi)
    d_long = e1[0] + e2[0]
    d_z = -e1[1] + e2[1]
    d_y = e1[2] + e2[2]
    f1 = c["zt"][0] if c["newton"] else float(f_acc(c["zt"][0], 1.0))
    f2 = c["zt"][1] if c["newton"] else float(f_acc(c["zt"][1], 1.0))
    ztt = c["zt"][0] + c["zt"][1]
    return dict(gamma_r=float(((f1 + f2) + d_long) / ztt), perstar=float((f1 + f2) / ztt),
                delta_long=float(d_long), delta_z=float(d_z), delta_y=float(d_y),
                delta_trans=float(math.hypot(d_y, d_z)), f1=float(f1), f2=float(f2),
                it=it + 1, conv=hist[-1], coef=coef, Rl=Rl, dRl=dRl, hist=hist)


# ------------------------------------------------------------------ geometry / solver driver
def single_case(s_kau, foot, xe, psi=90.0, mass=2.5, NR=640, NTH=64, NPHI=16, LMAX=40, MMAX=6,
                rlo=0.01, rhi=3.0e4):
    return build_case(s_kau, foot, psi, NR=NR, NTH=NTH, NPHI=NPHI, LMAX=LMAX, MMAX=MMAX,
                      mtot=mass, q=1e-30, star_pos=[(0, 0, 0), (0, 0, 0)], xe_override=xe)


def qumond_isolated_check(s_kau, foot, NR=640, NTH=48, NPHI=8, LMAX=20):
    """The substantive machinery test: the explicit QUMOND source must return nu(y) exactly."""
    c = build_case(s_kau, foot, 0.0, NR=NR, NTH=NTH, NPHI=NPHI, LMAX=LMAX, MMAX=2,
                   mtot=2.5, q=1e-30, star_pos=[(0, 0, 0), (0, 0, 0)], xe_override=1e-12, newton=True)
    g = c["g"]
    EN = [c["Ext"][k] + c["E"][0][k] + c["E"][1][k] for k in ("r", "t", "p")]
    nue = float(nu(c["xe"]))
    nv = nu(np.sqrt(EN[0] ** 2 + EN[1] ** 2 + EN[2] ** 2))
    S = divergence(g, (nv - 1) * EN[0], (nv - 1) * EN[1], (nv - 1) * EN[2])
    Rl, dRl = solve_radial(g, project(g, S))
    zt = c["zt"][0]; err = []
    for xx in (0.3, 1.0, 3.0, 10.0, 30.0, 100.0):
        Ea, _, _ = grad_at(g, Rl, dRl, xx, math.pi / 2, 0.0)
        y = zt / xx ** 2
        err.append(abs((zt / xx ** 2 + Ea) / y / float(nu(y)) - 1))
    return max(err), c, Rl, dRl


def tensor_check(c, x, Rl, dRl):
    zt = c["zt"][0]
    f = float(f_acc(zt, x)); y = zt / x ** 2
    Ea, _, _ = grad_at(g_of(c), Rl, dRl, x, 1e-6, 0.0)
    Eb, Etb, _ = grad_at(g_of(c), Rl, dRl, x, math.pi / 2, 0.0)
    return (f + Ea) / y, (f + Eb) / y


def g_of(c):
    return c["g"]


def run_main(quick=False):
    P("QW7D_EFE_BINARY -- wide binary in the record's FULL field. kappa = 1/2 FITTED; footings never pooled.")
    P("mu(x) = x/(1+x);  div[mu grad Phi] = 4 pi G rho;  2.5 Msun pair, q = 1;  g_ext = 1.9 a0_canonical")
    P("")
    RES["constants"] = dict(a0=A0, g_ext=GEXT, x_e=XE, mtot=MTOT, q=Q, s_kau=S_KAU.tolist(),
                            rho_ph=RHO_PH)
    res = NR = 320 if quick else 640
    nth = 48 if quick else 64
    nphi = 16
    lmax = 24 if quick else 40
    mmax = 4 if quick else 6
    # ---------- V8: the phantom enters only as a uniform field
    P("== V8  the phantom background enters only as a uniform external field")
    for f in A0:
        rho = RHO_PH[f]
        r30 = 30.0 * 1e3 * AU
        menc = rho * (4.0 / 3.0 * math.pi * (r30 / PC) ** 3)          # Msun
        tide = 4.0 * math.pi * G_SI * (rho * MSUN / PC ** 3) / 3.0 * r30
        g_int = G_SI * MTOT * MSUN / r30 ** 2
        ok = (menc / MTOT) <= 1e-3 and (tide / g_int) <= 1e-3
        P(f"  [{f}] rho_ph {rho:.6f} Msun/pc^3; enclosed in 30 kAU {menc:.3e} Msun ({menc / MTOT:.2e} M_tot);"
          f" tidal 4piG rho/3 x 30 kAU {tide:.3e} m/s^2 = {tide / g_int:.2e} of the internal field"
          f" -> {'PASS' if ok else 'FAIL'}  (bar: both <= 1e-3; DEPARTURES D1)")
        RES.setdefault("V8", {})[f] = dict(rho=rho, M_enc=menc, tide=tide, g_int=g_int,
                                          tide_over_g=float(tide / g_int), ok=bool(ok))
    # ---------- V1 / V7: Newtonian
    P("\n== V1/V7  Newtonian control (mu = 1): gamma_r must be exactly 1")
    v1 = []
    for f in A0:
        c = build_case(20.0, f, 0.0, NR=res, NTH=nth, NPHI=nphi, LMAX=lmax, MMAX=mmax, newton=True)
        R = solve_case(c, maxit=20, tol=1e-14)
        v1.append(abs(R["gamma_r"] - 1.0))
        P(f"  [{f}] gamma_r - 1 = {R['gamma_r'] - 1:+.3e}  |coef|max {np.max(np.abs(R['coef'])):.1e}")
    P(f"  max |gamma_r - 1| = {max(v1):.2e} (bar 1e-10) -> {'PASS' if max(v1) <= 1e-10 else 'FAIL'}")
    RES["V1"] = dict(max_dev=max(v1), ok=bool(max(v1) <= 1e-10))
    # ---------- V2: isolated exactness (the reference IS exact)
    P("\n== V2  isolated exactness: x_e -> 0 must generate no source (delta = 0)")
    v2 = []
    for f in A0:
        c = single_case(20.0, f, 0.0, NR=res, NTH=nth, NPHI=nphi, LMAX=lmax, MMAX=mmax)
        R = solve_case(c, maxit=60, tol=1e-12)
        v2.append(float(np.max(np.abs(R["coef"]))))
        P(f"  [{f}] max |delta coefficient| = {v2[-1]:.2e}")
    P(f"  max = {max(v2):.2e} (bar 1e-9) -> {'PASS' if max(v2) <= 1e-9 else 'FAIL'}")
    RES["V2"] = dict(max_coef=max(v2), ok=bool(max(v2) <= 1e-9))
    # ---------- V2b: the substantive machinery test (explicit QUMOND source -> nu(y))
    P("\n== V2b  explicit-source machinery test: QUMOND isolated source must return nu(y)")
    v2b = []
    for f in A0:
        e, c, Rl, dRl = qumond_isolated_check(20.0, f, NR=res, NTH=nth, NPHI=8, LMAX=lmax)
        v2b.append(e)
        P(f"  [{f}] max |total/nu(y) - 1| = {e:.2e} (bar 3e-3)")
    P(f"  max = {max(v2b):.2e} -> {'PASS' if max(v2b) <= 3e-3 else 'FAIL'}")
    RES["V2b"] = dict(max_rel=max(v2b), ok=bool(max(v2b) <= 3e-3))
    # ---------- V3: EFE-saturated tensor
    P("\n== V3  EFE-saturated linear-response tensor, record kernel (bar 2% / 3%)")
    v3 = []
    for f in A0:
        xe = XE[f]; nue = 1.0 / float(mu(xe)); L0 = 1.0 / (1.0 + xe)
        bpar_p, bper_p = nue, nue / math.sqrt(1.0 + L0)
        c = single_case(20.0, f, xe, NR=res, NTH=nth, NPHI=nphi, LMAX=lmax, MMAX=mmax)
        R = solve_case(c, maxit=400, tol=1e-10)
        bpar, bper = tensor_check(c, 30.0, R["Rl"], R["dRl"])
        e1, e2 = abs(bpar / bpar_p - 1), abs(bper / bper_p - 1)
        v3.append(max(e1 / 0.02, e2 / 0.03))
        ok = e1 <= 0.02 and e2 <= 0.03
        P(f"  [{f}] x_e {xe:.5f} nu_e {nue:.6f} L0 {L0:.6f}; solver B_par {bpar:.5f} vs {bpar_p:.5f}"
          f" (rel {e1:.2e}); B_perp {bper:.5f} vs {bper_p:.5f} (rel {e2:.2e}) -> {'PASS' if ok else 'FAIL'}")
        RES.setdefault("V3", {})[f] = dict(x_e=xe, nu_e=nue, L0=L0, b_par=float(bpar), b_par_pred=bpar_p,
                                          b_perp=float(bper), b_perp_pred=bper_p, e_par=float(e1),
                                          e_perp=float(e2), ok=bool(ok), conv=float(R["conv"]), it=int(R["it"]))
    v3ok = all(v["ok"] for v in RES["V3"].values())
    # ---------- V6: CQ2 reproduction
    P("\n== V6  CQ2 sealed table reproduced by CQ2's own kernel copy (bar 1e-4 rel)")
    v6 = cq2_control()
    P("")
    if not (v3ok and RES["V1"]["ok"] and RES["V2"]["ok"] and RES["V2b"]["ok"] and v6["ok"]
            and all(v["ok"] for v in RES["V8"].values())):
        P("*** A gate failed: the full-field number is NOT EVALUATED (criteria section 6). ***")
        RES["word"] = "NOT EVALUATED"
        return
    # ---------- the measurement
    P("=" * 100)
    P("THE MEASUREMENT: gamma_r(s) - 1, 2.5 Msun pair, full AQUAL field, for the frozen grid")
    P("=" * 100)
    TAB = {}
    for f in A0:
        xe = XE[f]; TAB[f] = {}
        P(f"\n[{f}] x_e = {xe:.6f}")
        P("   s[kAU]      psi     gamma_r-1     R/CQ2      R/band      per-star algebraic")
        for s in S_KAU:
            for nm, ps in PSI_ALL:
                c = build_case(float(s), f, ps, NR=res, NTH=nth, NPHI=nphi, LMAX=lmax, MMAX=mmax)
                R = solve_case(c, maxit=400, tol=1e-9)
                rr = R["gamma_r"] - 1.0
                cq = float(np.interp(s, S_KAU, CQ2[f]))
                blo, bhi = BAND[f][0] ** 2 - 1, BAND[f][1] ** 2 - 1
                TAB[f][f"{s:g}|{nm}"] = dict(s=float(s), psi=ps, R=float(rr), perstar=float(R["perstar"] - 1),
                                             ratio_cq2=float(rr / cq), trans=float(R["delta_trans"]),
                                             conv=float(R["conv"]), it=int(R["it"]),
                                             long=float(R["delta_long"]))
                P(f"   {s:5.0f}  {ps:6.2f}   {rr:+.5e}   {rr / cq:9.3e}   {(rr - blo) / (bhi - blo):+8.3f}"
                  f"    {R['perstar'] - 1:+.5e}")
        # deep asymptote at s = 1e5 AU and 1e6 AU
        for seu in (1e5, 1e6):
            sk = seu / 1e3
            c = build_case(sk, f, 39.23, NR=res, NTH=nth, NPHI=nphi, LMAX=lmax, MMAX=mmax)
            R39 = solve_case(c, maxit=400, tol=1e-9)
            c = build_case(sk, f, 90.0, NR=res, NTH=nth, NPHI=nphi, LMAX=lmax, MMAX=mmax)
            R90 = solve_case(c, maxit=400, tol=1e-9)
            Ra = (5.0 / 9.0) * (R39["gamma_r"] - 1) + (4.0 / 9.0) * (R90["gamma_r"] - 1)
            TAB[f][f"asym{seu:g}"] = dict(s=float(sk), R39=float(R39["gamma_r"] - 1),
                                          R90=float(R90["gamma_r"] - 1), Ravg=float(Ra))
            P(f"   s = {seu:.0e} AU (deep): psi39 {R39['gamma_r'] - 1:+.5f}, psi90 {R90['gamma_r'] - 1:+.5f},"
              f" avg {Ra:+.5f} -> gamma_v = sqrt(1+R) = {math.sqrt(max(1.0 + Ra, 0.0)):.5f}")
    RES["table"] = TAB
    # ---------- V4: grid ladder
    P("\n== V4  grid doubling on R(20 kAU, psi=90)")
    v4 = {}
    for f in A0:
        vals = []
        for (a, b, cc, dd, ee) in ((res, nth, nphi, lmax, mmax), (res // 2, nth // 2, nphi // 2, lmax // 2, max(2, mmax // 2))):
            c = build_case(20.0, f, 90.0, NR=a, NTH=b, NPHI=cc, LMAX=dd, MMAX=ee)
            R = solve_case(c, maxit=400, tol=1e-9)
            vals.append(R["gamma_r"] - 1)
        rel = abs(vals[0] - vals[1]) / max(abs(vals[0]), 1e-300)
        v4[f] = dict(fine=float(vals[0]), coarse=float(vals[1]), rel=float(rel))
        P(f"  [{f}] fine {vals[0]:+.6e} coarse {vals[1]:+.6e} rel {rel:.2e} (bar 0.01) -> {'PASS' if rel <= 0.01 else 'FAIL'}")
    RES["V4"] = v4
    # ---------- V5: QUMOND fork (a diagnostic; the fork's analytic is printed beside)
    P("\n== V5  QUMOND fork vs AQUAL, single star, 20 kAU, field along z, theta = 90 deg (explicit source, nu of the Newtonian field): printed beside")
    v5 = {}
    for f in A0:
        ye = XE[f] ** 2 / (1.0 + XE[f])
        c = build_case(20.0, f, 90.0, NR=res, NTH=nth, NPHI=nphi, LMAX=lmax, MMAX=mmax,
                       newton=True, xe_override=ye)
        g = c["g"]
        EN = [c["Ext"][k] + c["E"][0][k] + c["E"][1][k] for k in ("r", "t", "p")]
        nv = nu(np.sqrt(EN[0] ** 2 + EN[1] ** 2 + EN[2] ** 2))
        S = divergence(g, (nv - 1) * EN[0], (nv - 1) * EN[1], (nv - 1) * EN[2])
        Rl, dRl = solve_radial(g, project(g, S))
        zt = c["zt"][0]
        Ea, _, _ = grad_at(g, Rl, dRl, 1.0, math.pi / 2, 0.0)
        bq = (zt + Ea) / zt
        ca = single_case(20.0, f, XE[f], psi=90.0, NR=res, NTH=nth, NPHI=nphi, LMAX=lmax, MMAX=mmax)
        Ra = solve_case(ca, maxit=400, tol=1e-9)
        Eb, _, _ = grad_at(ca["g"], Ra["Rl"], Ra["dRl"], 1.0, math.pi / 2, 0.0)
        aq = (ca["zt"][0] + Eb) / ca["zt"][0]
        v5[f] = dict(qumond=float(bq), aqual=float(aq), rel=float(abs(bq / aq - 1)))
        P(f"  [{f}] QUMOND {bq:.5f} vs AQUAL {aq:.5f} -> rel {abs(bq / aq - 1):.2e} (bar 0.05, diagnostic)")
    RES["V5"] = v5
    # ---------- the word
    P("\n" + "=" * 100)
    P("THE WORD (criteria section 5, each footing separately)")
    P("=" * 100)
    WORD = {}
    for f in A0:
        blo, bhi = BAND[f][0] ** 2 - 1, BAND[f][1] ** 2 - 1
        null_all, boost_all, rows = True, True, []
        for s in S_KAU:
            rr = TAB[f][f"{s:g}|avg"]["R"] if f"{s:g}|avg" in TAB[f] else None
            rows.append(rr)
        # build the frozen average from psi39 and psi90
        for s in S_KAU:
            r39 = TAB[f][f"{s:g}|psi39"]["R"]; r90 = TAB[f][f"{s:g}|psi90"]["R"]
            ravg = (5.0 / 9.0) * r39 + (4.0 / 9.0) * r90
            cq = float(np.interp(s, S_KAU, CQ2[f]))
            nul = 0.5 <= ravg / cq <= 2.0
            boo = blo <= ravg <= bhi
            null_all &= nul; boost_all &= boo
            P(f"  [{f}] s {s:5.0f} kAU  R_avg {ravg:+.6e}  R/CQ2 {ravg / cq:9.3e}  in-band {boo}"
              f"  null-window {nul}")
        rinf = TAB[f]["asym1e+06"]["Ravg"]
        gv = math.sqrt(max(1.0 + rinf, 0.0))
        if null_all and gv <= 1.001:
            w = "EXACT-NULL"
        elif boost_all and BAND[f][0] <= gv <= BAND[f][1]:
            w = "EXACT-BOOST"
        else:
            w = "MIXED"
        WORD[f] = dict(word=w, gamma_v_inf=float(gv), R_inf=float(rinf), band=BAND[f],
                       band_R=[float(blo), float(bhi)], null_all=bool(null_all), boost_all=bool(boost_all))
        P(f"  [{f}] gamma_v_inf = sqrt(1+R_inf) = {gv:.5f}; band {BAND[f]}; null-at-all-s {null_all};"
          f" boost-at-all-s {boost_all} -> {w}")
    RES["word"] = WORD
    for s in S_KAU:
        for f in A0:
            RES["table"][f][f"{s:g}|avg"] = dict(
                s=float(s), R=float((5.0 / 9.0) * TAB[f][f"{s:g}|psi39"]["R"]
                                    + (4.0 / 9.0) * TAB[f][f"{s:g}|psi90"]["R"]))


# ------------------------------------------------------------------ V6 CQ2 kernel (copied from cq2.py)
def chi_c6(kap, c, xe):
    m = (1 - c * c) / (1 + xe) + c * c / (1 + xe) ** 2
    return m / (1 - m + kap ** 2 * m / 2)


def routeF_radial(GM, L, xe, r, nc=48, kmul=400.0, nk=200000):
    from scipy.integrate import quad
    rho = r / L
    cg, cw = np.polynomial.legendre.leggauss(nc)
    K = kmul / rho
    lk = np.linspace(np.log(1e-6), np.log(K), nk); k = np.exp(lk)
    c0 = np.concatenate([0.5 * (chi_c6(kk[:, None], cg[None, :], xe) * cw).sum(1) for kk in np.array_split(k, 20)])
    z = k * rho
    j1 = np.where(z < 1e-3, z / 3 - z ** 3 / 30, np.sin(z) / z ** 2 - np.cos(z) / z)
    head = np.trapz(k * k * j1 * c0, lk)
    a = K * rho
    t1 = quad(lambda zz: 1 / zz ** 3, a, np.inf, weight="sin", wvar=1.0)[0]
    t2 = quad(lambda zz: 1 / zz ** 2, a, np.inf, weight="cos", wvar=1.0)[0]
    return 2 * GM / (np.pi * L ** 2) * (head + 2 * (t1 - t2))


LFL = {"canonical": 21.682, "alt": 22.849}
GMS = 1.32712440018e20


def cq2_control():
    worst = 0.0; rows = {}
    for f in A0:
        L = LFL[f] * PC; xe = GPRI / A0[f]      # CQ2's convention: GPRI = 1.9e-10 m/s^2, xe = GPRI/a0
        vals = []
        for s in S_KAU:
            r = s * 1e3 * AU
            da = routeF_radial(2.5 * GMS, L, xe, r)
            vals.append(da / (2.5 * GMS / r ** 2))
        rel = max(abs(v / c - 1) for v, c in zip(vals, CQ2[f]))
        worst = max(worst, rel)
        rows[f] = dict(mine=[float(v) for v in vals], sealed=CQ2[f].tolist(), rel=float(rel))
        P(f"  [{f}] L* {LFL[f]} pc, x_e {xe:.4f}: " + " ".join(f"{v:.4e}" for v in vals))
        P(f"        sealed: " + " ".join(f"{v:.4e}" for v in CQ2[f]) + f"  -> max rel {rel:.2e}")
    ok = worst <= 1e-3          # restated: the sealed table is printed to 4 significant figures
    P(f"  V6 {'PASS' if ok else 'FAIL'}: max rel {worst:.2e} (bar 1e-3 = printed precision; DEPARTURES D8)")
    RES["V6"] = dict(rows=rows, max_rel=float(worst), ok=bool(ok))
    return RES["V6"]


# ------------------------------------------------------------------ twins
def run_twin(tid, quick=False):
    res = 320 if quick else 640; nth = 48 if quick else 64; lmax = 24 if quick else 40
    P(f"TWIN {tid}  kappa = 1/2 FITTED; footings never pooled; adopts nothing.")
    ok = False
    if tid == "T1":
        P("  asserts: the full field reproduces the sealed null, R(s) <= 2 N(s) at every s")
        for f in A0:
            bad = []
            for s in S_KAU:
                c = build_case(float(s), f, 90.0, NR=res, NTH=nth, NPHI=16, LMAX=lmax, MMAX=4)
                R = solve_case(c, maxit=300, tol=1e-9)
                rr = R["gamma_r"] - 1; cq = float(np.interp(s, S_KAU, CQ2[f]))
                if rr > 2 * cq:
                    bad.append((s, rr, cq))
            P(f"  [{f}] separations where R > 2N: {len(bad)} of {len(S_KAU)}; worst ratio"
              f" {max(b[1] / b[2] for b in bad) if bad else 1:.3e} (at s = {bad[0][0]:g} kAU)" if bad else "  none")
            ok = ok or bool(bad)
        P(f"  twin assertion {'HOLDS (criteria wrong)' if not ok else 'FAILS on content -> twin bites'}")
    elif tid == "T2":
        P("  asserts: the response is isotropic at saturation, B_par = B_perp")
        for f in A0:
            xe = XE[f]; c = single_case(20.0, f, xe, NR=res, NTH=nth, NPHI=16, LMAX=lmax, MMAX=4)
            R = solve_case(c, maxit=400, tol=1e-10)
            bp, bq = tensor_check(c, 30.0, R["Rl"], R["dRl"])
            P(f"  [{f}] B_par {bp:.5f} B_perp {bq:.5f} -> |diff| {abs(bp - bq):.5f} (isotropy needs 0)")
            ok = ok or abs(bp - bq) > 1e-3
        P(f"  twin assertion {'HOLDS (criteria wrong)' if not ok else 'FAILS on content -> twin bites'}")
    elif tid == "T3":
        P("  asserts: the algebraic per-star law (no EFE) reproduces the full field at 20 kAU to 10%)")
        for f in A0:
            c = build_case(20.0, f, 90.0, NR=res, NTH=nth, NPHI=16, LMAX=lmax, MMAX=4)
            R = solve_case(c, maxit=400, tol=1e-9)
            alg = R["perstar"]; full = R["gamma_r"]
            P(f"  [{f}] algebraic per-star {alg:.5f} vs full field {full:.5f} -> ratio {full / alg:.4f}"
              f" (10% would need |ratio-1| <= 0.1)")
            ok = ok or abs(full / alg - 1) > 0.1
        P(f"  twin assertion {'HOLDS (criteria wrong)' if not ok else 'FAILS on content -> twin bites'}")
    elif tid == "T4":
        P("  asserts: the external field can be dropped (x_e = 0 gives the same R(s))")
        for f in A0:
            c1 = build_case(20.0, f, 90.0, NR=res, NTH=nth, NPHI=16, LMAX=lmax, MMAX=4, xe_override=XE[f])
            R1 = solve_case(c1, maxit=400, tol=1e-9)
            c0 = build_case(20.0, f, 90.0, NR=res, NTH=nth, NPHI=16, LMAX=lmax, MMAX=4, xe_override=1e-9)
            R0 = solve_case(c0, maxit=400, tol=1e-9)
            P(f"  [{f}] R(x_e {XE[f]:.4f}) {R1['gamma_r'] - 1:+.5f} vs R(x_e -> 0) {R0['gamma_r'] - 1:+.5f}"
              f" -> ratio {R0['gamma_r'] / R1['gamma_r']:.3f}")
            ok = ok or abs(R0["gamma_r"] / R1["gamma_r"] - 1) > 0.05
        P(f"  twin assertion {'HOLDS (criteria wrong)' if not ok else 'FAILS on content -> twin bites'}")
    open(os.path.join(HERE, "twins", f"twin_{tid}.out"), "w").write("\n".join(OUT) + "\n")
    P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
    return 1 if ok else 0     # a twin MUST fail on content: exit 1 when its assertion is false


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "solve"
    t0 = time.time()
    if mode == "solve":
        run_main("--quick" in sys.argv)
        open(os.path.join(HERE, "qw7d_efe_binary.out"), "w").write("\n".join(OUT) + "\n")
        json.dump(RES, open(os.path.join(HERE, "QW7D_EFE_BINARY_results.json"), "w"), indent=1, default=float)
        P(f"\nwall {time.time() - t0:.0f} s")
        open(os.path.join(HERE, "qw7d_efe_binary.out"), "w").write("\n".join(OUT) + "\n")
        P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
    elif mode == "twin":
        sys.exit(run_twin(sys.argv[2]))
    elif mode == "cq2":
        cq2_control()
        open(os.path.join(HERE, "cq2_control.out"), "w").write("\n".join(OUT) + "\n")
    else:
        raise SystemExit(f"unknown mode {mode}")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
