#!/usr/bin/env python3
"""SEF3 stage B: the Sun's quadrupole (G1) and the wide-binary l = 0 push (G2) with SEF2's cross term.

The cross term's entire static effect (sef3_derive.out, section B) is
    chi -> chi/(1-u),  Phi -> Phi/(1-u)^2,  key T -> T/(1-u),
i.e. a constant G rescale.  This script applies it to TSS1/RGT1's own integrals and measures what is left.

Control C_RGT1: at u = 0 the integrals must reproduce RGT1's stored numbers (template 0.657/0.745 x Park,
S' 0.772/0.857 x Park, total 1.428/1.602).
    python3 sef3_sun.py   ->  sef3_sun.out / sef3_sun.json
Information only. Adopts nothing, changes no gate word. Footings never pooled.
"""
import os, sys, json, math
import numpy as np
from scipy.optimize import brentq
from scipy.interpolate import CubicSpline

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))

G_SI, MSUN, T_HOST = 6.6743e-11, 1.98892e30, 9.078628914060305e-30
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
HEES, PARK, GCAS, AU = 9.0e-27, 5.2e-27, 2.32e-10, 1.495978707e11
N, TS = 0.7, 10 ** (-203 / 8)

nu = lambda y: 0.5 + np.sqrt(0.25 + 1 / np.maximum(y, 1e-300))
_YS = np.logspace(-8, 9, 8001)
_I = 2 * _YS * (nu(_YS) - 1)
_CUM = np.concatenate([[(4 / 3) * _YS[0] ** 1.5], (4 / 3) * _YS[0] ** 1.5 + np.cumsum(0.5 * (_I[1:] + _I[:-1]) * np.diff(_YS))])
WQ = lambda g, a0: a0 ** 2 * np.interp(np.log(g / a0), np.log(_YS), _CUM)
Sf = lambda K, n=N, T=TS: 1 / (1 + (K / T) ** n)
Sp = lambda K, n=N, T=TS: -n * (K / T) ** n / K / (1 + (K / T) ** n) ** 2

NTH = 721
TH = np.linspace(0, np.pi, NTH)
C_, S_ = np.cos(TH), np.sin(TH)
tr = getattr(np, "trapezoid", None) or np.trapz


def ge_of(gobs, a0):
    return a0 * brentq(lambda y: y * float(nu(y)) - gobs / a0, 1e-9, gobs / a0)


def _grid(T_, lo=300.0, hi=300.0, nr=1601):
    rs = (2 * G_SI * MSUN / T_) ** (1 / 3)
    return np.geomspace(rs / lo, rs * hi, nr)


def tzz_template(f, u=0.0, n=N, T=TS, lo=300.0, hi=300.0, nr=1601, shift=True, rgrid=None):
    """RGT1's tzz_template, vectorised over (r, theta).  shift=False: arguments frozen at u = 0."""
    a0 = A0[f]
    q = 1.0 / (1.0 - u) if shift else 1.0
    ge = ge_of(GCAS * q, a0)
    r = (rgrid if rgrid is not None else _grid(T, lo, hi, nr))[:, None]
    gs = G_SI * MSUN * q / r ** 2
    gm = np.sqrt(gs ** 2 + ge ** 2 - 2 * gs * ge * C_[None, :])
    nue = float(nu(ge / a0))
    m1 = nu(gm / a0) - 1
    Vr = m1 * gs - (m1 - (nue - 1)) * ge * C_[None, :]
    Vt = (m1 - (nue - 1)) * ge * S_[None, :]
    dk_r = -3 * (3 * C_ ** 2 - 1) / r ** 4
    dk_t = -6 * C_ * S_ / r ** 4
    integ = (Sf(2 * G_SI * MSUN * q / r[:, 0] ** 3 + T_HOST, n, T) *
             tr((Vr * dk_r + Vt * dk_t) * 2 * np.pi * S_[None, :], TH, axis=1) * r[:, 0] ** 2)
    return float(tr(integ, r[:, 0]) / (4 * np.pi))


def tzz_sp(f, u=0.0, n=N, T=TS, lo=300.0, hi=300.0, nr=1601, shift=True, rgrid=None):
    """RGT1's S' integral, vectorised over (r, theta)."""
    a0 = A0[f]
    q = 1.0 / (1.0 - u) if shift else 1.0
    ge = ge_of(GCAS * q, a0)
    r = (rgrid if rgrid is not None else _grid(T, lo, hi, nr))[:, None]
    gs = G_SI * MSUN * q / r ** 2
    gm = np.sqrt(gs ** 2 + ge ** 2 - 2 * gs * ge * C_[None, :])
    integ = (Sp(2 * G_SI * MSUN * q / r[:, 0] ** 3 + T_HOST, n, T) *
             tr((36 * S_[None, :] ** 2 - 24) * WQ(gm, a0) * 2 * np.pi * S_[None, :], TH, axis=1) / r[:, 0] ** 3)
    return float(tr(integ, r[:, 0]) / (8 * np.pi))


MU, WMU = np.polynomial.legendre.leggauss(48)


def sp_profile(f, u=0.0, r=None, Mfac=1.0):
    """RGT1's sp_terms (extra inward l = 0 acceleration from S') on an explicit radius array."""
    a0 = A0[f]
    q = Mfac / (1.0 - u)
    ge = ge_of(GCAS * q / Mfac, a0)
    gs = G_SI * MSUN * q / r ** 2
    gm = np.sqrt(np.maximum(gs[:, None] ** 2 + ge ** 2 - 2 * gs[:, None] * ge * MU[None, :], 1e-300))
    W = np.sum(WMU[None, :] * WQ(gm, a0), 1) / 2
    dW = np.sum(WMU[None, :] * 2 * gm * (nu(gm / a0) - 1) * (-2 * gs[:, None] * (gs[:, None] - ge * MU[None, :]) / (r[:, None] * gm)), 1) / 2
    K = 2 * G_SI * MSUN * q / r ** 3 + T_HOST
    dK = -6 * G_SI * MSUN * q / r ** 4
    uu = (K / TS) ** N
    uK = N * uu / K
    uKK = N * (N - 1) * uu / K ** 2
    S1 = -uK / (1 + uu) ** 2
    S2 = -uKK / (1 + uu) ** 2 + 2 * uK ** 2 / (1 + uu) ** 3
    C = S1 * W / 3
    dC = (S2 * dK * W + S1 * dW) / 3
    return dC + 3 * C / r, gs


out, RES = [], {}


def P(s=""):
    print(s, flush=True)
    out.append(str(s))


RES["inputs"] = dict(n=N, Tstar=TS, Park=PARK, Hees=HEES, GCAS=GCAS, Nth=NTH,
                     note="cross term: chi -> chi/(1-u), key -> key/(1-u), overall Phi -> Phi/(1-u)^2 (cancels in ratios)")
RES["G1"] = {}

P("== Control: reproduce RGT1's G1 at u = 0 ==")
RG = {f: _grid(TS) for f in A0}
for f in A0:
    tA = tzz_template(f, 0.0, rgrid=RG[f])
    tB = tzz_sp(f, 0.0, rgrid=RG[f])
    qa = 1.5 * abs(tA) / PARK
    qb = 1.5 * abs(tB) / PARK
    tot = 1.5 * abs(tA + tB) / PARK
    RES["G1"][f] = dict(Tzz_template=tA, Tzz_sp=tB, template_park=qa, sp_park=qb, total_park=tot,
                        relation="ALIGNED" if np.sign(tA) == np.sign(tB) else "OPPOSED")
    P(f"  [{f}] T_zz template {tA:+.4e}, S' {tB:+.4e} s^-2; template {qa:.4f} x Park, S' {qb:.4f} x Park, "
      f"total {tot:.4f} x Park = {tot * PARK / HEES:.4f} x Hees")

REF = {"canonical": (0.657, 0.772, 1.428), "alt": (0.745, 0.857, 1.602)}
ctrl = {}
for f in A0:
    g = RES["G1"][f]
    for k, ref in zip(("template_park", "sp_park", "total_park"), REF[f]):
        ctrl[f + "_" + k] = abs(g[k] / ref - 1)
ok_ctrl = max(ctrl.values()) <= 0.02
P(f"  C_RGT1: max relative deviation from RGT1's stored (0.657/0.745, 0.772/0.857, 1.428/1.602) = "
  f"{max(ctrl.values()):.2e} (line 2 %) -> {'PASS' if ok_ctrl else 'FAIL'}")
RES["C_RGT1"] = dict(max_rel=max(ctrl.values()), pass_=bool(ok_ctrl), detail=ctrl)

P("\n== The cross term at the window's u values (arguments shifted by 1/(1-u)) ==")
US = [0.0, 1e-6, 5e-6, 1.25e-5, 1e-4, 1e-2]
RES["u_scan"] = {}
for f in A0:
    RES["u_scan"][f] = {}
    for u in US:
        tA = tzz_template(f, u, rgrid=RG[f])
        tB = tzz_sp(f, u, rgrid=RG[f])
        qa = 1.5 * abs(tA) / PARK
        qb = 1.5 * abs(tB) / PARK
        tot = 1.5 * abs(tA + tB) / PARK
        RES["u_scan"][f][f"{u:.3g}"] = dict(template=qa, sp=qb, total=tot)
        P(f"  [{f}] u = {u:.3g}: template {qa:.6f}, S' {qb:.6f}, total {tot:.6f} x Park")
    r0 = RES["u_scan"][f]["0"]
    r1 = RES["u_scan"][f]["1.25e-05"]
    P(f"  [{f}] change 0 -> 1.25e-5 (the window's top): total {r1['total'] - r0['total']:+.2e} x Park "
      f"({100 * (r1['total'] / r0['total'] - 1):+.2e} %)")
    RES["u_scan"][f]["delta_window"] = r1["total"] - r0["total"]

P("\n== Control C_SIGN: the S' sign flipped (RGT1's MUTATE) ==")
RES["C_SIGN"] = {}
for f in A0:
    tA = tzz_template(f, 0.0, rgrid=RG[f])
    tB = tzz_sp(f, 0.0, rgrid=RG[f])
    tot = 1.5 * abs(tA - tB) / PARK
    RES["C_SIGN"][f] = float(tot)
    P(f"  [{f}] S' opposed: total {tot:.4f} x Park (RGT1 MUTATE stores 0.115 / 0.113) -> "
      f"{'PASS' if abs(tot / (0.115 if f == 'canonical' else 0.113) - 1) < 0.02 else 'FAIL'}")

P("\n== What u would be needed for total <= 1 x Park (arguments shifted by 1/(1-u)) ==")
RES["u_required"] = {}
for f in A0:
    ug = np.linspace(-0.9, 0.9, 37)
    vg = np.array([1.5 * abs(tzz_template(f, x, rgrid=RG[f]) + tzz_sp(f, x, rgrid=RG[f])) / PARK for x in ug])
    roots = []
    for i in range(ug.size - 1):
        if (vg[i] - 1) * (vg[i + 1] - 1) < 0:
            roots.append(float(brentq(lambda x: 1.5 * abs(tzz_template(f, x, rgrid=RG[f]) + tzz_sp(f, x, rgrid=RG[f])) / PARK - 1, ug[i], ug[i + 1])))
    RES["u_required"][f] = dict(roots=roots, min_total=float(vg.min()), u_at_min=float(ug[int(np.argmin(vg))]),
                                curve=[[float(a), float(b)] for a, b in zip(ug, vg)],
                                total_at={str(x): float(1.5 * abs(tzz_template(f, x, rgrid=RG[f]) + tzz_sp(f, x, rgrid=RG[f])) / PARK) for x in (-0.5, -0.2, -0.1, 0.0, 0.1, 0.2, 0.3, 0.5, 0.8)})
    P(f"  [{f}] roots of total = 1: {['%.4f' % r for r in roots]};  min total {vg.min():.4f} at u {ug[int(np.argmin(vg))]:+.3f}")
    P(f"        total at u = -0.5, -0.2, -0.1, 0, 0.1, 0.2, 0.3, 0.5, 0.8: " +
      ", ".join(f"{RES['u_required'][f]['total_at'][str(x)]:.4f}" for x in (-0.5, -0.2, -0.1, 0.0, 0.1, 0.2, 0.3, 0.5, 0.8)))

P("\n== The u(x) that would cancel the S' term exactly (Sun) ==")
RES["u_profile_sun"] = {}
for f in A0:
    rr = np.geomspace(300 * AU, 3e5 * AU, 1201)
    acc, gs = sp_profile(f, 0.0, rr)
    ureq = -acc / (2 * gs)
    sel = (rr > 1e3 * AU) & (rr < 1e5 * AU)
    a_ = np.abs(ureq[sel])
    RES["u_profile_sun"][f] = dict(u_min=float(ureq[sel].min()), u_max=float(ureq[sel].max()),
                                   u_median=float(np.median(ureq[sel])),
                                   u_at_1e4AU=float(np.interp(1e4 * AU, rr, ureq)),
                                   u_at_2e3AU=float(np.interp(2e3 * AU, rr, ureq)),
                                   spread_dex=float(np.log10(a_.max() / a_.min())))
    P(f"  [{f}] u_req(r) over 1e3-1e5 AU: min {ureq[sel].min():+.4e}, median {np.median(ureq[sel]):+.4e}, "
      f"max {ureq[sel].max():+.4e}; spread {np.log10(a_.max() / a_.min()):.2f} dex; "
      f"u_req(2e3 AU) {np.interp(2e3 * AU, rr, ureq):+.4e}, u_req(1e4 AU) {np.interp(1e4 * AU, rr, ureq):+.4e}")

P("\n== Wide binary: the S' l=0 push and the u it would need ==")
RES["binary"] = {}
RGT1_STORED = [-0.02, -0.60, -3.3, -9.5]       # RGT1 RESULT, 1.5 Msun pair, canonical
for f in A0:
    rows = {"RGT1_stored": dict(zip(("5", "12", "20", "30"),
                                    [dict(push_over_gN=v, u_needed=-v / 2) for v in RGT1_STORED]))}
    # this lane's own integral: 1 M_sun point mass (normalisation cross-check) and the pair convention M = 1.5, r3d = r/1.3
    for tag, Mfac, rfac in (("M1", 1.0, 1.0), ("pair_1.5Msun_r3d", 1.5, 1.3)):
        rows[tag] = {}
        for rk in (5.0, 12.0, 20.0, 30.0):
            rr = np.array([rk * 1e3 * AU / rfac])
            acc, gs = sp_profile(f, 0.0, rr, Mfac)
            rows[tag][f"{rk:g}"] = dict(push_over_gN=float(acc[0] / gs[0]), u_needed=float(-acc[0] / (2 * gs[0])),
                                        gamma_carrier=float(1.0 + acc[0] / gs[0]))
        rows[tag + "_u1.25e-5"] = {}
        for rk in (5.0, 12.0, 20.0, 30.0):
            rr = np.array([rk * 1e3 * AU / rfac])
            acc, gs = sp_profile(f, 1.25e-5, rr, Mfac)
            rows[tag + "_u1.25e-5"][f"{rk:g}"] = dict(push_over_gN=float(acc[0] / gs[0]))
    RES["binary"][f] = rows
    P(f"  [{f}] RGT1 stored S' push / g_N at 5, 12, 20, 30 kAU: " +
      ", ".join(f"{v:+.4f}" for v in RGT1_STORED) + "; u needed: " +
      ", ".join(f"{(-v / 2):+.4f}" for v in RGT1_STORED))
    for tag in ("M1", "pair_1.5Msun_r3d"):
        P(f"        this lane, {tag}: " + ", ".join(f"{rows[tag][str(k)]['push_over_gN']:+.4f}" for k in (5, 12, 20, 30)) +
          "; u needed: " + ", ".join(f"{rows[tag][str(k)]['u_needed']:+.4f}" for k in (5, 12, 20, 30)))
        P(f"        with the cross term at u = 1.25e-5: " +
          ", ".join(f"{rows[tag + '_u1.25e-5'][str(k)]['push_over_gN']:+.6f}" for k in (5, 12, 20, 30)))

json.dump(RES, open(os.path.join(HERE, "sef3_sun.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "sef3_sun.out"), "w").write("\n".join(out) + "\n")
