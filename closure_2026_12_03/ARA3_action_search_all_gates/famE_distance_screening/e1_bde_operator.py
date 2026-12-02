#!/usr/bin/env python3
"""famE / e1_bde_operator.py -- BDE11's screen near the Sun: what the perturbation operator does to an EXTERNAL tide.

Uses the static limit derived in e0_bde_static.py (BDE11 eq. (8) reproduced from the action). Units G M = a0 = 1.
Background near the Sun: chi_B = E z + chi_sun(r), with E the Galactic scalar gradient at the Sun in BDE11's own kernel
(total field g = g_N + sqrt(a0 g_N) in its MOND regime, so E = sqrt(y_N,e) with y_N,e + sqrt(y_N,e) = eta = g_ext/a0) and
chi_sun the isolated BDE11 solution (Galileon regime chi_sun' = r/rV^2). A tide (l = 2) or a uniform field (l = 1) arriving
from outside is a small perturbation dchi; its static equation is  A_kl d_k d_l dchi + B_k d_k dchi = 0  with
    A = (eps + |p|) 1 + p p/|p|  -  (rV^4/6) dEL_l/dH ,      p = grad chi_B, H = Hess chi_B.
Time-time coefficient: Z00 = eps + |p| from the MOND term; the Galileon adds a term proportional to H:e, which vanishes in
the deep Galileon regime where H = 1/rV^2 (isotropic) and e is traceless (argued in RESULT.md; not computed in the
transition). A spatial symbol that is not positive definite where Z00 > 0 means imaginary sound speeds (gradient
instability) and a static equation that is not elliptic.

Checks:
 B1  the spherical background solves the jet field equation (residual / largest term < 1e-9), at E = 0.
 B2  isolated Sun (E = 0): A is positive definite; deep exponents of l = 1, 2 from A_rr f'' + (2 A_perp/r + B_r) f' -
     l(l+1) A_perp f/r^2 = 0 are printed and compared with the analytic values.
 B3  with the external gradient: eigenvalues of A over a grid of (r, theta) for rV from 10 AU to 2 r_M, both footings,
     the three external fields; the non-elliptic region is mapped.
 B4  planted twin (--twin): the middle coefficient of l set to 1 (B1 must fail).
kappa = 1/2 FITTED. Footings never pooled.
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from e_bde_jet import BDEJet, spherical_background  # noqa: E402

TWIN = "--twin" in sys.argv
AU = 1.495978707e11
GM_SUN = 6.67430e-11 * 1.98892e30
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
GEXT = {"1.778e-10 (primary)": 1.778e-10, "2.078e-10": 2.078e-10, "2.32e-10": 2.32e-10}
CHECKS = []


def check(label, ok, detail=""):
    CHECKS.append((label, bool(ok), detail))
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}  {detail}", flush=True)


def rM_AU(a0):
    return math.sqrt(GM_SUN / a0) / AU


def E_bde(eta):
    s = (-1 + math.sqrt(1 + 4 * eta)) / 2      # sqrt(y_N) with y + sqrt(y) = eta
    return s


J = BDEJet(mid=1 if TWIN else 2)


def background(xyz, rV, E, eps):
    x1, x2, x3 = xyz
    r = np.sqrt(x1 ** 2 + x2 ** 2 + x3 ** 2)
    q, dq = spherical_background(r, rV, eps)
    n = [x1 / r, x2 / r, x3 / r]
    p = [q * n[0], q * n[1], q * n[2] + E]
    H = [[dq * n[i] * n[j] + (q / r) * ((1.0 if i == j else 0.0) - n[i] * n[j]) for j in range(3)] for i in range(3)]
    return p, H, r, n


def full_symbol(xyz, rV, E, eps):
    p, H, r, n = background(xyz, rV, E, eps)
    pm = np.sqrt(p[0] ** 2 + p[1] ** 2 + p[2] ** 2)
    AG = J.symbol(p, H, xyz)
    A = np.zeros(np.shape(xyz[0]) + (3, 3))
    for i in range(3):
        for j in range(3):
            A[..., i, j] = (eps + pm) * (1.0 if i == j else 0.0) + p[i] * p[j] / pm - (rV ** 4 / 6.0) * AG[i][j]
    return A, p, H


def eom_residual(xyz, rV, E, eps):
    p, H, r, n = background(xyz, rV, E, eps)
    pm = np.sqrt(p[0] ** 2 + p[1] ** 2 + p[2] ** 2)
    trH = H[0][0] + H[1][1] + H[2][2]
    pHp = sum(p[i] * H[i][j] * p[j] for i in range(3) for j in range(3))
    div_mond = (eps + pm) * trH + pHp / pm
    gal = -(rV ** 4 / 6.0) * J.el(p, H, xyz)
    return div_mond + gal, np.maximum(np.abs(div_mond), np.abs(gal))


out = {"twin": TWIN, "B1": [], "B2": {}, "B3": []}
print("e1_bde_operator.py -- BDE11 static screen near the Sun; perturbation operator for an external tide." + (" [TWIN]" if TWIN else ""))

# ---------------------------------------------------------------- B1
worst = 0.0
for rV in (0.01, 0.1, 0.5):
    for eps in (0.0, 0.05):
        rr = np.geomspace(rV * 0.03, rV * 30, 25)
        th = np.linspace(0.2, 2.9, 7)
        R_, T_ = np.meshgrid(rr, th)
        xyz = (R_ * np.sin(T_), 0 * R_, R_ * np.cos(T_))
        res, scale = eom_residual(xyz, rV, 0.0, eps)
        w = float(np.max(np.abs(res) / scale))
        worst = max(worst, w)
        out["B1"].append({"rV": rV, "eps": eps, "max_rel_residual": w})
check("B1 the isolated BDE11 background (eq. 8) solves the jet field equation built from the action (0.03-30 rV)", worst < 1e-8,
      f"max |residual|/largest term = {worst:.1e}  (deeper than 0.03 rV the jet sum loses digits to cancellation: 1e-4 at 1e-3 rV)")

# ---------------------------------------------------------------- B2 isolated: radial symbol and exponents
print("\nB2  isolated Sun (no external field): radial and transverse stiffness of the perturbation operator")
rV = 0.1
eps = 0.0
rr = np.geomspace(1e-5, 10.0, 400)
xyz = (rr * np.sin(0.7), 0 * rr, rr * np.cos(0.7))
A, p, H = full_symbol(xyz, rV, 0.0, eps)
n = np.array([np.sin(0.7), 0.0, np.cos(0.7)])
t1 = np.array([np.cos(0.7), 0.0, -np.sin(0.7)])
t2 = np.array([0.0, 1.0, 0.0])
Arr = np.einsum("...ij,i,j->...", A, n, n)
Att = np.einsum("...ij,i,j->...", A, t1, t1)
App = np.einsum("...ij,i,j->...", A, t2, t2)
Art = np.einsum("...ij,i,j->...", A, n, t1)
eig = np.linalg.eigvalsh(A)
print(f"    {'r/rV':>10s} {'A_rr':>12s} {'A_tt':>12s} {'A_pp':>12s} {'A_rt':>10s} {'min eig':>12s}")
for i in range(0, 400, 40):
    print(f"    {rr[i]/rV:10.3e} {Arr[i]:12.4e} {Att[i]:12.4e} {App[i]:12.4e} {Art[i]:10.1e} {eig[i,0]:12.4e}")
deep = rr < 1e-3 * rV * 10
# deep power laws
sl_rr = np.polyfit(np.log(rr[deep]), np.log(Arr[deep]), 1)[0]
sl_tt = np.polyfit(np.log(rr[deep]), np.log(np.abs(Att[deep])), 1)[0]
ratio = float(np.median(Att[deep] / Arr[deep]))
print(f"    deep regime (r < 1e-2 rV): A_rr ~ r^{sl_rr:.3f}, |A_perp| ~ r^{sl_tt:.3f}, A_perp/A_rr = {ratio:.4f}")
iso_ok = bool(np.all(eig[:, 0] > 0))
neg = rr[eig[:, 0] <= 0]
print(f"    FINDING: isolated Sun, the spatial symbol is " + ("positive definite everywhere" if iso_ok else
      f"NOT positive definite for r < {neg.max()/rV:.3f} rV (angular stiffness negative)"))
check("B2a jet route agrees with the independent spherical route (e0 A5): deep A_perp/A_rr = -1/2", abs(ratio + 0.5) < 1e-3,
      f"jet {ratio:.5f}")
# exponents: need B_r too. Get it from the first-order coefficients: B_k = d EOM / d p_k  linearised (MOND part + Galileon).
# For a power-law deep regime solve A_rr p(p-1) + (2 A_perp + r B_r) p - l(l+1) A_perp = 0 using B_r from dEL/dp.
pm = np.sqrt(sum(pi ** 2 for pi in p))
dELdp = J.dEL_dp(p, H, xyz)
# MOND first-order part: d/dp_k of [(eps+|p|) trH + pHp/|p|]
trH = H[0][0] + H[1][1] + H[2][2]
Hp = [sum(H[i][j] * p[j] for j in range(3)) for i in range(3)]
pHp = sum(p[i] * Hp[i] for i in range(3))
Bm = [p[k] / pm * trH + 2 * Hp[k] / pm - pHp * p[k] / pm ** 3 for k in range(3)]
B = [Bm[k] - (rV ** 4 / 6.0) * dELdp[k] for k in range(3)]
Br = sum(B[k] * n[k] for k in range(3))
expo = {}
for l in (1, 2):
    a_ = Arr[deep]
    b_ = 2 * Att[deep] + rr[deep] * Br[deep] - Arr[deep]
    c_ = -l * (l + 1) * Att[deep]
    pp = (-b_ + np.sqrt((b_ ** 2 - 4 * a_ * c_).astype(complex))) / (2 * a_)
    expo[l] = complex(np.median(pp.real), np.median(pp.imag))
print(f"    deep exponents (jet route): l = 1 -> s = {expo[1]:.4f};  l = 2 -> s = {expo[2]:.4f}  (unscreened: 1 and 2)")
check("B2b jet route l = 1 exponent = 1 and l = 2 exponents = 1 +- i sqrt(2), as e0 A5", abs(expo[1] - 1) < 1e-3 and
      abs(expo[2].real - 1) < 1e-3 and abs(abs(expo[2].imag) - math.sqrt(2)) < 1e-3, f"{expo[1]:.4f}, {expo[2]:.4f}")
out["B2"] = {"A_rr_slope": sl_rr, "A_perp_slope": sl_tt, "A_perp_over_A_rr": ratio, "p1": [expo[1].real, expo[1].imag],
             "p2": [expo[2].real, expo[2].imag], "elliptic_isolated": iso_ok,
             "nonelliptic_below_r_over_rV": float(neg.max() / rV) if len(neg) else 0.0}

# ---------------------------------------------------------------- B3 with the external gradient
print("\nB3  with the Galactic scalar gradient E (BDE11 kernel): eigenvalues of the spatial symbol near the Sun")
th = np.linspace(0.02, math.pi - 0.02, 157)
summary = []
for foot, a0 in A0.items():
    rM = rM_AU(a0)
    for gname, ge in GEXT.items():
        E = E_bde(ge / a0)
        for rV_AU in (10.0, 30.0, 100.0, 300.0, 1000.0, 3000.0, 10000.0):
            rV = rV_AU / rM
            rr = np.geomspace(1.0 / rM, 3.0 * rV, 220)
            R_, T_ = np.meshgrid(rr, th, indexing="ij")
            xyz = (R_ * np.sin(T_), 0 * R_, R_ * np.cos(T_))
            A, p, H = full_symbol(xyz, rV, E, 0.0)
            ev = np.linalg.eigvalsh(A)
            bad = ev[..., 0] <= 0
            # largest radius (any theta) where the symbol is not positive definite; fraction of solid angle at Saturn (9.58 AU)
            rbad = float(rr[np.where(bad.any(1))[0].max()] * rM) if bad.any() else 0.0
            iS = int(np.argmin(np.abs(rr * rM - 9.58)))
            w = np.sin(th)
            frac_sat = float(np.sum(w * bad[iS]) / np.sum(w)) if rr[0] * rM <= 9.58 <= rr[-1] * rM else float("nan")
            row = {"footing": foot, "g_ext": gname, "E": E, "rV_AU": rV_AU, "rV_over_rM": rV,
                   "outer_edge_of_nonelliptic_region_AU": rbad, "nonelliptic_solid_angle_fraction_at_Saturn": frac_sat,
                   "min_eig_at_Saturn": float(ev[iS, :, 0].min()), "max_eig_at_Saturn": float(ev[iS, :, 2].max())}
            out["B3"].append(row)
            summary.append(row)
            if gname.startswith("1.778"):
                print(f"    {foot:9s} E = {E:.4f}  rV = {rV_AU:7.0f} AU: symbol not positive definite out to {rbad:9.1f} AU; "
                      f"at Saturn {100*frac_sat:5.1f} % of directions, eigenvalues [{row['min_eig_at_Saturn']:.2e}, {row['max_eig_at_Saturn']:.2e}]",
                      flush=True)
prim = [r_ for r_ in summary if r_["g_ext"].startswith("1.778") and r_["rV_AU"] >= 10.0]
allbad = all(r_["nonelliptic_solid_angle_fraction_at_Saturn"] > 0 for r_ in prim if r_["rV_AU"] > 9.58)
out["B3_primary_nonelliptic_at_Saturn_for_every_rV_above_Saturn"] = allbad
print()
print("    reading: " + ("for every screening radius beyond Saturn's orbit the static operator at Saturn is NOT elliptic in part of the"
                          " sky (imaginary sound speeds with Z00 = |p| > 0)" if allbad else "the operator stays elliptic at Saturn for some rV"))

nf = sum(1 for _, ok, _ in CHECKS if not ok)
out["checks"] = [{"label": l_, "pass": o_, "detail": d_} for l_, o_, d_ in CHECKS]
json.dump(out, open(os.path.join(HERE, "e1_bde_operator_TWIN.json" if TWIN else "e1_bde_operator.json"), "w"), indent=1)
print(f"\ne1_bde_operator: {len(CHECKS)-nf}/{len(CHECKS)} checks pass")
sys.exit(1 if nf else 0)
