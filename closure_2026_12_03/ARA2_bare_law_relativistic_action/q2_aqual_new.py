#!/usr/bin/env python3
"""ARA2 -- NEW axisymmetric AQUAL solver for the Solar-System external-field quadrupole Q2 of Arm A's kernel.

The Gaia DR4 wide-binary fit carried NO registered label when this was written; this script does not use it.
kappa = 1/2 FITTED. Footings never pooled.

Problem (units G M_sun = a0 = 1, so lengths are in r_M = sqrt(G M_sun / a0)):
    div[ mu(|grad Phi|) grad Phi ] = 4 pi delta^3(x),    grad Phi -> -eta zhat at infinity  (g = -grad Phi -> +eta zhat)
with mu the AQUAL form of nu_RAR: x mu(x) = y, mu = 1 - exp(-sqrt y)  <=>  x = [ln(1 - mu)]^2 / mu.

Written independently of the record's solver (qwen_claude_field_theory/theory_2026/aqual_solver_2026.py), with other
choices on purpose: Phi = -1/r + u; finite volumes on (s = ln r, theta) with mu evaluated from gradients AT the faces;
an inner boundary at r_in = 0.01 r_M (where 1 - mu < 1e-40) through an exact Dirichlet-to-Neumann map for a regular
harmonic interior, mode by mode in Legendre polynomials; an outer Dirichlet boundary carrying the point mass's
LINEARISED external-field response  -1 / (mu_e sqrt(1+L_e) sqrt(rho^2 + z^2/(1+L_e)));  Picard iteration with a
sparse direct solve. Q2: u near the Sun is harmonic, u = c0 + c1 r P1 + c2 r^2 P2 + ...; q_zz = d^2u/dz^2 = 2 c2
(in a0 / r_M), and Q2 = (3/2) q_zz a0^(3/2) / sqrt(G M_sun) [s^-2] (anomalous potential 1/2 Q_ij x^i x^j with
Q_ij = Q2 (e_i e_j - delta_ij/3)).

Usage: python3 q2_aqual_new.py [--twin-T3]   (T3 drops the mu' term of the outer linear response, see FROZEN_CRITERIA 4)
"""
import json
import math
import os
import sys
import time

import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spl
from numpy.polynomial import legendre as npleg

HERE = os.path.dirname(os.path.abspath(__file__))
TWIN_T3 = "--twin-T3" in sys.argv
TWIN_T3B = "--twin-T3b" in sys.argv   # DEPARTURES.md D1: |grad Phi| from its radial component only (planted inside the operator)

# ------------------------------------------------------------------ SI inputs (the record's values)
G_SI = 6.67430e-11
M_SUN = 1.98892e30            # the record's f24 value; GM_sun = 1.3275e20
GM_SUN = G_SI * M_SUN
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
GEXT = {"prereg primary 1.778e-10": 1.778e-10, "prereg alt convention 2.078e-10": 2.078e-10,
        "record total field 2.32e-10": 2.32e-10}
PARK_2S, HEES_2S = 5.2e-27, 9.0e-27

# ------------------------------------------------------------------ kernel
def mu_of_x(x):
    """AQUAL mu for nu_RAR, by bisection on the closed form x(mu) = [ln(1-mu)]^2/mu (vectorised)."""
    x = np.asarray(x, float)
    out = np.ones_like(x)
    small = x < 1e-12
    out[small] = x[small]
    big = x > 4.0e3            # 1 - mu = exp(-sqrt(x mu)) < exp(-63): mu = 1 to double precision
    m = ~(small | big)
    xm = x[m]
    lo = np.zeros_like(xm) + 1e-300
    hi = np.ones_like(xm) * (1 - 1e-16)
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        f = np.log1p(-mid) ** 2 / mid - xm      # decreasing in mu? x(mu) increases with mu; f increasing
        lo = np.where(f < 0, mid, lo)
        hi = np.where(f >= 0, mid, hi)
    out[m] = 0.5 * (lo + hi)
    return out


def mu_simple(x):
    x = np.asarray(x, float)
    return x / (1 + x)


def mu_newton(x):
    return np.ones_like(np.asarray(x, float))


def dlnmu_dlnx(mufun, x, h=1e-5):
    return (math.log(float(mufun(np.array([x * (1 + h)]))[0])) - math.log(float(mufun(np.array([x * (1 - h)]))[0]))) / (
        math.log(1 + h) - math.log(1 - h))


# ------------------------------------------------------------------ grid
class Grid:
    def __init__(self, rin=0.01, rout=1000.0, ns=300, nt=96, lmax=24):
        self.sf = np.linspace(math.log(rin), math.log(rout), ns + 1)   # radial faces in s
        self.s = 0.5 * (self.sf[1:] + self.sf[:-1])
        self.ds = self.sf[1] - self.sf[0]
        self.r, self.rf = np.exp(self.s), np.exp(self.sf)
        self.tf = np.linspace(0, math.pi, nt + 1)                         # theta faces
        self.cf = np.cos(self.tf)
        self.t = 0.5 * (self.tf[1:] + self.tf[:-1])
        self.c = np.cos(self.t)
        self.vol_c = self.cf[:-1] - self.cf[1:]                           # cell extent in c = cos(theta)
        self.ns, self.nt, self.lmax = ns, nt, lmax
        # Legendre tools on the cells: P[l, j], then Gram-Schmidt under the discrete inner product sum_j vol_c[j] f_j g_j,
        # so that constants and lower modes leak into no higher mode exactly (Pt[l] = P_l made discretely orthogonal,
        # normalised so that Pt[l] -> P_l as the grid is refined)
        self.P = np.array([npleg.legval(self.c, [0] * l + [1]) for l in range(lmax + 1)])
        w = self.vol_c
        Pt = []
        for l in range(lmax + 1):
            v = self.P[l].copy()
            for q in Pt:
                v -= (np.sum(w * v * q) / np.sum(w * q * q)) * q
            v *= math.sqrt((2.0 / (2 * l + 1)) / np.sum(w * v * v))
            Pt.append(v)
        self.Pt = np.array(Pt)


def face_mu(Gd, u, mufun):
    """mu at radial faces (ns-1 interior, nt) and theta faces (ns, nt-1), from |grad Phi| evaluated at the faces."""
    r, c = Gd.r[:, None], Gd.c[None, :]
    phi = -1.0 / r + u
    # radial faces between i and i+1
    rf = Gd.rf[1:-1][:, None]
    dphi_ds = (phi[1:, :] - phi[:-1, :]) / Gd.ds
    # theta derivative at radial faces: average of centred theta differences of the two cells
    dphi_dt = np.gradient(phi, Gd.t, axis=1)
    dphi_dt_f = 0.5 * (dphi_dt[1:, :] + dphi_dt[:-1, :])
    gmag_r = np.sqrt((dphi_ds / rf) ** 2 + (0.0 if TWIN_T3B else 1.0) * (dphi_dt_f / rf) ** 2)
    # theta faces between j and j+1
    dphi_dtheta = (phi[:, 1:] - phi[:, :-1]) / (Gd.t[1] - Gd.t[0])
    dphi_dsc = np.gradient(phi, Gd.s, axis=0)
    dphi_ds_f = 0.5 * (dphi_dsc[:, 1:] + dphi_dsc[:, :-1])
    gmag_t = np.sqrt((dphi_ds_f / r) ** 2 + (0.0 if TWIN_T3B else 1.0) * (dphi_dtheta / r) ** 2)
    return mufun(np.maximum(gmag_r, 1e-300)), mufun(np.maximum(gmag_t, 1e-300))


def outer_values(Gd, eta, mufun, twin=False):
    mu_e = float(mufun(np.array([eta]))[0])
    L_e = 0.0 if twin else dlnmu_dlnx(mufun, eta)
    R = Gd.rf[-1]
    c = Gd.c
    rho2, z2 = R * R * (1 - c * c), (R * c) ** 2
    phi1 = -1.0 / (mu_e * math.sqrt(1 + L_e) * np.sqrt(rho2 + z2 / (1 + L_e)))
    phi_out = -eta * R * c + phi1
    return phi_out + 1.0 / R, mu_e, L_e     # u = Phi + 1/r at the outer face


def dtn_matrix(Gd):
    """Inner boundary: u regular harmonic for r < r_in. Returns M with (du/ds)_face = M u_face, from Legendre modes."""
    w = Gd.vol_c
    proj = np.array([(2 * l + 1) / 2.0 * Gd.Pt[l] * w for l in range(Gd.lmax + 1)])  # u_l = proj[l] . u (exact discrete)
    M = sum(l * np.outer(Gd.Pt[l], proj[l]) for l in range(Gd.lmax + 1))
    return M


def assemble(Gd, mur, mut, u_out, M, mu_out):
    ns, nt = Gd.ns, Gd.nt
    N = ns * nt
    idx = lambda i, j: i * nt + j
    rows, cols, vals = [], [], []
    rhs = np.zeros(N)
    dth = Gd.t[1] - Gd.t[0]
    # radial face weight (between i, i+1): r_f mu_f * (area in c) / ds       [flux of r mu dPhi/ds, s-direction]
    Ar = Gd.rf[1:-1][:, None] * mur * Gd.vol_c[None, :] / Gd.ds
    # theta face weight (between j, j+1): r_i * (1 - c_f^2) mu_f * ds / dc_centres ; use dPhi/dc = dPhi/dtheta / (-sin)
    sinf = np.sin(Gd.tf[1:-1])
    # flux in c: r (1-c^2) mu dPhi/dc * ds ; dPhi/dc = (u_{j+1}-u_j)/(c_{j+1}-c_j)
    dc = Gd.c[1:] - Gd.c[:-1]                      # negative (c decreases with theta)
    Bt = Gd.r[:, None] * (sinf ** 2)[None, :] * mut * Gd.ds / dc[None, :]
    for i in range(ns):
        for j in range(nt):
            k = idx(i, j)
            diag = 0.0
            # radial: outward face i+1/2
            if i < ns - 1:
                a = Ar[i, j]
                rows += [k]; cols += [idx(i + 1, j)]; vals += [a]; diag -= a
                # Phi = -1/r + u: the -1/r part gives r_f mu_f * (1/r_f) = mu_f (times area), a known flux
                rhs[k] -= mur[i, j] * Gd.vol_c[j]
            else:
                # outer face: Dirichlet u_out at r_out, half-cell distance
                a = Gd.rf[-1] * mu_out * Gd.vol_c[j] / (0.5 * Gd.ds)
                diag -= a
                rhs[k] -= a * u_out[j]
                rhs[k] -= mu_out * Gd.vol_c[j]
            if i > 0:
                a = Ar[i - 1, j]
                rows += [k]; cols += [idx(i - 1, j)]; vals += [a]; diag -= a
                rhs[k] += mur[i - 1, j] * Gd.vol_c[j]
            # theta faces: flux F = r(1-c^2) mu dPhi/dc ds, oriented in +c; cell balance is F(c_top) - F(c_bottom)
            if j > 0:          # face between j-1 and j (higher c side of cell j)
                b = -Bt[i, j - 1]
                rows += [k]; cols += [idx(i, j - 1)]; vals += [b]; diag -= b
            if j < nt - 1:     # face between j and j+1 (lower c side of cell j)
                b = -Bt[i, j]
                rows += [k]; cols += [idx(i, j + 1)]; vals += [b]; diag -= b
            rows += [k]; cols += [k]; vals += [diag]
    A = sps.csr_matrix((vals, (rows, cols)), shape=(N, N)).tolil()
    # inner face (i = 0): flux out of cell through inner face = -(r mu dPhi/ds)_in * area, mu = 1 there.
    # (dPhi/ds)_in = 1/r_in * r_in ... with Phi = -1/r + u: r dPhi/dr = 1/r + du/ds/... in s: dPhi/ds = 1/r + du/ds
    # r_in * (dPhi/dr) = dPhi/ds; flux_s = r * mu * dPhi/ds * (1/r)?  -- see note below.
    # In the s-formulation the radial flux is r * mu * dPhi/ds (from r^3 div = d_s(r mu Phi_s) + ...).
    # Inner face: r_in * (1/r_in + (du/ds)_face) = 1 + r_in (du/ds)_face.
    # u_face = u_0 - (ds/2)(du/ds)_face  and  (du/ds)_face = M u_face  ->  u_face = (I + ds/2 M)^-1 u_0
    rin = Gd.rf[0]
    Kmat = M @ np.linalg.inv(np.eye(nt) + 0.5 * Gd.ds * M)            # (du/ds)_face = Kmat u_0
    for j in range(nt):
        k = idx(0, j)
        # cell 0 balance: + (outer-face flux) - (inner-face flux) = 0 ; inner-face flux = [1 + rin*(Kmat u_0)_j] * area
        rhs[k] += 1.0 * Gd.vol_c[j]
        for jj in range(nt):
            A[k, idx(0, jj)] = A[k, idx(0, jj)] - rin * Kmat[j, jj] * Gd.vol_c[j]
    return A.tocsr(), rhs


def solve(Gd, mufun, eta, tol=1e-10, itmax=200, relax=0.7, twin=False, verbose=False):
    u_out, mu_e, L_e = outer_values(Gd, eta, mufun, twin)
    M = dtn_matrix(Gd)
    r, c = Gd.r[:, None], Gd.c[None, :]
    u = -eta * r * c + 0.0 * r       # start from the external field
    du = 1.0
    for it in range(itmax):
        mur, mut = face_mu(Gd, u, mufun)
        A, rhs = assemble(Gd, mur, mut, u_out, M, mu_e)
        unew = spl.spsolve(A, rhs).reshape(Gd.ns, Gd.nt)
        du = np.max(np.abs(unew - u)) / max(1.0, np.max(np.abs(unew)))
        u = (1 - relax) * u + relax * unew
        if verbose:
            print(f"    it {it:3d} rel change {du:.2e}", flush=True)
        if du < tol:
            break
    return u, it, du, mu_e, L_e


def quadrupole(Gd, u, rfit=(0.012, 0.05)):
    sel = (Gd.r > rfit[0]) & (Gd.r < rfit[1])
    rr = Gd.r[sel]
    a2 = 2.5 * (u[sel, :] * Gd.Pt[2][None, :] * Gd.vol_c[None, :]).sum(1)
    c2, icpt = np.polyfit(rr ** 2, a2, 1)
    # harmonic check: (a2 - intercept) / r^2 constant across the fit range
    spread = float(np.max(np.abs((a2 - icpt) / rr ** 2 / c2 - 1)))
    return 2.0 * c2, spread


def q2_si(qzz, a0):
    return 1.5 * qzz * a0 ** 1.5 / math.sqrt(GM_SUN)


def main():
    t0 = time.time()
    out = {"twin_T3": TWIN_T3, "twin_T3b": TWIN_T3B, "rows": [], "controls": {}}
    print("ARA2 q2_aqual_new.py -- NEW AQUAL solver; the DR4 wide-binary fit carried no registered label; not used here.")
    Gd = Grid()
    checks = []

    # control 1: Newton (mu = 1) -> q_zz = 0
    u, it, du, _, _ = solve(Gd, mu_newton, 2.0, twin=TWIN_T3)
    q0, sp0 = quadrupole(Gd, u)
    ok1 = abs(q0) < 1e-6
    checks.append(("C1 Newton (mu = 1) gives q_zz = 0 to 1e-6", ok1, f"q_zz = {q0:.2e}"))
    out["controls"]["newton_qzz"] = q0

    # control 2: the record's f24 values at eta = 2.479 (canonical, total field 2.32e-10)
    u, it, du, mu_e, L_e = solve(Gd, mu_of_x, 2.479, twin=TWIN_T3)
    q_f24, sp = quadrupole(Gd, u)
    rel = abs(abs(q_f24) / 0.3398 - 1)
    ok2 = rel < 0.03
    checks.append(("C2 reproduces f24's AQUAL |q_zz| = 0.3398 at eta = 2.479 within 3 %", ok2,
                   f"|q_zz| = {abs(q_f24):.4f} ({rel*100:.2f} %), {it} it, change {du:.1e}, harmonic spread {sp:.1e}"))
    out["controls"]["f24_eta2479_qzz"] = q_f24

    # control 3: half resolution
    Gh = Grid(ns=150, nt=48, lmax=16)
    uh, ith, duh, _, _ = solve(Gh, mu_of_x, 2.479, twin=TWIN_T3)
    qh, _ = quadrupole(Gh, uh)
    relh = abs(qh / q_f24 - 1)
    ok3 = relh < 0.02
    checks.append(("C3 half resolution within 2 %", ok3, f"half {abs(qh):.4f} vs full {abs(q_f24):.4f} ({relh*100:.2f} %)"))
    out["controls"]["half_res_qzz"] = qh

    # control 4: outer boundary at 3x the radius
    Go = Grid(rout=3000.0, ns=330)
    uo, _, _, _, _ = solve(Go, mu_of_x, 2.479, twin=TWIN_T3)
    qo, _ = quadrupole(Go, uo)
    relo = abs(qo / q_f24 - 1)
    checks.append(("C4 outer boundary 1000 -> 3000 r_M moves q_zz by < 1 %", relo < 0.01, f"{abs(qo):.4f} ({relo*100:.2f} %)"))

    # production
    print()
    print(f"{'footing':10s} {'external field':32s} {'eta':>7s} {'|q_zz|':>8s} {'|Q2| s^-2':>11s} {'/Park2s':>8s} {'/Hees2s':>8s}")
    for f, a0 in A0.items():
        for name, ge in GEXT.items():
            eta = ge / a0
            u, it, du, mu_e, L_e = solve(Gd, mu_of_x, eta, twin=TWIN_T3)
            qzz, sp = quadrupole(Gd, u)
            Q2 = q2_si(abs(qzz), a0)
            row = {"footing": f, "a0": a0, "g_ext_name": name, "g_ext": ge, "eta": eta, "qzz": qzz,
                   "Q2_abs_s-2": Q2, "over_park_2sigma": Q2 / PARK_2S, "over_hees_2sigma": Q2 / HEES_2S,
                   "iterations": it, "last_change": du, "harmonic_spread": sp, "mu_e": mu_e, "L_e": L_e}
            out["rows"].append(row)
            print(f"{f:10s} {name:32s} {eta:7.4f} {abs(qzz):8.4f} {Q2:11.3e} {Q2/PARK_2S:8.2f} {Q2/HEES_2S:8.2f}"
                  f"   ({it} it, change {du:.0e}, spread {sp:.0e})", flush=True)

    prim = [r for r in out["rows"] if r["g_ext"] == 1.778e-10]
    word = "PASSES" if all(r["Q2_abs_s-2"] <= PARK_2S for r in prim) else "FAILS"
    out["S3_word_primary_field"] = word
    print()
    for lab, ok, det in checks:
        print(f"  [{'PASS' if ok else 'FAIL'}] {lab}   ({det})")
    print(f"\nS3 (criteria rule: |Q2| <= 5.2e-27 on both footings at the primary field 1.778e-10): {word}")
    print(f"runtime {time.time()-t0:.0f} s")
    out["checks"] = [{"label": l, "pass": bool(o), "detail": d} for l, o, d in checks]
    name = "q2_aqual_new_TWIN_T3B.json" if TWIN_T3B else ("q2_aqual_new_TWIN_T3.json" if TWIN_T3 else "q2_aqual_new.json")
    json.dump(out, open(os.path.join(HERE, name), "w"), indent=1)
    allok = all(o for _, o, _ in checks)
    print("RESULT:", "controls PASS" if allok else "controls FAIL")
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main())
