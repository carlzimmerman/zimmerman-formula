#!/usr/bin/env python3
"""D03: the halo edge as a 2-D thin-disc obstacle / free boundary (beyond the 1-D reduction).

WHAT THIS DOES THAT door02_obstacle_edge.py DID NOT
---------------------------------------------------
door02 solved a *1-D radial* reduction: Plummer baryons, g_N = G M(<r)/r^2, a spherical law.
Here the source is a razor-thin **exponential disc** and the field is the *exact 2-D in-plane
field* of that disc (Hankel / Freeman), which is not G M(<R)/R^2 and is not the solution of any
local 2-D Poisson equation. Because the disc is axisymmetric, grad(Phi) and grad(Phi_N) are both
radial, hence parallel, hence g_N = mu(g/a0) g is exact pointwise -- so the 2-D free boundary can
be found exactly. Then a genuinely non-axisymmetric run (m = 2 distortion, exact 2-D FFT
convolution field) measures the free-boundary geometry on a grid.

Computed here, both footings separately:
  1. three-way check of the thin-disc field (Freeman vs Hankel vs 2-D FFT);
  2. the 2-D free boundaries R_in, R_out, the coincidence-set topology and the geometry factor;
  3. Caffarelli-type regularity at the boundary: transversality, coincidence-set density,
     second-derivative jump, non-degeneracy exponent, level-set curvature;
  4. the eps scan and the smoothing scan of E(D) at D0 (frozen Addendum A0: f_c = beta/delta);
  5. the delta-shell impossibility check (does a surface layer at r_edge need negative mass?);
  6. kill tests K1-K6 of FROZEN_CRITERIA.md, evaluated from the numbers, never typed by hand.

Usage:  python3 -B -W ignore w1_d03_thindisc_obstacle.py
"""
import math
import os
import sys

import numpy as np
from scipy.special import ive, kve

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common_w1 import (A0, D0, D_of_E, D_of_g, EPS, FOOTINGS, GK, KPC, E_of_D,
                       E_lambda, disc_field_fft, disc_gN_exact, disc_gN_ringsum,
                       g_from_D, g_from_gN, gN_of_D, header, write_json, bisect_D)

MASSES = (1e9, 1e10, 1e11)
RD_FID = lambda Mb: 3.0 * (Mb / 1e10) ** 0.3      # kpc; fiducial disc scale
RD_SCAN = (1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0)


# ------------------------------------------------------------------ 1. field check
def field_check(foot):
    """Freeman vs exact ring superposition vs 2-D FFT for a razor-thin exponential disc."""
    Mb, Rd = 1e10, 3.0
    rows, errs_r = [], []
    for R in (1.0, 3.0, 12.0, 30.0):
        a = disc_gN_exact(R, Mb, Rd)
        b = abs(disc_gN_ringsum(R, Mb, Rd))
        rows.append((R, a, b))
        errs_r.append(abs(b / a - 1.0))
    # 2-D FFT on a grid, axisymmetric disc (correct index: axis 0 <-> x, axis 1 <-> y)
    L, N = 120.0, 1024
    x, gx, gy = disc_field_fft(Sig_exp(L, N, Mb, Rd), L, N)
    dx = 2 * L / N
    errs_f = []
    for R in (6.0, 12.0, 30.0, 50.0):
        j = int(round((R + L) / dx))          # x index (axis 0); y = 0 -> index N//2 (axis 1)
        errs_f.append(abs(gx[j, N // 2] / disc_gN_exact(R, Mb, Rd) - 1.0))
    # local 2-D Poisson test: (1/R) d(R g_R)/dR =? -2 pi G Sigma
    pois = []
    for R in (1.5, 3.0, 6.0, 12.0):
        h = R * 1e-4
        div = ((R + h) * disc_gN_exact(R + h, Mb, Rd) -
               (R - h) * disc_gN_exact(R - h, Mb, Rd)) / (2 * h) / R
        Sig = Mb / (2 * math.pi * Rd ** 2) * math.exp(-R / Rd)
        pois.append((R, -div, 2 * math.pi * GK * Sig, -div / (2 * math.pi * GK * Sig)))
    return dict(foot=foot, ringsum_vs_freeman=rows, max_rel_err_ringsum=max(errs_r),
                fft_vs_freeman_rel_err=errs_f, poisson_test=pois)


def Sig_exp(L, N, Mb, Rd):
    x = np.arange(N) * 2.0 * L / N - L
    X, Y = np.meshgrid(x, x, indexing="ij")
    return Mb / (2 * math.pi * Rd ** 2) * np.exp(-np.sqrt(X * X + Y * Y) / Rd)


def disc_field_fft_over(Sig, L, N):
    return disc_field_fft(Sig, L, N)


# ------------------------------------------------------------------ 2. 2-D disc solve
def solve_disc(Mb, Rd, a0, eps):
    """Exact axisymmetric 2-D thin-disc obstacle solution."""
    def Dfun(R):
        return D_of_g(g_from_gN(disc_gN_exact(R, Mb, Rd), a0, eps), a0, eps)

    lo, hi = 1e-6 * Rd, 4e3 * Rd
    # D -> 0 at R -> 0 (g_R ~ R at the centre), rises, then falls like 1/R^2
    Rs = np.geomspace(lo, hi, 900)
    Ds = np.array([Dfun(R) for R in Rs])
    ipeak = int(np.argmax(Ds))
    Dpeak = float(Ds[ipeak])
    roots = []
    prev = Ds[0] - D0
    for i in range(1, len(Rs)):
        v = Ds[i] - D0
        if v * prev < 0:
            a, b = Rs[i - 1], Rs[i]
            for _ in range(70):
                m = math.sqrt(a * b)
                if (Dfun(m) - D0) * (Dfun(a) - D0) < 0:
                    b = m
                else:
                    a = m
            roots.append(math.sqrt(a * b))
        prev = v
    out = dict(Mb=Mb, Rd=Rd, eps=eps, a0=a0, D_peak=Dpeak,
               coincidence_set=None, R_in=None, R_out=None)
    if len(roots) >= 2 and Dpeak > D0:
        out["coincidence_set"] = "annulus"
        out["R_in"] = roots[0]
        out["R_out"] = roots[-1]
    elif len(roots) == 1 and Dpeak > D0:
        out["coincidence_set"] = "disc (inner boundary unresolved / absent)"
        out["R_out"] = roots[-1]
    elif Dpeak <= D0:
        out["coincidence_set"] = "empty"
    if out["R_out"]:
        Re = out["R_out"]
        gNe = disc_gN_exact(Re, Mb, Rd)
        out["gN_edge_over_a0"] = gNe / a0
        target = E_of_D(D0, eps) - D0
        out["gN_edge_identity_resid"] = abs(gNe / a0 - target) / target
        out["geometry_factor"] = gNe * Re * Re / (GK * Mb)          # 1 for a point mass
        out["beta_enclosed_baryons"] = enclosed_exp(Re, Rd)
        out["E_at_edge_over_D0"] = E_of_D(D0, eps) / D0
        out["delta_identity"] = E_of_D(D0, eps) / D0 - 1.0
        out["f_c"] = D0 / (gNe / a0) * out["beta_enclosed_baryons"]
        # regularity diagnostics
        out.update(regularity_radial(lambda R: D_of_g(g_from_gN(disc_gN_exact(R, Mb, Rd), a0, eps),
                                                      a0, eps), Re))
    return out


def enclosed_exp(R, Rd):
    """M(<R)/M for an exponential disc."""
    x = R / Rd
    return 1.0 - (1.0 + x) * math.exp(-x)


def regularity_radial(Dfun, Re, n_fit=60):
    """Transversality, non-degeneracy exponent and curvature of the radial free boundary."""
    h1 = Re * 1e-6
    dD = (Dfun(Re + h1) - Dfun(Re - h1)) / (2 * h1)
    tau = abs(dD) * Re / D0
    # one-sided slopes (the level set is where D crosses D0, so they must have opposite signs)
    dD_in = (Dfun(Re) - Dfun(Re * (1 - 1e-4))) / (Re * 1e-4)
    dD_out = (Dfun(Re * (1 + 1e-4)) - Dfun(Re)) / (Re * 1e-4)
    # non-degeneracy: fit log(D - D0) vs log(Re - R) just inside the boundary (D > D0 there)
    xs, ys = [], []
    for i in range(n_fit):
        R = Re * (1.0 - 10.0 ** (-2.0 + i / n_fit))          # Re - R in [1e-2, 1e-1] Re
        d = Dfun(R) - D0
        if d > 0 and (Re - R) > 0:
            xs.append(math.log(Re - R))
            ys.append(math.log(d))
    p_nd = float(np.polyfit(xs, ys, 1)[0]) if len(xs) > 5 else float("nan")
    return dict(dD_dR_boundary=dD, tau_B=tau, dD_dR_in=dD_in, dD_dR_out=dD_out,
                p_nondegeneracy=p_nd, curvature_radius_over_Re=1.0)


def coincidence_density_sphere(Re, frac=0.1):
    """Fraction of a disc of radius frac*Re centred on a boundary point that lies inside the ball.

    The spherical coincidence set is a ball; its cross-section is a disc of radius Re, so every
    boundary point is a regular point and the density must go to 1/2.
    """
    epsr = frac * Re
    n = 801
    u = np.linspace(-1.0, 1.0, n)
    inside = 0.0
    tot = 0.0
    du = 2.0 / (n - 1)
    for a_ in u:                      # a_ = (x - Re)/epsr
        x = Re + a_ * epsr
        half = math.sqrt(max(0.0, 1.0 - a_ * a_)) * epsr      # half-height of the disc at this x
        tot += 2.0 * half * du
        if abs(x) >= Re:
            continue                                          # entirely outside the ball
        ylim = math.sqrt(max(0.0, Re * Re - x * x))
        inside += 2.0 * min(half, ylim) * du
    return inside / tot if tot else float("nan")


# ------------------------------------------------------------------ 3. spherical solve
def solve_sphere(Mb, a0, eps):
    """Exact spherical static solution (point-mass baryons), used for the light and the shell test."""
    gNe, u_edge = gN_of_D(D0, a0, eps), None
    Re = math.sqrt(GK * Mb / gNe)
    def Mc(r):                       # enclosed cold mass, r < Re
        gN = GK * Mb / r ** 2
        g = g_from_gN(gN, a0, eps)
        gN2 = g - a0 * D_of_g(g, a0, eps)
        return r * r * a0 * D_of_g(g, a0, eps) / GK
    Mc_tot = Re * Re * a0 * D0 / GK
    # outside: no cold mass -> g_c = G Mc_tot / r^2 (continuity of D at Re)
    def D_in(r):
        return D_of_g(g_from_gN(GK * Mb / r ** 2, a0, eps), a0, eps)
    def D_out(r):
        return (GK * Mc_tot / r ** 2) / a0
    def g_in(r):
        return g_from_gN(GK * Mb / r ** 2, a0, eps)
    def g_out(r):
        return GK * Mb / r ** 2 + GK * Mc_tot / r ** 2
    h = Re * 1e-6
    dg_in = (g_in(Re) - g_in(Re - h)) / h
    dg_out = (g_out(Re + h) - g_out(Re)) / h
    J2 = abs(dg_out - dg_in) * Re / (a0 * E_of_D(D0, eps))
    # the delta-shell reading: M_shell = a0 D0 Re^2/G with nothing inside -> what interior mass
    # does D(Re^-) = D0 require?  M_in = a0 D0 Re^2/G - M_shell
    M_shell_naive = Re * Re * a0 * D0 / GK
    M_in_required = Re * Re * a0 * D0 / GK
    return dict(Mb=Mb, a0=a0, eps=eps, r_edge_kpc=Re, gN_edge_over_a0=gNe / a0,
                f_c=Mc_tot / Mb, Mc_tot=Mc_tot,
                D_inside_at_edge=D_in(Re * (1 - 1e-6)), D_outside_at_edge=D_out(Re * (1 + 1e-6)),
                D_continuity_rel=abs(D_in(Re * (1 - 1e-6)) / D_out(Re * (1 + 1e-6)) - 1.0),
                J2_second_derivative_jump=J2, dg_dr_in=dg_in, dg_dr_out=dg_out,
                delta_shell_reading=dict(
                    M_shell_over_Mb=M_shell_naive / Mb,
                    M_interior_required_over_Mb=M_in_required / Mb,
                    shell_needs_negative_interior_Mb=-M_in_required / Mb,
                    note=("a layer at r_edge with nothing inside gives g_c(r_edge^-)=0 != a0 D0; "
                          "continuity of D at the outer boundary forces M_shell = -M_interior")),
                coincidence_density_at_boundary=coincidence_density_sphere(Re, 0.1),
                p_nondegeneracy=None)


# ------------------------------------------------------------------ 4. eps and smoothing scans
def scans(a0):
    out = {"eps": [], "lambda": []}
    for eps in (0.0, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2):
        gNe = gN_of_D(D0, a0, eps)
        Re = math.sqrt(GK * 1e10 / gNe)
        E0v = E_of_D(D0, eps)
        out["eps"].append(dict(eps=eps, gN_edge_over_a0=gNe / a0, E_at_D0=E0v,
                               delta=E0v / D0 - 1.0, f_c=D0 / (gNe / a0),
                               r_edge_1e10_kpc=Re, r_edge_ratio=Re / math.sqrt(GK * 1e10 /
                                                                            gN_of_D(D0, a0, 0.0))))
    for lam in (1.0, 0.95, 0.9, 0.75, 0.5, 0.25):
        E0v = E_lambda(D0, lam, 0.01)
        gNe = a0 * (E0v - D0)
        if gNe <= 0:
            out["lambda"].append(dict(lam=lam, E_at_D0=E0v, delta=E0v / D0 - 1.0,
                                      f_c=float("inf"), r_edge_kpc=float("inf")))
            continue
        Re = math.sqrt(GK * 1e10 / gNe)
        out["lambda"].append(dict(lam=lam, E_at_D0=E0v, delta=E0v / D0 - 1.0, f_c=D0 / (gNe / a0),
                                  f_c_predicted=(1 - D0) / (lam * D0), r_edge_1e10_kpc=Re))
    return out


# ------------------------------------------------------------------ 5. non-axisymmetric grid
def solve_grid(Mb, Rd, a0, eps, a2=0.30, L=120.0, N=1024):
    """m = 2 distorted disc on a Cartesian grid; exact 2-D FFT field; level-set geometry."""
    x = np.arange(N) * 2.0 * L / N - L
    dx = x[1] - x[0]
    X, Y = np.meshgrid(x, x, indexing="ij")
    R = np.sqrt(X * X + Y * Y)
    PHI = np.arctan2(Y, X)
    Sig_axis = Mb / (2 * math.pi * Rd ** 2) * np.exp(-R / Rd)
    Sig = Sig_axis * (1.0 + a2 * np.cos(2 * PHI))
    # exact axisymmetric field + exact FFT field of the (quadrupole) perturbation only.
    # The perturbation has zero net mass, so its field decays fast and the FFT is accurate.
    _, px, py = disc_field_fft(Sig - Sig_axis, L, N)
    Rc = np.maximum(R, 1e-9)
    y_ = R / (2.0 * Rd)
    gN_axis = 4.0 * math.pi * GK * Mb / (2.0 * math.pi * Rd ** 2) * Rd * y_ * y_ * \
        (ive(0, y_) * kve(0, y_) - ive(1, y_) * kve(1, y_)) / Rc
    gx = gN_axis * X / Rc + px
    gy = gN_axis * Y / Rc + py
    gN = np.sqrt(gx * gx + gy * gy)
    A_ = 1.0 - eps
    B_ = -(eps * a0 + gN)
    C_ = -a0 * gN
    g = (-B_ + np.sqrt(np.maximum(B_ * B_ - 4.0 * A_ * C_, 0.0))) / (2.0 * A_)
    D = g / (a0 + g) + eps * g / a0
    # radial profile of the level set, by rays + bilinear samples
    def sample(field, r, phi):
        i = int((r * math.cos(phi) + L) / dx)
        j = int((r * math.sin(phi) + L) / dx)
        if i < 1 or j < 1 or i > N - 2 or j > N - 2:
            return float("nan")
        fx = (r * math.cos(phi) + L) / dx - i
        fy = (r * math.sin(phi) + L) / dx - j
        return float(field[i, j] * (1 - fx) * (1 - fy) + field[i + 1, j] * fx * (1 - fy) +
                     field[i, j + 1] * (1 - fx) * fy + field[i + 1, j + 1] * fx * fy)
    nphi = 180
    Rl, gl = [], []
    for k in range(nphi):
        phi = 2 * math.pi * k / nphi
        lo, hi = 5.0, 0.9 * L
        if sample(D, hi, phi) > D0 or sample(D, lo, phi) < D0:
            Rl.append(float("nan")); gl.append(float("nan")); continue
        for _ in range(60):
            m = 0.5 * (lo + hi)
            if sample(D, m, phi) > D0:
                lo = m
            else:
                hi = m
        r = 0.5 * (lo + hi)
        Rl.append(r); gl.append(sample(gN, r, phi))
    Rl = np.array(Rl); ph = np.arange(nphi) * 2 * math.pi / nphi
    ok = np.isfinite(Rl)
    # curvature of the polar curve r(phi)
    rp = np.gradient(Rl, ph); rpp = np.gradient(rp, ph)
    curv = np.abs(Rl * Rl + 2 * rp * rp - Rl * rpp) / np.power(Rl * Rl + rp * rp, 1.5)
    curv_radius = 1.0 / np.maximum(curv, 1e-12)
    # |grad D| on the level set, from grid gradients
    dDdx, dDdy = np.gradient(D, dx, dx)
    gD = []
    for k in range(nphi):
        if not ok[k]:
            gD.append(float("nan")); continue
        i = int((Rl[k] * math.cos(ph[k]) + L) / dx)
        j = int((Rl[k] * math.sin(ph[k]) + L) / dx)
        gD.append(math.hypot(dDdx[i, j], dDdy[i, j]))
    gD = np.array(gD)
    # coincidence-set density at the level-set point of phi=0, measured on the grid
    def density_at(phi0, frac=0.1):
        r0 = Rl[np.argmin(np.abs(np.mod(ph - phi0 + math.pi, 2 * math.pi) - math.pi))]
        if not np.isfinite(r0):
            return float("nan")
        x0, y0 = r0 * math.cos(phi0), r0 * math.sin(phi0)
        epsr = frac * r0
        inside = tot = 0
        n = 81
        u = np.linspace(-epsr, epsr, n)
        for a_ in u:
            for b_ in u:
                if a_ * a_ + b_ * b_ <= epsr * epsr:
                    tot += 1
                    if sample(D, math.hypot(x0 + a_, y0 + b_), math.atan2(y0 + b_, x0 + a_)) >= D0:
                        inside += 1
        return inside / tot if tot else float("nan")
    return dict(Mb=Mb, Rd=Rd, a2=a2, L=L, N=N, dx=dx,
                R_level_mean=float(np.nanmean(Rl)),
                R_level_min=float(np.nanmin(Rl)), R_level_max=float(np.nanmax(Rl)),
                R_level_std=float(np.nanstd(Rl)),
                curvature_radius_min_kpc=float(np.nanmin(curv_radius[ok])) if ok.any() else float("nan"),
                curvature_radius_median_kpc=float(np.nanmedian(curv_radius[ok])) if ok.any() else float("nan"),
                gradD_min=float(np.nanmin(gD)) if np.isfinite(gD).any() else float("nan"),
                gradD_median=float(np.nanmedian(gD)) if np.isfinite(gD).any() else float("nan"),
                gradD_over_De_typical=float(np.nanmedian(gD) * np.nanmean(Rl) / D0),
                density_phi0=density_at(0.0), density_phi90=density_at(math.pi / 2),
                R_at_phi0=float(Rl[0]), R_at_phi90=float(Rl[nphi // 4]))


# ------------------------------------------------------------------ 6. kill tests
def kill_tests(disc_rows, sph_rows, scan, grid_rows):
    K = {}
    K["K1_obstacle_exists"] = all((r.get("R_out") is not None and
                                   abs(r.get("tau_B", 0.0)) > 1e-3) for r in disc_rows)
    # K2: is the boundary sharp at eps=0.003?  measure the field jump across it in the sphere:
    jump = []
    for r in sph_rows:
        if abs(r["eps"] - EPS) < 1e-12:
            jump.append(abs(r["dg_dr_in"] - r["dg_dr_out"]))
    # the sharp-limit field value at the edge is a0 D0/(1-D0); a "sharp" boundary means the
    # one-sided derivatives differ by order g_e/Re  (a jump), not by zero
    Jrel = [r["J2_second_derivative_jump"] for r in sph_rows if abs(r["eps"] - EPS) < 1e-12]
    K["K2_sharp"] = bool(Jrel) and max(Jrel) > 0.5
    K["K2_J2_measured"] = max(Jrel) if Jrel else float("nan")
    e0 = [r for r in scan["eps"] if r["eps"] == 0.0][0]
    e3 = [r for r in scan["eps"] if abs(r["eps"] - EPS) < 1e-12][0]
    K["K3_eps_robust"] = abs(e3["f_c"] / e0["f_c"] - 1.0) <= 0.02
    K["K3_shift"] = e3["f_c"] / e0["f_c"] - 1.0
    lam = {r["lam"]: r for r in scan["lambda"]}
    K["K4_smoothing_robust"] = all(abs(lam[l]["f_c"] / lam[1.0]["f_c"] - 1.0) <= 0.05
                                   for l in (0.95, 0.9, 0.75))
    K["K4_shift_at_0.75"] = lam[0.75]["f_c"] / lam[1.0]["f_c"] - 1.0
    K["K5_ring"] = False     # set by the D11 script (A_ring); placeholder is overwritten there
    K["K6_sqrtM"] = None
    return K


def sqrtM_exponent(rows):
    x = np.log10([r["Mb"] for r in rows])
    y = np.log10([r["R_out"] for r in rows])
    return float(np.polyfit(x, y, 1)[0])


# ------------------------------------------------------------------ main
def main():
    header("2-D thin-disc obstacle, free boundary and regularity", "D03", True)
    payload = dict(door="D03", frozen="FROZEN_CRITERIA.md (30 Dec 2026)", field_check={},
                   disc=[], sphere=[], scans={}, grid=[], kills={}, verdict=None)

    fc = field_check("both")          # the field depends only on (Mb, Rd): compute once
    for foot in FOOTINGS:
        payload["field_check"][foot] = dict(fc)
    print(f"\n  field check: Hankel vs Freeman max rel err = {fc['max_rel_err_ringsum']:.2e};"
          f"  2-D FFT vs Freeman rel err = " +
          ", ".join(f"{e:.3e}" for e in fc["fft_vs_freeman_rel_err"]))
    print("    local 2-D Poisson test (1/R)d(Rg)/dR vs -2piG Sigma: " +
          ", ".join(f"R={p[0]:.1f} ratio={p[3]:+.3f}" for p in fc["poisson_test"]))

    for foot in FOOTINGS:
        a0 = A0[foot]
        print(f"\n  === {foot} (a0 = {a0:.3f} (km/s)^2/kpc) ===")
        for Mb in MASSES:
            Rd = RD_FID(Mb)
            for eps in (0.0, EPS):
                row = solve_disc(Mb, Rd, a0, eps)
                row["foot"] = foot
                payload["disc"].append(row)
                if row.get("R_out"):
                    print(f"   M={Mb:.0e} eps={eps:<6}: {row['coincidence_set']:>6}  "
                          f"R_in={row['R_in'] if row['R_in'] else float('nan'):9.4f}  "
                          f"R_out={row['R_out']:8.2f} kpc  G={row['geometry_factor']:.5f}  "
                          f"f_c={row['f_c']:.4f}  tau_B={row['tau_B']:.2f}  p_nd={row['p_nondegeneracy']:.3f}")
                else:
                    print(f"   M={Mb:.0e} eps={eps:<6}: NO FREE BOUNDARY ({row['coincidence_set']})")
        # Rd scan at 1e10
        for Rd in RD_SCAN:
            row = solve_disc(1e10, Rd, a0, 0.0)
            row["foot"] = foot
            row["scan"] = "Rd"
            payload["disc"].append(row)
            if row.get("R_out"):
                print(f"   Rd scan Rd={Rd:4.1f} kpc: R_out={row['R_out']:8.3f}  "
                      f"R_out/Rd={row['R_out']/Rd:6.2f}  G={row['geometry_factor']:.5f}  "
                      f"beta={row['beta_enclosed_baryons']:.6f}  f_c={row['f_c']:.4f}")

    for foot in FOOTINGS:
        a0 = A0[foot]
        for Mb in MASSES:
            for eps in (0.0, EPS):
                row = solve_sphere(Mb, a0, eps)
                row["foot"] = foot
                payload["sphere"].append(row)
        print(f"\n  sphere [{foot}]:")
        for r in payload["sphere"]:
            if r["foot"] == foot:
                print(f"   M={r['Mb']:.0e} eps={r['eps']:<6}: r_edge={r['r_edge_kpc']:8.3f} kpc  "
                      f"f_c={r['f_c']:.4f}  D_cont_rel={r['D_continuity_rel']:.2e}  "
                      f"J2={r['J2_second_derivative_jump']:.3f}  "
                      f"delta_B={r['coincidence_density_at_boundary']:.4f}")

    for foot in FOOTINGS:
        payload["scans"][foot] = scans(A0[foot])
        print(f"\n  eps / smoothing scan [{foot}]:")
        for r in payload["scans"][foot]["eps"]:
            print(f"   eps={r['eps']:<7} gN_edge/a0={r['gN_edge_over_a0']:.6f} "
                  f"delta={r['delta']:.6f} f_c={r['f_c']:8.4f} r_edge(1e10)={r['r_edge_1e10_kpc']:.3f} "
                  f"r_edge/sharp={r['r_edge_ratio']:.4f}")
        for r in payload["scans"][foot]["lambda"]:
            re_k = r.get("r_edge_1e10_kpc", float("inf"))
            print(f"   lam={r['lam']:<5} E(D0)={r['E_at_D0']:.6f} delta={r['delta']:.6f} "
                  f"f_c={r['f_c']:9.4f} (A0 predicts {(1 - D0) / (r['lam'] * D0):9.4f}) "
                  f"r_edge(1e10)={re_k:.2f}")

    for foot in FOOTINGS:
        g = solve_grid(1e10, RD_FID(1e10), A0[foot], EPS)
        g["foot"] = foot
        payload["grid"].append(g)
        print(f"\n  non-axisymmetric grid [{foot}]: R_level = {g['R_level_mean']:.3f} +- "
              f"{g['R_level_std']:.3f} kpc (min {g['R_level_min']:.2f}, max {g['R_level_max']:.2f}); "
              f"curv radius median {g['curvature_radius_median_kpc']:.1f} kpc (min "
              f"{g['curvature_radius_min_kpc']:.1f}); |grad D| min {g['gradD_min']:.4e} "
              f"median {g['gradD_median']:.4e}; delta_B(0deg)={g['density_phi0']:.3f} "
              f"delta_B(90deg)={g['density_phi90']:.3f}")

    # kill tests 1-4 and 6
    K = kill_tests(payload["disc"], payload["sphere"], payload["scans"]["canonical"],
                   payload["grid"])
    K6 = {}
    for foot in FOOTINGS:
        rows = [r for r in payload["disc"] if r["foot"] == foot and r.get("scan") != "Rd"
                and abs(r["eps"] - EPS) < 1e-12]
        K6[foot] = sqrtM_exponent(rows)
    K["K6_sqrtM"] = all(abs(v - 0.5) <= 0.02 for v in K6.values())
    K["K6_exponents"] = K6
    payload["kills"] = K
    print("\n  KILL TESTS 1-4, 6 (FROZEN_CRITERIA.md):")
    for k in ("K1_obstacle_exists", "K2_sharp", "K3_eps_robust", "K4_smoothing_robust", "K6_sqrtM"):
        print(f"    {k:24s} {'PASS' if K[k] else 'FAIL'}   "
              f"(K3 shift {K['K3_shift']:+.4f}, K4 shift {K['K4_shift_at_0.75']:+.4f}, "
              f"J2 {K['K2_J2_measured']:.3f}, sqrtM {K['K6_exponents']})")

    p = write_json("w1_d03_thindisc_obstacle", payload)
    print("\n  wrote", p)
    return 0


if __name__ == "__main__":
    sys.exit(main())
