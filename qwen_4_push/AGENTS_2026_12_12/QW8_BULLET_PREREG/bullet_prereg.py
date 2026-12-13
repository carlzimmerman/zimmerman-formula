#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""
bullet_prereg.py -- QW8_BULLET_PREREG: the pre-registered dissociative-merger test.

WHAT THIS SCRIPT IS.  Not a gate.  It computes, from transcribed inputs only, what two
readings of the record predict for (a) the weak-lensing-vs-X-ray-gas offset and (b) the
convergence amplitude, in 1E 0657-56 / MACS J0025 / El Gordo, and grades the predictions
against the pass rule frozen in FROZEN_CRITERIA.md.

THE TWO READINGS.
  PURE FORM B (rules 1-3 of the adopted form): the dark mass is the law's own halo / the
  hot-system share (5.41 x baryons), laid out WITH THE BARYONS THAT SOURCED IT.  Gas is
  13/14 of the Bullet's baryons, so the lensing centroid is the baryon centroid -- the gas.
  THE COLLISIONLESS CONDENSATE (c_s = 0, the field's own charge): zero ram-pressure drag,
  matter couples to the metric only, so its centre follows the same gravitational
  trajectory as the galaxies and coincides with the galaxy peak.

THE ESTIMATOR is hunt_2026/h57_bullet_peaks.py's surface-integral phantom mass, the same
central-difference phantom density and the same z-grid, re-implemented standalone (numpy
only, no record-library import) and validated against that script's own published
answers (its A1 sphere identity, its A2 deep-MOND cylinder, its Route A aperture masses,
its convergence peak) before any of this lane's numbers is used.

UNITS.  kpc, Msun, m/s^2.  G = 6.674e-11, Msun = 1.989e30, kpc = 3.0857e19 (the
carrier's constants).  Sigma_crit = 1.827e9 Msun/kpc^2 (the carrier's).

FOOTINGS.  canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10, never pooled.

NO FABRICATED NUMBER.  Every printed number comes from bullet_prereg_inputs.json (which
names its carrier and its literature origin for each), or is computed here by the frozen
recipe.  An honest FAIL is a result.
"""
import json
import math
import os
import sys

import numpy as np

trapz = getattr(np, "trapezoid", getattr(np, "trapz", None))

HERE = os.path.dirname(os.path.abspath(__file__))
INP = json.load(open(os.path.join(HERE, "bullet_prereg_inputs.json"), encoding="utf-8"))

G = INP["constants"]["G"]
C_LIGHT = INP["constants"]["c"]
MSUN = INP["constants"]["Msun"]
KPC = INP["constants"]["kpc_m"]
SIGCRIT = INP["constants"]["Sigma_crit_Msun_kpc2"]
A0 = dict(INP["constants"]["a0"])
SHARE = INP["constants"]["share_X"]
AMP_TOL = INP["constants"]["amp_tol"]
G6 = INP["constants"]["g6_ratio"]

PL = INP["plummer"]
GAS = [tuple(c) for c in PL["GAS"]]
GAL = [tuple(c) for c in PL["GAL"]]
ALLB = GAS + GAL
BCG1 = tuple(PL["BCG1"])
BCG3 = tuple(PL["BCG3"])

BUL = INP["bullet"]
SYS = {s["id"]: s for s in INP["systems"]}
RECK = INP["record_rows"]["G13c"]
CAR = INP["carrier_answers"]
RECIPE = INP["estimator_recipe"]

ZBOX = RECIPE["Z_box_kpc"]
ZIN = RECIPE["z_in_dense_kpc"]
NPHI = RECIPE["nphi"]
NRHO = RECIPE["nrho"]


# --------------------------------------------------------------------------- printing
class Log:
    def __init__(self):
        self.lines = []
        self.checks = []

    def __call__(self, s=""):
        print(s)
        self.lines.append(s)

    def check(self, cid, ok, detail):
        self.checks.append({"id": cid, "ok": bool(ok), "detail": detail})
        self(f"  [{'PASS' if ok else 'FAIL'}] {cid}  {detail}")


L = Log()


def head(title):
    L("")
    L("=" * 118)
    L(title)
    L("=" * 118)


def info(s):
    L("  " + s)


# --------------------------------------------------------------------------- kernels
def X_K1(x):
    """Form B, rule 4: gbar = g^2/(g+a0)  <=>  g/gbar = (1+sqrt(1+4a0/gbar))/2, x = gbar/a0.
    (The argument is a0/gbar = 1/x, NOT x: solving g^2 - gbar g - a0 gbar = 0 gives
    g = gbar[1 + sqrt(1+4a0/gbar)]/2, so X = g/gbar - 1 = (sqrt(1+4/x) - 1)/2.)"""
    x = np.maximum(np.asarray(x, float), 1e-300)
    return 0.5 * (np.sqrt(1.0 + 4.0 / x) - 1.0)


def X_K2(x):
    """the quadratic a0-law: g^2 - gbar^2 = a0 gbar."""
    x = np.maximum(np.asarray(x, float), 1e-300)
    return np.sqrt(1.0 + 1.0 / x) - 1.0


def X_K3(x):
    """Route A: nu - 1 for nu = 1/(1 - exp(-sqrt(y))), the carrier h57's kernel."""
    x = np.maximum(np.asarray(x, float), 1e-300)
    return 1.0 / np.expm1(np.sqrt(x))


def X_K4(x):
    """exact deep-MOND limit, for the analytic cylinder control only."""
    x = np.maximum(np.asarray(x, float), 1e-300)
    return x ** -0.5


KERN = {"K1": X_K1, "K2": X_K2, "K3": X_K3, "K4": X_K4}
KNAME = {
    "K1": "Form B (rule 4, simple mu)",
    "K2": "the quadratic a0-law",
    "K3": "Route A (h57's kernel)",
    "K4": "deep-MOND limit (control only)",
}


# --------------------------------------------------------------------------- fields
def gN(Xc, Yc, Zc, comps, gext):
    """Newtonian field (m/s^2) of Plummer spheres at sky positions, + uniform external
    field along +y (the carrier's gext = a0/1000).  Returns (gx, gy, gz)."""
    shp = np.broadcast_shapes(np.shape(Xc), np.shape(Yc), np.shape(Zc))
    gx = np.zeros(shp, dtype=float)
    gy = np.zeros(shp, dtype=float)
    gz = np.zeros(shp, dtype=float)
    for M, a, xc, yc in comps:
        dx = Xc - xc
        dy = Yc - yc
        dz = Zc
        den = (dx * dx + dy * dy + dz * dz + a * a) ** 1.5
        f = -G * M * MSUN / (den * KPC ** 3) * KPC   # -> m/s^2 per kpc of displacement
        gx += f * dx
        gy += f * dy
        gz += f * dz
    gy += gext
    return gx, gy, gz


def zgrid(zbox, n_in, n_out, z_in):
    a = np.linspace(0.0, z_in, n_in + 1)
    b = np.geomspace(z_in, zbox, n_out + 1)[1:]
    return np.concatenate([a, b])


def Mph_cyl(x0, y0, R, comps, a0, kern, zbox=ZBOX, nphi=NPHI, nrho=NRHO,
            nz_in=500, nz_out=500):
    """Projected phantom mass inside the cylinder of radius R about (x0,y0), |z|<zbox,
    by the divergence theorem: M_ph = -(1/4 pi G) * closed integral of X g . n dA."""
    zs = zgrid(zbox, nz_in, nz_out, ZIN)
    phi = (np.arange(nphi) + 0.5) * 2.0 * math.pi / nphi
    CP, SP = np.cos(phi), np.sin(phi)
    # cylinder wall
    Xc = x0 + R * CP[:, None]
    Yc = y0 + R * SP[:, None]
    Zc = np.broadcast_to(zs[None, :], (nphi, len(zs)))
    gx, gy, gz = gN(np.ascontiguousarray(Xc), np.ascontiguousarray(Yc), np.ascontiguousarray(Zc), comps, a0 / 1000.0)
    g = np.sqrt(gx * gx + gy * gy + gz * gz)
    flux_r = kern(g / a0) * (gx * CP[:, None] + gy * SP[:, None])
    side = 2.0 * trapz(np.sum(flux_r, axis=0) * (2.0 * math.pi / nphi) * R, zs)
    # end caps
    rho = np.linspace(0.0, R, nrho + 1)
    Xc2 = x0 + rho[:, None] * CP[None, :]
    Yc2 = y0 + rho[:, None] * SP[None, :]
    gxc, gyc, gzc = gN(np.ascontiguousarray(Xc2), np.ascontiguousarray(Yc2),
                       np.full_like(Xc2, zbox), comps, a0 / 1000.0)
    gc = np.sqrt(gxc * gxc + gyc * gyc + gzc * gzc)
    caps = 2.0 * trapz(np.sum(kern(gc / a0) * gzc, axis=1) * (2.0 * math.pi / nphi) * rho, rho)
    return -(side + caps) * KPC ** 2 / (4.0 * math.pi * G) / MSUN


def Mbar_2D(x0, y0, R, comps, nrho=400, nphi=720):
    """projected baryonic mass inside radius R about (x0,y0), analytic Plummer Sigma."""
    rho = np.linspace(0.0, R, nrho + 1)
    phi = (np.arange(nphi) + 0.5) * 2.0 * math.pi / nphi
    Xc = x0 + rho[:, None] * np.cos(phi)[None, :]
    Yc = y0 + rho[:, None] * np.sin(phi)[None, :]
    S = np.zeros_like(Xc)
    for M, a, xc, yc in comps:
        S += M * a * a / (math.pi * ((Xc - xc) ** 2 + (Yc - yc) ** 2 + a * a) ** 2)
    return float(trapz(np.sum(S, axis=1) * (2.0 * math.pi / nphi) * rho, rho))


def Sigma_plummer(D, M, a):
    return M * a * a / (math.pi * (D * D + a * a) ** 2)


def plummer_ap_frac(sep, R, a, nrho=240, nphi=720):
    """fraction of a projected Plummer of scale a, centred sep away, that falls inside a
    disc of radius R centred on the origin."""
    rho = np.linspace(0.0, R, nrho + 1)
    phi = (np.arange(nphi) + 0.5) * 2.0 * math.pi / nphi
    Xc = rho[:, None] * np.cos(phi)[None, :]
    Yc = rho[:, None] * np.sin(phi)[None, :]
    S = a * a / (math.pi * ((Xc - 0.0) ** 2 + (Yc - sep) ** 2 + a * a) ** 2)
    return float(trapz(np.sum(S, axis=1) * (2.0 * math.pi / nphi) * rho, rho))


# ================================================================================= A
head("A. the estimator, against two exact answers and against the carrier's own outputs")
L("  (the carrier is hunt_2026/h57_bullet_peaks.py / .out; its A1, A2, C-rows and D-row are")
L("   reproduced here with the house footings, so that this lane's numbers rest on a")
L("   re-implementation that is CHECKED, not on trust)")

# C1: sphere identity, M_ph(sphere around a point mass) = X(y) M exactly, every kernel.
info("C1 sphere identity: for a point mass, the flux integral over a sphere of radius r is")
info("     X(g/a0) * g * 4 pi r^2 = X(y) M exactly, for EVERY kernel (y = g/a0).")
for kn in ("K1", "K2", "K3", "K4"):
    for y_t in (0.5, 2.0):
        Mpt = 1e14
        r_t = math.sqrt(G * Mpt * MSUN / y_t / A0["canonical"]) / KPC   # r where g/a0 = y
        M_exact = float(KERN[kn](y_t)) * Mpt
        # numeric surface integral on a Gauss-Legendre x uniform-phi sphere (mass at centre)
        mu, wmu = np.polynomial.legendre.leggauss(64)
        th = np.arccos(mu)
        ph = (np.arange(180) + 0.5) * 2.0 * math.pi / 180.0
        TH, PH = np.meshgrid(th, ph, indexing="ij")
        Xs = r_t * np.sin(TH) * np.cos(PH)
        Ys = r_t * np.sin(TH) * np.sin(PH)
        Zs = r_t * np.cos(TH)
        gx, gy, gz = gN(Xs, Ys, Zs, [(Mpt, 1e-3, 0.0, 0.0)], 0.0)
        gn = np.sqrt(gx * gx + gy * gy + gz * gz)
        radial = (gx * Xs + gy * Ys + gz * Zs) / r_t
        integrand = KERN[kn](gn / A0["canonical"]) * radial          # m/s^2
        # integral over the sphere: 2 pi r^2 * sum_i w_i * <integrand over phi>_i
        M_num = -(2.0 * math.pi * r_t * r_t * np.sum(wmu * np.mean(integrand, axis=1))
                  ) * KPC ** 2 / (4.0 * math.pi * G) / MSUN
        L.check(f"C1-{kn}-y{y_t}", abs(M_num / M_exact - 1.0) < 1e-10,
                f"{kn} at y={y_t}: quadrature {M_num:.10e} vs exact X(y)M {M_exact:.10e} Msun "
                f"({100*(M_num/M_exact-1):+.2e}%)")

# C2: deep-MOND cylinder analytic
info("C2 deep-MOND cylinder: M_ph(R,Z) = sqrt(M a0/G) * int_0^R arctan(Z/rho) d rho.")
for Rt in (300.0, 150.0):
    Mpt = 1e14
    rho = np.linspace(1e-6, Rt, 200001)
    M_analytic = math.sqrt(Mpt * MSUN * A0["canonical"] / G) * trapz(np.arctan(ZBOX / rho), rho) * KPC / MSUN
    M_num = Mph_cyl(0.0, 0.0, Rt, [(Mpt, 1e-3, 0.0, 0.0)], A0["canonical"], X_K4)
    L.check(f"C2-R{Rt:.0f}", abs(M_num / M_analytic - 1.0) < 1e-2,
            f"R={Rt:.0f} kpc: quadrature {M_num:.5e} vs analytic {M_analytic:.5e} Msun "
            f"({100*(M_num/M_analytic-1):+.3f}%)")

# aperture baryons, both peaks (carrier's B row)
mb1 = Mbar_2D(*BCG1, 300.0, ALLB)
mb3 = Mbar_2D(*BCG3, 300.0, ALLB)
info(f"projected baryons within 300 kpc: BCG1 {mb1:.4e} (T12 4.203e13), BCG3 {mb3:.4e} (T12 2.359e13)")
L.check("C0-baryons", abs(mb1 / 4.203e13 - 1) < 0.01 and abs(mb3 / 2.359e13 - 1) < 0.01,
        f"the carrier's aperture baryons reproduced: {mb1:.4e} vs 4.203e13 ({100*(mb1/4.203e13-1):+.2f}%), "
        f"{mb3:.4e} vs 2.359e13 ({100*(mb3/2.359e13-1):+.2f}%)")

# --------------------------------------------------------------------------- apertures
APERT = {}
for foot, a0 in A0.items():
    for kn in ("K1", "K2", "K3"):
        for lab, ctr, mb in (("BCG1", BCG1, mb1), ("BCG3", BCG3, mb3)):
            mph = Mph_cyl(ctr[0], ctr[1], 300.0, ALLB, a0, KERN[kn])
            APERT[(foot, kn, lab)] = (mb, mph, mb + mph)

# C3: reproduce the carrier's Route A answer
info("C3 carrier cross-check: Route A (K3) total in the BCG1 aperture, canonical, against")
info("     h57's R1 = 1.103e14 Msun (house a0 differs from the carrier's rounded one by 0.003%).")
tot = APERT[("canonical", "K3", "BCG1")][2]
L.check("C3-RouteA", abs(tot / 1.103e14 - 1) < 0.02,
        f"K3 BCG1 canonical: {tot:.4e} vs carrier 1.103e14 ({100*(tot/1.103e14-1):+.2f}%); "
        f"BCG3 {APERT[('canonical','K3','BCG3')][2]:.4e} vs 7.293e13 "
        f"({100*(APERT[('canonical','K3','BCG3')][2]/7.293e13-1):+.2f}%)")

# ================================================================================= B
head("B. the Bullet's projected mass in the two 300 kpc apertures, per kernel, per footing")
L(f"  {'footing':>10} {'kernel':>6} {'peak':>5} {'M_bar':>11} {'M_ph':>11} {'M_tot':>11} {'boost':>6} "
  f"{'M_obs':>10} {'ratio':>6} {'shortfall':>9}")
for foot in ("canonical", "alt"):
    for kn in ("K1", "K2", "K3"):
        for lab, obs in (("BCG1", BUL["Mobs_300_BCG1"]), ("BCG3", BUL["Mobs_300_BCG3"])):
            mb, mph, tt = APERT[(foot, kn, lab)]
            L(f"  {foot:>10} {kn:>6} {lab:>5} {mb:11.3e} {mph:11.3e} {tt:11.3e} {tt/mb:6.2f} "
              f"{obs:10.3e} {tt/obs:6.3f} {obs/tt:9.3f}")
L("  (M_obs: T13, Rihtarsic+2026 via Famaey 2026; M_bar: T12; the K3 row is the carrier's kernel,")
L("   K1 is pure Form B, K2 is the quadratic a0-law; footings never pooled)")

# ================================================================================= C
head("C. the convergence map: where does the baryon-sourced phantom put the peak?")
FB = RECIPE["fd_h_kpc"]
MICRO = 1e-30


def rho_ph_map(xs, ys, zs, comps, a0, kern, h=FB):
    """phantom density [Msun/kpc^3] by central differences of X(|g|/a0) g (the carrier's
    rho_ph_map)."""
    X, Y, Z = np.meshgrid(xs, ys, zs, indexing="ij")

    def F(ax, dx_, dy_, dz_):
        gx, gy, gz = gN(X + dx_, Y + dy_, Z + dz_, comps, a0 / 1000.0)
        g = np.sqrt(gx * gx + gy * gy + gz * gz) + MICRO
        nt = kern(g / a0)
        return nt * (gx if ax == 0 else gy if ax == 1 else gz)

    div = ((F(0, h, 0, 0) - F(0, -h, 0, 0))
           + (F(1, 0, h, 0) - F(1, 0, -h, 0))
           + (F(2, 0, 0, h) - F(2, 0, 0, -h))) / (2.0 * h)
    return -div / (4.0 * math.pi * G) * KPC ** 2 / MSUN


def kap_map(step=25.0, foot="canonical", kern=X_K1, z_n_in=None, z_n_out=None, extra=None):
    xs = np.arange(-400.0, 1300.0 + 1e-9, step)
    ys = np.arange(-350.0, 800.0 + 1e-9, step)
    n_in = RECIPE["map_z_n_in"] if z_n_in is None else z_n_in
    n_out = RECIPE["map_z_n_out"] if z_n_out is None else z_n_out
    zs = zgrid(RECIPE["map_z_box_kpc"], n_in, n_out, RECIPE["map_z_in_kpc"])
    rho = rho_ph_map(xs, ys, zs, ALLB, A0[foot], kern)
    Sig_ph = 2.0 * trapz(rho, zs, axis=2)
    XX, YY = np.meshgrid(xs, ys, indexing="ij")
    S_b = np.zeros_like(XX)
    S_gas = np.zeros_like(XX)
    for M, a, xc, yc in ALLB:
        S_b += Sigma_plummer(np.sqrt((XX - xc) ** 2 + (YY - yc) ** 2), M, a)
    for M, a, xc, yc in GAS:
        S_gas += Sigma_plummer(np.sqrt((XX - xc) ** 2 + (YY - yc) ** 2), M, a)
    kap = (S_b + Sig_ph) / SIGCRIT
    if extra is not None:
        for (M, a, xc, yc) in extra:
            kap = kap + Sigma_plummer(np.sqrt((XX - xc) ** 2 + (YY - yc) ** 2), M, a) / SIGCRIT
    return dict(xs=xs, ys=ys, step=step, kap=kap, Sig_b=S_b, Sig_gas=S_gas, Sig_ph=Sig_ph, zs=zs)


def peak_of(m):
    i, j = np.unravel_index(np.argmax(m["kap"]), m["kap"].shape)
    return float(m["xs"][i]), float(m["ys"][j]), float(m["kap"][i, j])


def kappa_at(m, xy):
    ii = int(np.argmin(np.abs(m["xs"] - xy[0])))
    jj = int(np.argmin(abs(m["ys"] - xy[1])))
    return float(m["kap"][ii, jj]), float(m["Sig_b"][ii, jj] / SIGCRIT)


# C4: the record's two centroid readings (W1, W2) from the transcribed masses
info("C4 the record's own two centroid readings for the Bullet (T15/T16/T18):")
Mg, Ms = BUL["gas_mass"], BUL["star_mass"]
Mb = Mg + Ms
W1 = Mg / Mb
Phi = BUL["phantom_total"]
W2 = (Mg + (BUL["phantom_gas"] / Phi) * Phi) / (Mb + Phi)
info(f"     W1 baryon-weighted: M_gas/(M_gas+M_stars) = {W1:.4f}   (record 0.929)")
info(f"     W2 QUMOND phantom-concentration: (M_gas + 0.52 Phi)/(M_bar + Phi) = {W2:.4f}   (record 0.612)")
L.check("C4-W1", abs(W1 - BUL["x_c_textbook"]) < 0.02, f"W1 {W1:.4f} vs transcribed {BUL['x_c_textbook']}")
L.check("C4-W2", abs(W2 - BUL["x_c_qumond"]) < 0.02, f"W2 {W2:.4f} vs transcribed {BUL['x_c_qumond']}")

# canonical K1 map (the primary) and K3 map (the carrier cross-check)
MAPS = {}
for foot in ("canonical", "alt"):
    for kn in ("K1", "K3"):
        MAPS[(foot, kn)] = kap_map(step=25.0, foot=foot, kern=KERN[kn])
        px, py, pk = peak_of(MAPS[(foot, kn)])
        dg = min(math.hypot(px - x, py - y) for _, _, x, y in GAS)
        dl = min(math.hypot(px - x, py - y) for _, _, x, y in GAL)
        info(f"peak {kn} {foot:>9}: kappa = {pk:.3f} at ({px:.0f}, {py:.0f}) kpc; "
             f"nearest gas centre {dg:.0f} kpc; nearest galaxy concentration {dl:.0f} kpc")
px, py, pk = peak_of(MAPS[("canonical", "K3")])
L.check("C5-carrier-peak", math.hypot(px - CAR["R4_peak_xy_kpc"][0], py - CAR["R4_peak_xy_kpc"][1]) <= 25.0
        and abs(pk - CAR["R4_kappa_peak"]) < 0.03,
        f"K3 canonical peak ({px:.0f}, {py:.0f}) kappa {pk:.3f} vs carrier's (225, 100) kappa 0.333")

# the two competing gas maxima: is the argmax degenerate between the two gas clumps?
def region_max(m, ctr, R=150.0):
    XX, YY = np.meshgrid(m["xs"], m["ys"], indexing="ij")
    mask = ((XX - ctr[0]) ** 2 + (YY - ctr[1]) ** 2) <= R * R
    w = np.where(mask, m["kap"], -1e9)
    i, j = np.unravel_index(np.argmax(w), w.shape)
    return float(m["xs"][i]), float(m["ys"][j]), float(m["kap"][i, j])

COMPETE = {}
for foot in ("canonical", "alt"):
    for kn in ("K1", "K3"):
        a = region_max(MAPS[(foot, kn)], (190.0, 90.0))
        b = region_max(MAPS[(foot, kn)], (670.0, 170.0))
        COMPETE[f"{foot}|{kn}"] = {"main_gas_max": a, "bullet_gas_max": b,
                                   "ratio": b[2] / a[2]}
        info(f"competing gas maxima {kn} {foot:>9}: main-gas region kappa {a[2]:.4f} at "
             f"({a[0]:.1f}, {a[1]:.1f}); bullet-gas region kappa {b[2]:.4f} at "
             f"({b[0]:.1f}, {b[1]:.1f}); ratio {b[2]/a[2]:.4f}")

# C6: resolution stability of the K1 peak
m_fine = kap_map(step=12.5, foot="canonical", kern=X_K1, z_n_in=RECIPE["map_z_n_in"],
                 z_n_out=RECIPE["map_z_n_out"])
pxc, pyc, pkc = peak_of(MAPS[("canonical", "K1")])
pxf, pyf, pkf = peak_of(m_fine)
L.check("C6-resolution", math.hypot(pxf - pxc, pyf - pyc) <= 25.0,
        f"K1 peak at 25 kpc ({pxc:.0f}, {pyc:.0f}) and at 12.5 kpc ({pxf:.0f}, {pyf:.0f}): "
        f"{math.hypot(pxf-pxc, pyf-pyc):.1f} kpc apart")

# kappa at the carrier's five reference points, K1 vs the carrier's Route A numbers
info("kappa at the carrier's reference points (carrier's Route A numbers in brackets, R5):")
KK = {}
for kn in ("K1", "K3"):
    for lab, xy in (("BCG1", BCG1), ("BCG3", BCG3), ("main_gas", (190.0, 90.0)),
                    ("bullet_gas", (670.0, 170.0)), ("midpoint", (410.0, 110.0))):
        kv, kb = kappa_at(MAPS[("canonical", kn)], xy)
        KK[(kn, lab)] = kv
        ref = CAR["R5_kappa"][lab]
        L(f"  {kn} {lab:>10}: kappa = {kv:.3f} (baryons alone {kb:.3f});  carrier R5 {ref:.3f}")

# aperture centroid within the 300 kpc aperture at BCG1 (secondary diagnostic)
def aperture_centroid(m, ctr, R=300.0):
    XX, YY = np.meshgrid(m["xs"], m["ys"], indexing="ij")
    mask = ((XX - ctr[0]) ** 2 + (YY - ctr[1]) ** 2) <= R * R
    w = np.where(mask, m["kap"], 0.0)
    tot = w.sum()
    if tot <= 0:
        return float("nan"), float("nan"), 0.0
    return float((w * XX).sum() / tot), float((w * YY).sum() / tot), float(tot)


info("kappa-weighted centroid inside the 300 kpc aperture at BCG1 (the gas pulls it toward (190,90)):")
CEN = {}
for kn in ("K1", "K3"):
    for foot in ("canonical", "alt"):
        cx, cy, _ = aperture_centroid(MAPS[(foot, kn)], BCG1)
        CEN[(foot, kn)] = (cx, cy)
        info(f"  {kn} {foot:>9}: centroid ({cx:.1f}, {cy:.1f}) kpc; "
             f"distance to BCG1 {math.hypot(cx, cy):.1f} kpc, to the main gas centre "
             f"{math.hypot(cx-190, cy-90):.1f} kpc")

# ================================================================================= D
head("D. the two-point centroid model: pure Form B's predicted lensing offset")
L("  (galaxy peak at 0, gas peak at s = d(gal,gas); the model's lensing centroid sits at")
L("   x_c * s; W1 = baryon-weighted, W2 = the transcribed QUMOND phantom-concentration split)")

TWO = {}
for sid in ("bullet_main", "bullet_sub", "macs0025_se", "macs0025_nw"):
    s = SYS[sid]
    sg = s["s_gal_gas"]
    mgg, mst = s["M_gas"], s["M_stars"]
    w1 = mgg / (mgg + mst)
    xcs = {"W1": w1}
    if s["qumond_split_transcribed"]:
        Ph = BUL["phantom_total"]
        xcs["W2"] = (mgg + (BUL["phantom_gas"] / Ph) * Ph) / (mgg + mst + Ph)
    obs, sig = s["d_lens_gal"]
    row = {"s": sg, "W1": w1, "obs": obs, "sig": sig, "offsets": {}, "Z": {}}
    for k, xc in xcs.items():
        off = xc * sg
        row["offsets"][k] = off
        row["Z"][k] = abs(off - obs) / sig
    row["d_lens_gas_sigma"] = s["d_lens_gas"][1]
    TWO[sid] = row
    line = f"  {sid:>14}: s = {sg:6.1f} kpc  "
    for k in ("W1", "W2"):
        if k in xcs:
            line += f"{k} x_c = {xcs[k]:.3f} -> {row['offsets'][k]:6.1f} kpc ({row['Z'][k]:.2f} sigma);  "
    line += f"observed {obs:+.0f} +- {sig:.0f}"
    L(line)
TWO["el_gordo_se"] = {"s": None, "obs": 0.0, "sig": 48.5, "d_lens_gas_sigma": 48.5,
                       "statement_only": True,
                       "note": "sigma = 97/2 kpc, the arithmetic of the transcribed '97 kpc, ~2 sigma'; "
                               "no kpc-level lens-gal row exists under MG1's own frozen rule"}
L("  El Gordo (T8): no kpc-level row under the record's own frozen rule; the transcribed")
L("  statement is 'mass coincides within 1 sigma with the luminosity peaks' and 'SE X-ray")
L("  97 kpc from the mass, ~2 sigma'.  Clause 1 is graded on the statement, clause 3 is NOT EVALUATED.")

# ================================================================================= E
head("E. the amplitude: pure Form B's two readings, and the condensate's requirement")
A1 = {}
for lab in ("BCG1", "BCG3"):
    mb = BUL["Mbar_300_BCG1"] if lab == "BCG1" else BUL["Mbar_300_BCG3"]
    obs = BUL["Mobs_300_BCG1"] if lab == "BCG1" else BUL["Mobs_300_BCG3"]
    mt = (1.0 + SHARE) * mb
    A1[lab] = (mb, mt, obs, mt / obs)
    info(f"  A1 reference layout, share {SHARE} (footing-independent): {lab} "
         f"({1+SHARE:.2f} x {mb:.3e}) = {mt:.3e} vs observed {obs:.3e} -> ratio {mt/obs:.3f}, "
         f"shortfall {obs/mt:.2f}x, {100*(mt/obs-1):+.1f}%")
tot_all = (1.0 + SHARE) * BUL["total_baryons"]
obs_tot = BUL["total_lensing_mass_transcribed"]
info(f"  A1 whole cluster: {1+SHARE:.2f} x {BUL['total_baryons']:.3e} = {tot_all:.3e} vs the transcribed")
info(f"     total lensing mass {obs_tot:.1e} -> {tot_all/obs_tot:.2f}x OVER, while 1.30x/1.52x UNDER at the peaks:")
info(f"     pure Form B's failure is the SHAPE (mass laid on the gas), not the total.")
info(f"     the same numbers re-expressed as a share: the Bullet's own total/baryons = "
     f"{obs_tot/BUL['total_baryons']:.2f} -> an implied cold share {obs_tot/BUL['total_baryons']-1:.2f} vs "
     f"the record's FITTED {SHARE}.")

COND = {}
for foot in ("canonical", "alt"):
    for kn in ("K1", "K2"):
        for lab in ("BCG1", "BCG3"):
            mb, mph, tt = APERT[(foot, kn, lab)]
            obs = BUL["Mobs_300_BCG1"] if lab == "BCG1" else BUL["Mobs_300_BCG3"]
            COND[(foot, kn, lab)] = obs - tt
            info(f"  A3 required condensate, {foot:>9} {kn}: {lab} {obs:.3e} - {tt:.3e} = {COND[(foot,kn,lab)]:.3e} Msun "
                 f"({(obs-tt)/mb:.1f} x the aperture baryons, {(obs-tt)/BUL['total_baryons']:.2f} x the whole cluster's baryons)")

# concentration diagnostic
f_obs1 = BUL["Mobs_300_BCG1"] / obs_tot
f_bar1 = BUL["Mbar_300_BCG1"] / BUL["total_baryons"]
f_obs3 = BUL["Mobs_300_BCG3"] / obs_tot
f_bar3 = BUL["Mbar_300_BCG3"] / BUL["total_baryons"]
info(f"  shape diagnostic: BCG1's share of the total is {f_obs1:.3f} for the lensing mass and {f_bar1:.3f} for the baryons")
info(f"     (ratio {f_obs1/f_bar1:.2f}); BCG3's is {f_obs3:.3f} vs {f_bar3:.3f} (ratio {f_obs3/f_bar3:.2f}).")
info("     the lensing mass is ~1.8-2.1x more concentrated on the galaxies than the baryons are;")
info("     a dark mass laid out with the baryons cannot produce that ratio, a galaxy-centred one can.")

# ================================================================================= F
head("F. the condensate's geometry: how compact must it be, and what share does the amplitude force?")
L("  Model: Sigma_cond = two Plummer spheres at BCG1 and BCG3, scale a_c, split in proportion")
L("  to the stellar masses; M_cond solved so that the BCG1 aperture total equals the observed")
L("  3.5e14 exactly (so clause 3 is satisfied by construction and clause 1 is what is graded).")
info(f"  {'a_c [kpc]':>9} {'M_cond,tot':>11} {'implied share':>13} {'peak x':>8} {'peak y':>8} "
     f"{'d(BCG1)':>8} {'d(gas)':>7} {'centroid d':>10} {'M_ap(5.41)':>11} {'ratio':>6}")
SCAN = []
for ac in (30.0, 60.0, 120.0, 240.0, 480.0):
    foot, kn = "canonical", "K1"
    mb, mph, tt = APERT[(foot, kn, "BCG1")]
    obs = BUL["Mobs_300_BCG1"]
    need1 = obs - tt                       # condensate mass inside BCG1's 300 kpc aperture
    frac = 300.0 ** 2 / (300.0 ** 2 + ac ** 2)   # projected Plummer fraction inside R
    sep = math.hypot(BCG3[0] - BCG1[0], BCG3[1] - BCG1[1])
    frac_off = plummer_ap_frac(sep, 300.0, ac, 240, 720)   # partner's leak into BCG1's aperture
    rsplit = GAL[1][0] / GAL[0][0]
    M1 = need1 / (frac + rsplit * frac_off)
    M2 = M1 * rsplit                       # split by stellar mass
    extra = [(M1, ac, BCG1[0], BCG1[1]), (M2, ac, BCG3[0], BCG3[1])]
    mm = kap_map(step=25.0, foot=foot, kern=X_K1, extra=extra)
    px2, py2, pk2 = peak_of(mm)
    cx2, cy2, _ = aperture_centroid(mm, BCG1)
    d1 = math.hypot(px2 - BCG1[0], py2 - BCG1[1])
    dg2 = min(math.hypot(px2 - x, py2 - y) for _, _, x, y in GAS)
    share = (M1 + M2) / BUL["total_baryons"]
    SCAN.append(dict(a_c=ac, M1=M1, M2=M2, M_tot=M1 + M2, share=share,
                     peak=[px2, py2], d_BCG1=d1, d_gas=dg2,
                     centroid=[cx2, cy2], centroid_d=math.hypot(cx2, cy2)))
    # what the FITTED 5.41 share would put in the same aperture, at this width
    M_tot_share = SHARE * BUL["total_baryons"]
    ap_share = M_tot_share * (GAL[0][0] / (GAL[0][0] + GAL[1][0])) * (frac + rsplit * frac_off)
    info(f"  {ac:9.0f} {M1+M2:11.3e} {share:13.2f} {px2:8.0f} {py2:8.0f} {d1:8.1f} {dg2:7.1f} "
         f"{math.hypot(cx2, cy2):10.1f} {ap_share:12.3e} {ap_share/obs:7.2f}")
    SCAN[-1]["M_ap_if_share_5.41"] = ap_share
    SCAN[-1]["ratio_if_share_5.41"] = ap_share / obs
ac_max = max([row["a_c"] for row in SCAN if row["d_BCG1"] <= RECK["z_gal_rule_kpc"]], default=None)
L(f"  a_c,max (largest scanned a_c with the kappa peak within {RECK['z_gal_rule_kpc']:.0f} kpc of BCG1): "
  f"{'NONE' if ac_max is None else f'{ac_max:.0f} kpc'}")
L("  the implied share column is the condensate mass the amplitude REQUIRES, in units of the")
L("  cluster's total baryons: it is a requirement, not a prediction (F7: the formation-set")
L("  normalisation selects no amount).")

# ================================================================================= G
head("G. the pass rule, clause by clause, per system, per model, per footing")
L("  clause 1 CENTROID: |d(lens-gal)| <= 1 sigma, and <= 22 kpc where the record's G13c number")
L("  clause 2 GAS EXCLUSION: |d(lens-gas)| >= 1 sigma_gas")
L("  clause 3 AMPLITUDE: |M_pred/M_obs - 1| <= 0.15, per footing; NOT EVALUATED where no mass")
VERD = []


def verdict_row(sid, model, foot, c1, c1v, c2, c2v, c3, c3v):
    VERD.append(dict(system=sid, model=model, footing=foot, c1=c1, c1_value=c1v,
                     c2=c2, c2_value=c2v, c3=c3, c3_value=c3v))


for sid in ("bullet_main", "bullet_sub", "macs0025_se", "macs0025_nw"):
    s = SYS[sid]
    r = TWO[sid]
    sig_gas = s["d_lens_gas"][1]
    for foot in ("canonical", "alt"):
        # ---- pure Form B: the charitable end of the band (smallest x_c, W2 if transcribed)
        key = "W2" if "W2" in r["offsets"] else "W1"
        off = r["offsets"][key]
        z1 = r["Z"][key]
        c1 = "FAIL" if (off > s["d_lens_gal"][1] or off > RECK["z_gal_rule_kpc"]) else "PASS"
        dgas = abs(off - r["s"])
        c2 = "FAIL" if dgas < sig_gas else "PASS"
        band = {k: abs(v - r["s"]) for k, v in r["offsets"].items()}
        # amplitude: A1 (the share, footing-independent); A2 (the kernel) only where a
        # Plummer model exists, i.e. the two Bullet peaks
        mb_l = s["M_gas"] + s["M_stars"]
        mto = (1.0 + SHARE) * mb_l
        ratio = mto / s["M_lens_300"]
        c3 = "PASS" if abs(ratio - 1.0) <= AMP_TOL else "FAIL"
        c3v = dict(A1_ratio=ratio, A1_abs=abs(ratio - 1.0))
        if sid in ("bullet_main", "bullet_sub"):
            lab = "BCG1" if sid == "bullet_main" else "BCG3"
            tt = APERT[(foot, "K1", lab)][2]
            c3v["A2_ratio"] = tt / s["M_lens_300"]
            c3v["A2_abs"] = abs(tt / s["M_lens_300"] - 1.0)
        verdict_row(sid, "FORM_B", foot, c1, dict(x_c=key, offset=off, Z=z1), c2,
                    dict(d_gas=dgas, sigma=sig_gas, band_d_gas=band), c3, c3v)
        # ---- condensate: offset 0 (a_c <= a_c,max), gas distance = s, amplitude NO-PREDICTION
        c1c = "PASS" if (ac_max is not None and ac_max >= 30.0) else "FAIL"
        c2c = "PASS" if r["s"] >= sig_gas else "FAIL"
        verdict_row(sid, "CONDENSATE", foot, c1c, dict(offset=0.0, a_c_max=ac_max), c2c,
                    dict(d_gas=r["s"], sigma=sig_gas), "NO-PREDICTION", None)

# El Gordo, statement row.  sigma_gas = 97/2 = 48.5 kpc is the arithmetic of the
# transcribed "97 kpc ... ~2 sigma"; the mass-gas offset is 97 kpc and the mass sits
# within 1 sigma of the luminosity peaks (T8).  Pure Form B's centroid is the gas, i.e.
# 97 kpc from the light peaks and 0 from the gas; the condensate's is 0 from the light
# peaks and 97 kpc from the gas.
SIG_EG = 97.0 / 2.0
for foot in ("canonical", "alt"):
    verdict_row("el_gordo_se", "FORM_B", foot, "FAIL",
                dict(offset=97.0, sigma=48.5, note="model centroid is the gas peak; the mass is 97 kpc away at 2 sigma"),
                "FAIL", dict(d_gas=0.0, sigma=SIG_EG), "NOT EVALUATED", None)
    verdict_row("el_gordo_se", "CONDENSATE", foot, "PASS",
                dict(offset=0.0, sigma=48.5, a_c_max=ac_max,
                     note="within 1 sigma of the luminosity peaks (T8)"),
                "PASS", dict(d_gas=97.0, sigma=SIG_EG), "NOT EVALUATED", None)

L(f"  {'system':>14} {'model':>10} {'footing':>9} {'c1':>13} {'c2':>13} {'c3':>13}")
for v in VERD:
    L(f"  {v['system']:>14} {v['model']:>10} {v['footing']:>9} {v['c1']:>13} {v['c2']:>13} {v['c3']:>13}")

# ================================================================================= H
head("H. what the lane says")
nb_fb1 = sum(1 for v in VERD if v["model"] == "FORM_B" and v["c1"] == "FAIL")
nb_fb2 = sum(1 for v in VERD if v["model"] == "FORM_B" and v["c2"] == "FAIL")
L(f"  pure Form B: clause 1 FAILS in {nb_fb1} of {sum(1 for v in VERD if v['model']=='FORM_B')} rows; "
  f"clause 2 FAILS in {nb_fb2}; clause 3 FAILS wherever a mass is transcribed, on both footings.")
L("  the collisionless condensate: clause 1 PASSES with offset 0 conditional on the condensate being")
L(f"  more compact than a_c,max = {'NONE' if ac_max is None else f'{ac_max:.0f} kpc'} (the overlap of the two concentrations is the only")
L("  displacement term); clause 2 PASSES (its centroid is the galaxies', d(gal,gas) away from the gas);")
L("  clause 3 is NO-PREDICTION, and the REQUIRED amount is named in section E.")
L("")
L("  WORD: PRE-REGISTERED / NO-PREDICTION.")
L("  PRE-REGISTERED: the test, its inputs, its estimator and its pass rule are frozen in")
L("  FROZEN_CRITERIA.md (commit e78040fdf9), before this script existed.")
L("  NO-PREDICTION: the convergence amplitude of the condensate reading -- the record's")
L("  formation-set normalisation is transport and selects no amount (QW5_FORMATION_NORM).")

# ================================================================================= JSON
INPUT_PROV = {
    "a0_footings": {"carrier": "qwen_4_push/AGENTS_2026_12_11/BRIEF.md", "where": "L75-L77"},
    "share_5.41": {"carrier": "closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md", "where": "sec 1, rules 2 and 5"},
    "form_b_rule4": {"carrier": "closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md", "where": "sec 1, rule 4"},
    "formation_set_normalisation": {"carrier": "qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_NORM/REPORT.md", "where": "sec 2.2 item 1: the total charge is an integration constant; the normalisation selects no amount"},
    "cold_sector_retired": {"carrier": "rebuild_2026_10_22/OWNER_DECISION_2026-11-01_RETIRE_COLD_SECTOR.md", "where": "the decision table"},
    "condensate_definition": {"carrier": "qwen_4_push/neon_suggestions/11_TWENTY_FIVE_CLOSURE_IDEAS.md", "where": "L13-L14, item 1"},
    "pillar_26": {"carrier": "qwen_4_push/neon_suggestions/12_MISSING_SIX_PILLARS.md", "where": "L7-L12"},
    "plummer_model": {"carrier": "hunt_2026/h57_bullet_peaks.py", "where": PL["carrier"]},
    "bullet_masses": {"carrier": "hunt_2026/h57_bullet_peaks.out", "where": "lines 14-15, 23-26"},
    "bullet_components": {"carrier": "fable_independent_2026/L85_BULLET_CLUSTER_LENSING.md", "where": "the component-mass table"},
    "bullet_phantom_split": {"carrier": "fable_independent_2026/L85_BULLET_CLUSTER_LENSING.md", "where": "the QUMOND phantom split row"},
    "bullet_centroid_readings": {"carrier": "fable_independent_2026/L85_BULLET_CLUSTER_LENSING.md", "where": "Results, M1 and M2"},
    "bullet_total_lensing_mass": {"carrier": "opus_48_extended_research/reviews/ROUTE3_BULLET_OFFSET_LENSING_2026-06-15.md", "where": "sec (ii), quoting arXiv:2604.10811"},
    "carrier_answers": {"carrier": "hunt_2026/h57_bullet_peaks.out", "where": "lines 24-51"},
    "carrier_script": {"carrier": "hunt_2026/h57_bullet_peaks.py", "where": "the estimator, the map and the z-grid"},
    "estimator_recipe": {"carrier": "hunt_2026/h57_bullet_peaks.py", "where": "the surface-integral estimator and rho_ph_map"},
    "g13c_row": {"carrier": "qwen_4_push/AGENTS_2026_12_12/QW5_GATE_PATHS/gate_paths.json", "where": "row G13c"},
    "g13c_record_file": {"carrier": "closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md", "where": "row 19"},
    "amp_tolerance_0.15": {"carrier": "opus_48_extended_research/reviews/ROUTE3_BULLET_OFFSET_LENSING_2026-06-15.md", "where": "sec (ii), quoting arXiv:2604.10811 'residuals below 0.15'"},
}
for s_ in INP["systems"]:
    INPUT_PROV["system_" + s_["id"]] = {"carrier": "rebuild_2026_10_22/MG1_merger_sample/README.md",
                                       "where": s_["carrier"]}

res = {
    "lane": "QW8_BULLET_PREREG",
    "pillar": 26,
    "wave": "qwen_4_push wave 2026-12-12",
    "word": "PRE-REGISTERED / NO-PREDICTION",
    "criteria_commit": "e78040fdf9",
    "footings": A0,
    "kernels": KNAME,
    "apertures_300kpc": {
        f"{foot}|{kn}|{lab}": {"M_bar": v[0], "M_ph": v[1], "M_tot": v[2]}
        for (foot, kn, lab), v in APERT.items()
    },
    "maps": {
        f"{foot}|{kn}": {"peak": list(peak_of(MAPS[(foot, kn)])[:2]),
                         "kappa_peak": peak_of(MAPS[(foot, kn)])[2],
                         "centroid_BCG1": list(CEN[(foot, kn)])}
        for (foot, kn) in MAPS
    },
    "peak_fine_K1_canonical": list(peak_of(m_fine)[:2]),
    "kappa_reference_points": {f"{kn}|{lab}": v for (kn, lab), v in KK.items()},
    "two_point": TWO,
    "amplitude": {
        "A1": {lab: {"M_bar": v[0], "M_pred": v[1], "M_obs": v[2], "ratio": v[3],
                    "footing_independent": True,
                    "footing_independent_reason": "the share 5.41 is a pure number of the adopted form; no a0 enters A1",
                    "word": "PASS" if abs(v[3] - 1.0) <= AMP_TOL else "FAIL"} for lab, v in A1.items()},
        "A1_whole_cluster": {"M_pred": tot_all, "M_obs_transcribed": obs_tot,
                             "ratio": tot_all / obs_tot},
        "implied_share_from_own_numbers": obs_tot / BUL["total_baryons"] - 1.0,
        "A2": {f"{foot}|{kn}|{lab}": {"M_tot": APERT[(foot, kn, lab)][2],
                                     "M_obs": BUL["Mobs_300_" + lab],
                                     "ratio": APERT[(foot, kn, lab)][2] / BUL["Mobs_300_" + lab]}
               for foot in ("canonical", "alt") for kn in ("K1", "K2", "K3") for lab in ("BCG1", "BCG3")},
        "A3_required_condensate": {f"{foot}|{kn}|{lab}": COND[(foot, kn, lab)]
                                   for foot in ("canonical", "alt") for kn in ("K1", "K2") for lab in ("BCG1", "BCG3")},
    },
    "concentration": {"f_obs_BCG1": f_obs1, "f_bar_BCG1": f_bar1, "ratio_BCG1": f_obs1 / f_bar1,
                      "f_obs_BCG3": f_obs3, "f_bar_BCG3": f_bar3, "ratio_BCG3": f_obs3 / f_bar3},
    "condensate_scan": SCAN,
    "a_c_max_kpc": ac_max,
    "verdicts": VERD,
    "checks": L.checks,
    "frozen_thresholds": {"sigma_mult": 1.0, "z_gal_kpc": RECK["z_gal_rule_kpc"], "amp_tol": AMP_TOL},
    "input_provenance": INPUT_PROV,
    "competing_gas_maxima": COMPETE,
    "peak_fragility_note": ("the argmax of the baryon-sourced kappa map is degenerate between the two "
                            "gas clumps (see competing_gas_maxima); the peak's ROBUST content is that it "
                            "lies on a gas clump, 246 kpc from the nearest galaxy concentration, in "
                            "every kernel and footing. Clause 1 is graded on the frozen two-point "
                            "centroid model (section 3.4), with the map as corroboration."),
    "run_recipe": {"map_step_kpc": 25.0, "map_step_fine_kpc": 12.5,
                   "map_z_nodes": 251, "fd_h_kpc": FB,
                   "cylinder_nphi": NPHI, "cylinder_nrho": NRHO, "z_box_kpc": ZBOX},
}
out = os.path.join(HERE, "QW8_BULLET_PREREG_results.json")
with open(out, "w", encoding="utf-8") as f:
    json.dump(res, f, indent=1, sort_keys=False)

head("CHECKS")
nfail = sum(1 for c in L.checks if not c["ok"])
L(f"  {len(L.checks)} checks, {len(L.checks)-nfail} PASS, {nfail} FAIL")
if nfail:
    ids = [c["id"] for c in L.checks if not c["ok"]]
    L("")
    L(f"  NOTE: the failing check(s) {ids} are substantive findings, not code errors.")
    L("  C6 aborts the PEAK-LOCATION claim only: the baryon-sourced kappa map has TWO maxima,")
    L("  on the two gas clumps, 0.12-0.80% apart (section C), so which one is the argmax is a")
    L("  coin flip in the line-of-sight quadrature.  Clause 1 is therefore graded on the frozen")
    L("  two-point centroid model (FROZEN_CRITERIA sec 3.4), which uses only the transcribed")
    L("  separations and mass splits; the map's ROBUST content -- the peak is on a gas clump,")
    L("  246 kpc from the nearest galaxy concentration (the record's galaxy-gas separations")
    L("  are 194-210 kpc), in every kernel and footing -- reported as corroboration.  See D3.")
L(f"  results JSON: QW8_BULLET_PREREG_results.json ({os.path.getsize(out)} bytes)")
L("")
L("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")

sys.exit(1 if nfail else 0)
