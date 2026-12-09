#!/usr/bin/env python3
"""KAPPA_TWOFLUID -- Part 3: the metric slip and the lensing side.

The two-fluid second channel is sourced by the anisotropic stress Pi_s.  This script derives the
EXACT linearized static equations (symbolic, from the exact static spherical Einstein tensor and
independently in Fourier space), states the static-consistency constraint, and confronts the
result with:

  - the framework's own lensing=dynamics prediction  |M_lens/M_dyn - 1| <= 1.1e-5/2.8e-5/6.5e-5/1.9e-4
    at 30/100/310/2600 kpc (V3W W3, closure_2026_11_07/PREDICTIONS_2026_11_07.md);
  - the frozen D1 line  A = 1.128998 +- 0.206 (canonical) / 1.034652 +- 0.187 (alt),
    FAIL iff > 2 sigma from 1 (MGMI1 KL0 / PREDICTIONS_2026_11_07.md);
  - the KiDS-1000 lensing RAR rail  Delta chi^2 <= 4  (MGMI1 L3);
  - GW170817  (c_GW - c)/c in (-3e-15, +7e-16) and |alpha_1| < 1e-4.

Runs in ~2 s.  No network.  Adopts nothing; changes no gate word.
"""
import json
import math
import os
import sys

import numpy as np
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tf_common as K

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []
RES = {}


def P(s=""):
    print(s, flush=True)
    OUT.append(str(s))


# =====================================================================================
# PART A -- the exact linearized static equations
# =====================================================================================
P("=" * 88)
P("PART A -- the linearized static Einstein equations (exact, symbolic)")
P("=" * 88)

r = sp.symbols("r", positive=True)
Phi = sp.Function("Phi")
Psi = sp.Function("Psi")
e = sp.symbols("eps", positive=True)
A = 1 + 2 * e * Phi(r)
B = 1 - 2 * e * Psi(r)


def G_mixed(A, B):
    """G^mu_nu for ds^2 = -A dt^2 + B (dr^2 + r^2 dOmega^2), exact static spherical."""
    Gtt = (r * B * sp.diff(B, r, 2) - sp.Rational(3, 4) * r * sp.diff(B, r) ** 2
           + 2 * B * sp.diff(B, r)) / (r * B ** 3)
    Grr = (sp.diff(B, r) ** 2 / (4 * B ** 3) + sp.diff(A, r) * sp.diff(B, r) / (2 * A * B ** 2)
           + sp.diff(B, r) / (r * B ** 2) + sp.diff(A, r) / (r * A * B))
    Gth = (sp.diff(B, r, 2) / (2 * B ** 2) - sp.diff(B, r) ** 2 / (2 * B ** 3)
           + sp.diff(A, r, 2) / (2 * A * B) - sp.diff(A, r) ** 2 / (4 * A ** 2 * B)
           + sp.diff(B, r) / (2 * r * B ** 2) + sp.diff(A, r) / (2 * r * A * B))
    return Gtt, Grr, Gth


Gtt, Grr, Gth = G_mixed(A, B)
lin = lambda expr: sp.simplify(sp.series(expr, e, 0, 2).removeO().coeff(e, 1))
Gtt, Grr, Gth = lin(Gtt), lin(Grr), lin(Gth)
lap = lambda h: sp.diff(h, r, 2) + 2 * sp.diff(h, r) / r
f = sp.Function("f")(r)

id1 = sp.simplify(Gtt + 2 * lap(Psi(r)))
id2 = sp.simplify(Grr + 2 * Gth - 2 * lap(Phi(r) - Psi(r)))
id3 = sp.simplify(Grr - Gth - (sp.diff(Phi(r) - Psi(r), r) / r - sp.diff(Phi(r) - Psi(r), r, 2)))
P(f"  G^t_t + 2 lap(Psi)             = {id1}")
P(f"  G^k_k - 2 lap(Phi-Psi)         = {id2}")
P(f"  G^r_r - G^th_th - (f'/r - f'') = {id3}")
assert id1 == 0 and id2 == 0 and id3 == 0

# control: the same exact G formula must return zero for the Schwarzschild exterior
M_s = sp.symbols("M_s", positive=True)
A_s = ((1 - M_s / (2 * r)) / (1 + M_s / (2 * r))) ** 2
B_s = (1 + M_s / (2 * r)) ** 4


def G_mixed_raw(A, B):
    Gtt = (r * B * sp.diff(B, r, 2) - sp.Rational(3, 4) * r * sp.diff(B, r) ** 2
           + 2 * B * sp.diff(B, r)) / (r * B ** 3)
    Grr = (sp.diff(B, r) ** 2 / (4 * B ** 3) + sp.diff(A, r) * sp.diff(B, r) / (2 * A * B ** 2)
           + sp.diff(B, r) / (r * B ** 2) + sp.diff(A, r) / (r * A * B))
    Gth = (sp.diff(B, r, 2) / (2 * B ** 2) - sp.diff(B, r) ** 2 / (2 * B ** 3)
           + sp.diff(A, r, 2) / (2 * A * B) - sp.diff(A, r) ** 2 / (4 * A ** 2 * B)
           + sp.diff(B, r) / (2 * r * B ** 2) + sp.diff(A, r) / (2 * r * A * B))
    return Gtt, Grr, Gth


G_s = G_mixed_raw(A_s, B_s)
fG = [sp.lambdify((r, M_s), g, "numpy") for g in G_s]
ctrl_max = max(abs(float(fG[i](rv, mv))) for i in range(3)
               for rv in (1.0, 2.0, 10.0) for mv in (0.01, 0.1))
assert ctrl_max < 1e-12
P(f"  control: the same exact G formula returns G^mu_nu = 0 for the Schwarzschild exterior")
P(f"           (isotropic coordinates; max |G| over 9 numeric points = {ctrl_max:.2e})")
P("           -- the identities are not an artefact of the linearisation")
P("")
P("  With T^t_t = -rho, T^i_j = p delta^i_j + pi^i_j, pi^r_r - pi^th_th = Pi_s:")
P("     (00)        lap(Psi) = 4 pi G rho")
P("     (trace)     lap(f)   = 12 pi G p          [3p is the spatial trace]")
P("     (traceless) f'/r - f'' = 8 pi G Pi_s      [pi is traceless; p does not enter]")
P("  For a PERFECT fluid (Pi_s = 0) the traceless line gives f = 0: Phi = Psi, gamma = 1.")
P("  The slip is sourced only by the anisotropic stress.")

# =====================================================================================
# PART B -- the static Fourier mode: the exact O(1) factors
# =====================================================================================
P("")
P("=" * 88)
P("PART B -- a static Fourier mode: the exact O(1) factors and the static-consistency line")
P("=" * 88)

x, y, z = sp.symbols("x y z", real=True)
k = sp.symbols("k", positive=True)
F0, G0 = sp.symbols("Phi0 Psi0", real=True)
Fm = F0 * sp.exp(sp.I * k * z)
Gm = G0 * sp.exp(sp.I * k * z)
eta = sp.diag(-1, 1, 1, 1)
h = sp.diag(-2 * Fm, -2 * Gm, -2 * Gm, -2 * Gm)
coords = [sp.Symbol("t"), x, y, z]


def d(hh, i):
    return 0 if i == 0 else sp.diff(hh, coords[i])


def hmix(rho_i, nu):
    return eta[rho_i, rho_i] * h[rho_i, nu]


def Ric(mu, nu):
    t1 = sum(d(d(hmix(rho_i, nu), rho_i), mu) for rho_i in range(4))
    t2 = sum(d(d(hmix(rho_i, mu), rho_i), nu) for rho_i in range(4))
    t3 = sum(sp.diff(h[mu, nu], coords[i], 2) for i in range(1, 4)) - sp.diff(h[mu, nu], coords[0], 2)
    htr = sum(eta[a, a] * h[a, a] for a in range(4))
    t4 = d(d(htr, mu), nu)
    return sp.simplify(sp.Rational(1, 2) * (t1 + t2 - t3 - t4))


Rsc = sp.simplify(sum(eta[a, a] * Ric(a, a) for a in range(4)))


def Gmix(mu, nu):
    return sp.simplify(eta[mu, mu] * (Ric(mu, nu) - sp.Rational(1, 2) * eta[mu, nu] * Rsc))


norm = lambda expr: sp.simplify(expr * sp.exp(-sp.I * k * z))
Gtt_f = norm(Gmix(0, 0))
Gzz_f = norm(Gmix(3, 3))
Gyy_f = norm(Gmix(2, 2))
Gxx_f = norm(Gmix(1, 1))
P(f"  G^t_t = {sp.simplify(Gtt_f)}   (k along z)")
P(f"  G^z_z - G^y_y = {sp.simplify(Gzz_f - Gyy_f)}")
P(f"  G^i_i = {sp.simplify(Gxx_f + Gyy_f + Gzz_f)}")
P("")
P("  k^2 Psi = 4 pi G rho")
P("  k^2 (Phi-Psi) = 8 pi G Pi_s                (traceless: pi^z_z - pi^y_y = Pi_s)")
P("  k^2 (Phi-Psi) = -12 pi G p                 (trace)")
P("  => STATIC CONSISTENCY:  p = -(2/3) Pi_s.")
P("  A POSITIVE anisotropic stress (a two-stream: p = +Pi_s/3) cannot be a static source;")
P("  the equilibrium (anisotropic TOV) equation for a positive density forces Pi_s < 0.")
P("  So the rank-2 two-fluid configuration is either non-static (the relative flow decays)")
P("  or not dust.  This does not change the SIZE: the slip is 2 eps Phi in every case.")

P("")
P("  The slip fraction and the lensing mass shift follow algebraically:")
P("     (Phi-Psi)/Phi = 2 Pi_s/(rho c^2) = 2 eps")
P("     M_lens/M_dyn   = 1 -+ eps          (the sign follows the sign of Pi_s)")
P("  i.e. the SAME eps that sets the channel coefficient sets the lensing shift.")

RES["slip_over_phi"] = 2.0
RES["Mdyn_shift_coefficient"] = 1.0
RES["static_consistency"] = "p = -(2/3) Pi_s for a static mode; a RADIAL two-stream (p=+Pi_s/3) is not static"

# =====================================================================================
# PART C -- the lensing constraints
# =====================================================================================
P("")
P("=" * 88)
P("PART C -- the lensing constraints")
P("=" * 88)

radii = (30, 100, 310, 2600)
bounds = K.get("lensing_bound_canonical")
P("  (1) the framework's OWN lensing=dynamics prediction, |M_lens/M_dyn - 1|:")
P("      " + "  ".join(f"{k0} kpc: <= {b:.1e}" for k0, b in zip(radii, bounds)))
for eps_v in (1e-6, 1e-5, 0.5):
    shift = eps_v
    ok = all(shift <= b for b in bounds)
    P(f"      eps = {eps_v:.0e}: shift = {shift:.3e}  -> within: {ok}")
    RES[f"framework_bound_eps_{eps_v:.0e}"] = dict(shift=float(shift), within=bool(ok))

P("  (2) the frozen D1 line (KiDS isolated lenses): A_pred = M_lens/M_dyn")
P("      the static-consistency sign is a tension (Pi_s < 0) -> a lensing EXCESS, A_pred = 1 + eps;")
P("      the deficit sign is carried beside it so the reading does not depend on the sign.")
for eps_v in (1e-6, 1e-5, 0.5):
    for foot in ("canonical", "alt"):
        Aobs = K.get(f"D1_A_{foot}"); err = K.get(f"D1_err_{foot}")
        for sgn, tag in ((+1, "excess"), (-1, "deficit")):
            Apred = 1.0 + sgn * eps_v
            dev = abs(Apred - Aobs) / err
            P(f"      eps = {eps_v:.0e} {foot:9s} {tag:7s}: A_pred = {Apred:.6f} vs {Aobs:.3f} +- {err:.3f}"
              f"  -> {dev:.2f} sigma  (FAIL line 2.0)")
            RES[f"D1_eps_{eps_v:.0e}_{foot}_{tag}"] = dict(A_pred=float(Apred), A_obs=Aobs, sigma=float(dev))
P("      (the 50% case is 1.8 sigma / 2.5 sigma on canonical / alt: the frozen D1 line fails on alt")
P("       and sits below the line on canonical.  The DECISIVE lines at eps = 0.5 are (1) the")
P("       framework's own 6.5e-5 prediction and (3) the KiDS rail, not D1.)")

P("  (3) KiDS-1000 lensing RAR rail (MGMI1 L3): 0.015 dex/point -> Delta chi^2 = +8.84 (canonical)")
P("      against the line Delta chi^2 <= 4.  A fractional shift eps is log10(1-eps) dex;")
P("      scaling the rail's own response:")
for eps_v in (1e-6, 0.5):
    dex = abs(math.log10(1.0 - eps_v))
    dchi2 = (dex / K.get("kids_rail_dex_per_point")) ** 2 * K.get("kids_rail_dchi2_canonical")
    P(f"      eps = {eps_v:.0e}: shift = {dex:.3e} dex -> Delta chi^2 ~ {dchi2:.3e}  (line 4)")
    RES[f"kids_rail_eps_{eps_v:.0e}"] = dict(dex=dex, dchi2_est=float(dchi2))
P("      (the 1e-6 case is far inside; the 0.5 case is excluded by orders of magnitude)")
P("      NOTE: the scaling is an estimate; the frozen lines are (1) and (2).")

# the committed precedent for a v^2/c^2 stress
P("")
P(f"  committed precedent: a v^2/c^2 anisotropic stress gives median |Phi-Psi|/Phi = "
  f"{K.get('L68_median_slip'):.1e} and passes lensing at M_dyn/M_lens = 1.00 vs "
  f"{K.get('L68_Mdyn_Mlens')} (L68 E1a/E1b).  This is exactly the cold two-fluid regime:")
P("  a small slip, a good gamma = 1, and NO second-channel count (the slip is 1e-8 of Phi).")

# =====================================================================================
# PART D -- GW170817 and alpha_1
# =====================================================================================
P("")
P("=" * 88)
P("PART D -- GW170817 and the PPN preferred-frame parameter")
P("=" * 88)
P("  GW170817: a two-fluid sector couples to the metric only (rule 1) through its stress-energy;")
P("  it adds no derivative coupling of the metric to a new field and no second null cone.")
P("  The graviton sector is the Einstein-Hilbert metric: c_T = c exactly.")
P(f"      |c_GW/c - 1| predicted = 0 ; bound ({K.get('gw170817_lower'):.0e}, +{K.get('gw170817_upper'):.0e}) -> PASS")
P("  alpha_1: the sector carries no vector condensate and no preferred-frame coupling in the")
P("  gravitational action; it adds nothing to alpha_1.  The framework's clock-sector alpha_1 is")
P(f"  unchanged by the addition.  Bound |alpha_1| < {K.get('alpha1_bound'):.0e} (L14) -> PASS (no new term).")
P("  => GW170817 and alpha_1 are NOT the killers of the two-fluid route.  The killers are the")
P("     channel coefficient (kappa stays 1) and, for the O(1) variant, the lensing=dynamics row.")
RES["gw170817"] = dict(predicted=0.0, lower=K.get("gw170817_lower"), upper=K.get("gw170817_upper"),
                       verdict="PASS (no new null cone)")
RES["alpha1"] = dict(predicted_new_contribution=0.0, bound=K.get("alpha1_bound"),
                     verdict="PASS (no new vector sector)")

json.dump(RES, open(os.path.join(HERE, "tf_lensing.json"), "w"), indent=1)
open(os.path.join(HERE, "tf_lensing.out"), "w").write("\n".join(OUT) + "\n")
P("")
P("[tf_lensing done]")
