#!/usr/bin/env python3
"""BREAKER, lane KTN1: quick checks of the walls in FROZEN_CRITERIA.md section 4. SI units.
Every function has one known answer and one control that must fail.
Run: python3 -B walls.py > walls.out        Control: WALLS_MUTATE=1 python3 -B walls.py > walls_MUTATE.out (must exit 1)
A law is given as nu(s) = g/g_N at s = g_N/a0. Information only; kappa = 1/2 stays FITTED; footings never pooled."""
import math, os, sys
import numpy as np

C, G, MS, AU, GYR, KPC = 299792458.0, 6.67430e-11, 1.98892e30, 1.495978707e11, 3.15576e16, 3.0856775814913673e19
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
RHO = {f: (2 * a / C)**2 / G for f, a in A0.items()}               # footing density: both a0 values are kappa = 1/2 by construction
LCK3 = {"canonical": (0.456, 0.053), "alt": (0.377, 0.044)}
PLANET = {"Mars": (1.52371034 * AU, 1.4e-15), "Saturn": (9.53667594 * AU, 7.0e-15)}   # distance, limit on extra pull (ARA4 S2)
SUN_PULL, SUN_LIMIT = 2.06e-7, 1.5 / (65.8 / 1.4e-13)               # Sun's pull by Jupiter; extra pull that leaves 1.5 m (HBI1 part C, linear)
Q2_DATA = {"2026": (1.6e-27, 1.8e-27), "2014": (3e-27, 3e-27)}      # Cassini tide, 1/s^2 (HBI1 part B)
G_GAL = 2.32e-10


def kappa(a0):
    """wall 1: {footing: (kappa, distance from LCK3 in errors, inside 2 errors)}"""
    out = {}
    for f in A0:
        k = a0 / (C * math.sqrt(G * RHO[f]))
        z = (k - LCK3[f][0]) / LCK3[f][1]
        out[f] = (k, z, abs(z) <= 2)
    return out


def settle(rho_m, q_over_m=1.0, r=8 * KPC, v=2.2e5):
    """wall 3: least time for a passive medium to lean by g/(4 pi G rho_m q/m) from rest, against one turn (both s).
    Goes as m/q: the charge acts once in the push on a piece and once in the weight it adds (corrected 21:20; first version had the root)"""
    return math.sqrt(2 / (4 * math.pi * G * rho_m)) / q_over_m, 2 * math.pi * r / v


def form_b(s):
    s = np.asarray(s, float)
    return (1 + np.sqrt(1 + 4 / s)) / 2


def usual(s):
    return 1 / (-np.expm1(-np.sqrt(s)))


def leftover(excess, a0):
    """wall 4: extra pull at the planets and on the Sun over its limit. excess(s) = nu(s) - 1, given directly to keep digits.
    Lone-body reading, no screen, no outside field"""
    out = {n: excess(G * MS / r**2 / a0) * G * MS / r**2 / lim for n, (r, lim) in PLANET.items()}
    out["Sun"] = excess(SUN_PULL / a0) * SUN_PULL / SUN_LIMIT       # only for laws that act body by body on the whole pull
    return out


XI, WX = np.polynomial.legendre.leggauss(80)
V = np.exp(np.linspace(math.log(1e-4), math.log(3e2), 4001))
WV = np.gradient(np.log(V)) * V


def tide(nu, eta):
    lo, hi = 1e-6, 1e4
    for _ in range(200):
        m = math.sqrt(lo * hi)
        lo, hi = (m, hi) if m * float(nu(np.array(m))) < eta else (lo, m)
    e, v, xi = math.sqrt(lo * hi), V[:, None], XI[None, :]
    s = np.sqrt(np.maximum(e * e + v**4 + 2 * e * v**2 * xi, 1e-24))
    f = (nu(s) - 1) * (e * (3 * xi - 5 * xi**3) + v**2 * (1 - 3 * xi**2))
    return 1.5 * float((f * WX[None, :] * WV[:, None]).sum())


def cassini(nu, a0):
    """wall 4: QUMOND tide of the Galaxy at Saturn, 1/s^2, and errors from both measured values"""
    q = -1.5 * a0**1.5 / math.sqrt(G * MS) * tide(nu, G_GAL / a0)
    return q, {k: (q - m) / e for k, (m, e) in Q2_DATA.items()}


def against_form_b(nu, x=(0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100)):
    """wall 6: pull of the law over form B's at the same g_N, in dex, at g_N/a0 = x; and the largest"""
    d = np.log10(nu(np.array(x, float)) / form_b(np.array(x, float)))
    return dict(zip(x, d)), float(np.abs(d).max())


if __name__ == "__main__":
    MUT = os.environ.get("WALLS_MUTATE") == "1"
    bad = []

    def check(name, ok, note):
        print(("PASS  " if ok else "FAIL  ") + name + "   " + note)
        if not ok:
            bad.append(name)

    print("walls.py" + ("  CONTROL: each input is spoiled; all six checks must fail" if MUT else ""))
    k = kappa(A0["canonical"] * (2 if MUT else 1))
    check("kappa: canonical a0 gives 1/2 inside LCK3", abs(k["canonical"][0] - .5) < 1e-9 and k["canonical"][2], str(k["canonical"]))
    t, turn = settle(RHO["canonical"] * (82000 if MUT else 1))
    check("settle: as thin as dark energy, 20.2 Gyr (MGE1)", abs(t / GYR - 20.2) < .2, f"{t / GYR:.3f} Gyr, one turn {turn / GYR:.3f} Gyr")
    t = settle(RHO["canonical"], 1 if MUT else 405)[0]
    check("settle: q/m = 405 brings it to 50 Myr (MGE1 section 2)", abs(t / GYR * 1000 - 50) < .5, f"{t / GYR * 1000:.2f} Myr")
    law = (lambda s: 1e-9 / s) if MUT else (lambda s: 2 / (s * (1 + math.sqrt(1 + 4 / s))))
    L = leftover(law, A0["canonical"])
    m = L["Mars"] * PLANET["Mars"][1] / A0["canonical"]
    check("planets: bare form B leaves a0 itself at Mars, over the limit", abs(m - 1) < 1e-3 and L["Mars"] > 1, f"{m:.6f} a0; times the limit " + str({n: f"{v:.3g}" for n, v in L.items()}))
    q = -1.5 * (1.02e-10)**1.5 / math.sqrt(G * MS) * tide(form_b if MUT else usual, 2.32e-10 / 1.02e-10)
    check("Cassini: usual relation gives the published 3.387e-26", abs(q / 3.387e-26 - 1) < .01, f"{q:.3e}")
    d = against_form_b(usual if MUT else form_b)[1]
    check("shape: form B against itself is zero", d < 1e-12, f"{d:.4f} dex")
    if not MUT:
        print("for reference:")
        for f, a in A0.items():
            print(f"  {f}: density {RHO[f]:.4e} kg/m^3; tide, form B {cassini(form_b, a)}; usual {cassini(usual, a)}")
        print("  usual relation over form B, dex:", {x: round(float(v), 4) for x, v in against_form_b(usual)[0].items()})
        print(f"  limit on an extra pull of the Sun {SUN_LIMIT:.2e} m/s^2")
    print("checks failed:", len(bad))
    sys.exit(1 if bad else 0)
