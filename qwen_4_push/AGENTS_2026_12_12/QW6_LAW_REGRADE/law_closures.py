#!/usr/bin/env python3
"""QW6_LAW_REGRADE · law_closures.py — the two closures, frozen as functions.

CAN  (canonical, AG4 T2/T3/T4):      gbar = g^2/(g+a0),   g = (gbar + sqrt(gbar^2+4 a0 gbar))/2
QUAD (n=2 half-capacity, AG4 T7_n2):  g^2 - gbar^2 = a0 gbar,  g = sqrt(gbar^2 + a0 gbar)

All arguments are SI unless the name says `_x` (units of a0).  `nu_*` take y = gbar/a0 and
return g/gbar.  The closure changes the interpolation, never the footing.

This module is a library only: it prints nothing on import.  The self-test is in
`qw6_regrade.py` (control C4) and in `adapters/` for each row.
"""
import math

A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}

# ------------------------------------------------------------------ closures
def nu_can(y):
    """g/gbar for y = gbar/a0; canonical.  Array-safe."""
    return 0.5 + math.sqrt(0.25) if False else _nu_can_impl(y)

def _nu_can_impl(y):
    # scalar or array; no numpy import at module level so the file stays light
    if isinstance(y, (int, float)):
        return 0.5 + math.sqrt(0.25 + 1.0 / y)
    out = []
    for v in y:
        out.append(0.5 + math.sqrt(0.25 + 1.0 / v))
    return out

def nu_quad(y):
    """g/gbar for y = gbar/a0; n=2 half-capacity.  Array-safe."""
    if isinstance(y, (int, float)):
        return math.sqrt(1.0 + 1.0 / y)
    return [math.sqrt(1.0 + 1.0 / v) for v in y]

def g_can(gbar, a0):
    """total g from gbar, canonical root (scalar)."""
    return 0.5 * (gbar + math.sqrt(gbar * gbar + 4.0 * a0 * gbar))

def g_quad(gbar, a0):
    """total g from gbar, n=2 root (scalar)."""
    return math.sqrt(gbar * gbar + a0 * gbar)

def gbar_of_g_can(g, a0):
    """inverse of g_can: gbar = g^2/(g+a0)."""
    return g * g / (g + a0)

def gbar_of_g_quad(g, a0):
    """inverse of g_quad: gbar = (-a0 + sqrt(a0^2 + 4 g^2))/2."""
    return 0.5 * (-a0 + math.sqrt(a0 * a0 + 4.0 * g * g))

CLOSURE = {"CAN": (nu_can, g_can), "QUAD": (nu_quad, g_quad)}
INV = {"CAN": gbar_of_g_can, "QUAD": gbar_of_g_quad}

def nu(kind, y):
    return CLOSURE[kind][0](y)

def g_of_gbar(kind, gbar, a0):
    return CLOSURE[kind][1](gbar, a0)

def a0_of(foot):
    return A0[foot]

# ------------------------------------------------------------------ exact high-/deep-g helpers
def high_g_offset(kind, gbar, a0):
    """g - gbar at a given gbar; CAN -> a0 (1 - a0/gbar + ...), QUAD -> a0/2 (1 - a0/(4 gbar) + ...)."""
    return g_of_gbar(kind, gbar, a0) - gbar

def deep_lead(kind, gbar, a0):
    """leading deep-MOND value sqrt(a0 gbar) for either closure (identical at leading order)."""
    return math.sqrt(a0 * gbar)

# ------------------------------------------------------------------ identities (C4)
def identities(tol=1e-12):
    """Return a dict of the frozen identities I1-I6, each with its measured value and pass flag."""
    out = {}
    a0c = A0["canonical"]
    r_c = g_can(a0c, a0c) / a0c
    r_q = g_quad(a0c, a0c) / a0c
    out["I1"] = dict(can=r_c, quad=r_q,
                     target_can=0.5 * (1.0 + math.sqrt(5.0)),
                     target_quad=math.sqrt(2.0),
                     pass_=abs(r_c - 0.5 * (1.0 + math.sqrt(5.0))) < tol
                           and abs(r_q - math.sqrt(2.0)) < tol)
    # I2 high-g offsets at gbar/a0 = 1e6
    gb = 1e6 * a0c
    oc = high_g_offset("CAN", gb, a0c) / a0c
    oq = high_g_offset("QUAD", gb, a0c) / a0c
    out["I2"] = dict(gbar_over_a0=1e6, can=oc, quad=oq,
                     pass_=abs(oc - (1.0 - 1e-6)) < 1e-3 and abs(oq - (0.5 - 0.125e-6)) < 1e-3)
    # I3 deep limit
    gb2 = 1e-10 * a0c
    lc = g_can(gb2, a0c) / math.sqrt(a0c * gb2)
    lq = g_quad(gb2, a0c) / math.sqrt(a0c * gb2)
    out["I3"] = dict(gbar_over_a0=1e-10, ratio_can=lc, ratio_quad=lq,
                     pass_=abs(lc - 1.0) < 1e-4 and abs(lq - 1.0) < 1e-4)
    # I4 ordering on a frozen grid
    grid = [10.0 ** e for e in range(-6, 7)]
    diffs = [nu_can(y) - nu_quad(y) for y in grid]
    out["I4"] = dict(grid=grid, min_diff=min(diffs), max_diff=max(diffs),
                     pass_=min(diffs) > 0.0)
    # I5 not the same law: substitute the QUAD root into the CAN polynomial
    import sympy as sp
    gb, u, a = sp.symbols("gb u a", positive=True)
    quad_root = -gb + sp.sqrt(gb * gb + a * gb)          # u/a0 for n=2
    resid = sp.simplify((quad_root ** 2 + gb * quad_root - a * gb))
    can_at_quad = sp.simplify((quad_root ** 2 + 2 * gb * quad_root - a * gb))
    out["I5"] = dict(can_poly_at_quad_root=str(resid), quad_poly_at_quad_root=str(can_at_quad),
                     pass_=sp.simplify(can_at_quad) == 0 and sp.simplify(resid) != 0)
    # I6 same a0 per footing
    out["I6"] = dict(a0=A0, pass_=A0["canonical"] != A0["alt"])
    return out


if __name__ == "__main__":
    import json
    print(json.dumps(identities(), indent=1, default=str))
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
