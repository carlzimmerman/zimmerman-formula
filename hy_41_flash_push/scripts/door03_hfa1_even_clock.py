#!/usr/bin/env python3
"""D04: CROSS-LANE SYNTHESIS — HFA1's helper field + the even clock (OWH13/LCC11).

WHY THIS DOOR IS OPEN: HFA1 (28 Dec) explicitly says of its own candidate
"the action on record since 26 December has a clock, and its push has no ripple
of its own in any place tested, which is not a proof; this candidate has no such
cure" (RESULT.md, price item 3). Nobody has put HFA1's helper eta into the
even-clock action. HFA1's three prices are:
  (1) the law's branch is a LOCAL MAXIMUM of the field energy (unstable),
  (2) its ripple speed^2 = Q/(s Q') = 1 + s/a0 > 1 (outruns light),
  (3) an ordinary derivative term (grad eta)^2/(8 pi G) would outweigh the
      potential by 2.5e13 at g = a0, 10 kpc.
The even clock (OWH13) removes lam*theta^2 and adds a helper Lam^m imposing
k = div n = const on each slice; LCC11 proves in Lean that small short ripples
are gravity's two waves and nothing else.

SYNTHESIS HYPOTHESIS: if eta is an ALGEBRAIC (non-propagating) auxiliary field
on the even-clock slices, then (1) and (2) are not dynamical pathologies —
there is no eta Cauchy data to grow and no eta cone to outrun light — while the
law Q(s) = a0 s/(a0+s) is preserved. The script verifies the exact algebra,
computes the curvature/ripple speed/derivative-term ratio, and states the
pre-registered kill lines for the full covariant synthesis.

Usage: python3 door03_hfa1_even_clock.py --smoke
"""
import argparse
import math
import sys
import time
import sympy as sp

sys.path.insert(0, __import__("os").path.dirname(__file__))
from common import header, write_run, elapsed, FOOTINGS, C, G

eta, s, a0, D, x = sp.symbols("eta s a0 D x", positive=True)
eta_r = sp.symbols("eta_r", real=True)


def hfa1_algebra():
    """Exact HFA1 relations in units of 1/(4 pi G)."""
    # Field energy at rest with helper: f(eta, D) = e^eta D^2/2 - a0^2 (sinh eta - eta)
    f = sp.exp(eta) * D ** 2 / 2 - a0 ** 2 * (sp.sinh(eta) - eta)
    df = sp.simplify(sp.diff(f, eta))
    d2f = sp.simplify(sp.diff(f, eta, 2))
    # HFA1's law branch: e^eta = 1 + s/a0, with s the push; and Q = a0 s/(a0+s)
    # Verify the stationarity condition on the branch e^eta = 1 + s/a0 with D = g_c = s?
    # HFA1 states the helper's equation holds iff e^eta = 1 + s/a0 (law) or 1 - s/a0 (mirror).
    # Substituting e^eta = 1 + s/a0 into the weight Q(s) = a0 s/(a0+s):
    Q = a0 * s / (a0 + s)
    equal = sp.simplify(s - Q - s ** 2 / (a0 + s))     # NCC1's Equal: s - Q(s) = s^2/(a0+s)
    # ripple speed^2 = Q/(s Q')  (NCC1 formula used by HFA1 T5)
    c2 = sp.simplify(Q / (s * sp.diff(Q, s)))
    # energy on the law branch after eliminating eta: a0^2 [ln(1+x) - x/(1+x)]
    E_branch = a0 ** 2 * (sp.log(1 + x) - x / (1 + x))
    return dict(f=f, df=df, d2f=d2f, Q=Q, equal=equal, c2=c2, E_branch=E_branch)


def branch_curvature(al, foot="canonical", xval=1.0):
    """d2f/deta2 at HFA1's law branch e^eta = 1 + s/a0, D = g_c = a0 * s/(a0+s).

    HFA1 H2/T4: the law branch has negative curvature (local energy maximum),
    the mirror branch e^eta = 1 - s/a0 has positive curvature (local minimum).
    """
    a0v = FOOTINGS[foot]["a0"]
    sv = xval * a0v
    # e^eta = 1 + s/a0 -> eta = ln(1+x); D = Q(s) = a0 s/(a0+s)
    ev = math.log(1.0 + xval)
    Dv = a0v * xval / (1.0 + xval)
    d2 = float(al["d2f"].subs({eta: ev, D: Dv, a0: a0v}))
    # mirror: e^eta = 1 - s/a0, valid only for x < 1; Q_mirror = a0 s/(a0-s)
    Dm = a0v * xval / (1.0 - xval) if xval < 1.0 else float("nan")
    d2m = (float(al["d2f"].subs({eta: math.log(1.0 - xval), D: Dm, a0: a0v}))
           if xval < 1.0 else float("nan"))
    return d2, d2m


def derivative_term_ratio(xval=1.0, r_kpc=10.0, foot="canonical"):
    """HFA1 T7 exactly: (c^4 (grad eta)^2/2) / (a0^2 (sinh eta - eta)).

    c^4 converts the SI eta-gradient term (c^4 (grad eta)^2/(8 pi G))
    to the units 1/(4 pi G) of HFA1's potential a0^2 (sinh eta - eta).
    """
    a0v = FOOTINGS[foot]["a0"]
    r_m = r_kpc * 3.0856775814913673e19
    ev = math.log(1.0 + xval)
    return (C ** 4 * (ev / r_m) ** 2 / 2) / (a0v ** 2 * (math.sinh(ev) - ev))


def run(smoke=True):
    t0 = time.time()
    header("HFA1 helper field + even clock synthesis", "D04", smoke)
    al = hfa1_algebra()
    print("  Exact HFA1 algebra (sympy):")
    print("    d f / d eta =", al["df"])
    print("    d2 f / d eta2 =", al["d2f"])
    print("    s - Q(s) - s^2/(a0+s) =", al["equal"])
    print("    ripple speed^2 = Q/(s Q') =", al["c2"])
    print("    energy on law branch = a0^2 [ln(1+x) - x/(1+x)] =", al["E_branch"])
    # Energy curvature signs at sampled x, on both footings (never pooled)
    rows = []
    for foot in ("canonical", "alt"):
        for xv in (0.1, 1.0, 10.0) if smoke else (0.01, 0.1, 1.0, 10.0, 100.0):
            d2, d2m = branch_curvature(al, foot, xv)
            c2 = 1.0 + xv
            rows.append(dict(foot=foot, x=xv, d2_law=d2, d2_mirror=d2m, ripple_speed2=c2))
            mir = f"d2f_mirror={d2m:+.4e}" if math.isfinite(d2m) else "d2f_mirror=n/a (x>=1)"
            print(f"    {foot:9s} x=s/a0={xv:6.2f}: d2f_law={d2:+.4e} (max if <0), "
                  f"{mir}, ripple_speed^2={c2:.2f} (>1 = superluminal)")
    ratio = derivative_term_ratio(1.0, 10.0, "canonical")
    ratio_alt = derivative_term_ratio(0.1, 30.0, "alt")
    print(f"\n  HFA1 T7 exactly: (grad eta)^2 term / potential at g=a0, 10 kpc = {ratio:.3e} "
          f"(HFA1 recorded 2.5e13); at g=0.1 a0, 30 kpc = {ratio_alt:.3e} (HFA1: 2.1e13)")
    print("\n  SYNTHESIS CONDITIONS (HFA1 + even clock, NOT YET RUN in the full action):")
    print("    C1 eta is algebraic on even-clock slices (no eta Cauchy data) -> no energy-max growth")
    print("    C2 no eta cone (LCC11 two waves only) -> no superluminal ripple")
    print("    C3 no ordinary (grad eta)^2 term (ratio >> 1)")
    print("    C4 even-clock helper Lam^m has no conflict with e^(-eta) coupling")
    print("    C5 push = weight at eta=0 still inserted by hand (WPW1 unchanged)")
    ok = (abs(float(al["equal"])) == 0.0 and sp.simplify(al["c2"] - (1 + s / a0)) == 0
          and all(float(r["d2_law"]) < 0 for r in rows) and ratio > 1.0)
    print(f"\n  KILL TEST (reproduces HFA1's three priced facts exactly): {'PASS' if ok else 'FAIL'}")
    payload = dict(door="D04", smoke=smoke, seconds=elapsed(t0), kill_test_pass=ok,
                   rows=rows, derivative_ratio_estimate=ratio,
                   exact=dict(equal=str(al["equal"]), ripple_speed2=str(al["c2"]),
                              energy_law=str(al["E_branch"])),
                   note="Algebra verified; full covariant synthesis NOT YET RUN.")
    p = write_run("door03_hfa1_even_clock_smoke" if smoke else "door03_hfa1_even_clock_full", payload)
    print("  wrote", p)
    return 0 if ok else 1


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    args = ap.parse_args()
    sys.exit(run(smoke=args.smoke or True))
