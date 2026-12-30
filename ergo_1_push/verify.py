#!/usr/bin/env python3
"""ERGO1 exact and numerical checks for the conditional calm-pull certificate.

The Lean file certifies the general implications. This script independently checks
the symbolic identities and evaluates the exact, zero-fitted-parameter edge/BTFR
consequences on the record's two footings. It is not a data fit and adopts nothing.

Usage:
  python3 -B ergo_1_push/verify.py
  python3 -B ergo_1_push/verify.py --mutate   # b=1.2 must fail the b=1 checks
"""

import argparse
import json
import math
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
OUT = HERE / "run"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mutate", action="store_true",
                        help="use b=1.2 in the numerical law checks; they must fail")
    args = parser.parse_args()
    b_numeric = 1.2 if args.mutate else 1.0
    checks = []

    def check(cid, claim, measured, threshold, ok):
        checks.append({
            "id": cid, "claim": claim, "measured": measured,
            "threshold": threshold, "pass": bool(ok),
        })
        print(f"{'PASS' if ok else 'FAIL'} {cid}: {claim} | measured={measured} | threshold={threshold}")

    # Exact symbols. Distinct names prevent accidental symbol merging.
    a0, b, gN, c, x = sp.symbols("a0 b gN c x", nonzero=True)
    F = x**3 / 3 + b * gN * x**2 / 2 - a0 * gN * x
    Fc = c**3 / 3 + b * gN * c**2 / 2 - a0 * gN * c

    derivative = sp.diff(F, x)
    check("S1", "P1 Euler-Lagrange expression", str(derivative),
          "x^2 + b*gN*x - a0*gN",
          sp.simplify(derivative - (x**2 + b*gN*x - a0*gN)) == 0)

    gap = sp.simplify(
        (6 * (F - Fc) - (x - c)**2 * (2*x + 4*c + 3*b*gN))
        .subs(a0, (c**2 + b*gN*c) / gN)
    )
    check("S2", "exact free-energy gap on the stationary surface", str(gap), "0", gap == 0)

    g = sp.symbols("g", nonzero=True)
    # b=1 balance gives g_N = g^2/(a0+g), where g=g_N+g_c.
    gc = sp.symbols("gc", nonnegative=True)
    law_residual = sp.simplify(
        (g**2 - gN * (a0 + g)).subs(g, gN + gc)
        .subs(a0, (gc**2 + gN*gc) / gN)
    )
    check("S3", "b=1 balance is the crossed form-B law", str(sp.simplify(law_residual)),
          "0", sp.simplify(law_residual) == 0)

    D0 = sp.symbols("D0", positive=True)
    edge_gN = a0 * D0**2 / (1 - D0)
    edge_gc = D0 * a0
    edge_balance = sp.simplify(edge_gc**2 + edge_gN * edge_gc - a0 * edge_gN)
    check("S4", "free-boundary ordinary pull", str(sp.simplify(edge_balance)), "0",
          edge_balance == 0)
    edge_total = sp.simplify(edge_gN + edge_gc - a0 * D0 / (1 - D0))
    check("S5", "free-boundary total pull", str(edge_total), "0", edge_total == 0)
    shell_ratio = sp.simplify(edge_gc / edge_gN - (1 - D0) / D0)
    check("S6", "free-boundary shell/baryon ratio", str(shell_ratio), "0", shell_ratio == 0)

    # The two kernels are disjoint for positive g_N and a0.
    gcpos = sp.symbols("gcpos", positive=True)
    # crossed form B minus a0-line at g=gN+gc equals gN*gc
    kernel_gap = sp.expand(
        (gN * (a0 + gN + gcpos)) - ((gN + gcpos)**2 - a0 * (gN + gcpos))
    )
    # Direct polynomial contradiction: if both hold, gN*gc=0 and then a0*gN=0.
    both = sp.symbols("both")
    contradiction = sp.simplify(
        ((gN + gcpos)**2 - gN * (a0 + gN + gcpos))
        - ((gN + gcpos)**2 - (gN**2 + a0*gN))
    )
    check("S7", "form B and a0-line crossed-equation difference",
          str(sp.expand(contradiction)), "-gN*gc",
          sp.expand(contradiction + gN*gcpos) == 0)

    # Numerical checks of the root, ceiling selection, exact law and BTFR correction.
    def root(av, bv, nv):
        # Rationalized form: the direct difference of square roots loses digits
        # when nv is large. This is algebraically the same non-negative root.
        return 2 * av / (bv + math.sqrt(bv*bv + 4*av/nv))

    av = 2.0
    worst_balance = 0.0
    for bv in (0.35, 1.0, 2.5):
        for nv in (1e-6, 0.01, 1.0, 100.0, 1e6):
            rv = root(av, bv, nv)
            residual = abs(rv*rv + bv*nv*rv - av*nv) / (av*nv)
            worst_balance = max(worst_balance, residual)
    check("N1", "calm root satisfies the general balance on a grid (relative residual)",
          worst_balance, "<= 1e-14", worst_balance <= 1e-14)

    asym = {}
    for bv in (0.5, 1.0, 2.0):
        nv = 1e12
        asym[str(bv)] = root(av, bv, nv)
    asym_err = max(abs(asym[str(bv)] - av/bv) for bv in (0.5, 1.0, 2.0))
    check("N2", "asymptotic calm ceiling is a0/b", asym_err, "< 1e-9", asym_err < 1e-9)

    law_err = 0.0
    cap_violation = -math.inf
    for nv in (1e-8, 1e-4, 0.01, 1.0, 100.0, 1e6):
        rv = root(av, b_numeric, nv)
        gv = nv + rv
        law_err = max(law_err, abs(nv - gv*gv/(av + gv)) / nv)
        cap_violation = max(cap_violation, rv - av)
    check("N3", "selected b=1 gives g_N=g^2/(a0+g) on a grid (relative residual)",
          law_err, "<= 1e-14", law_err <= 1e-14)
    check("N4", "selected b=1 keeps the calm pull strictly below a0", cap_violation,
          "< 0", cap_violation < 0)

    # Exact BTFR correction: form B uses g/a0, the a0-line uses g_N/a0.
    btfr_rows = []
    for y in (0.01, 0.1, 1.0, 10.0):
        # Set a0=1, g_N=y and solve form B's g^2=y*(1+g).
        gv = (y + math.sqrt(y*y + 4*y)) / 2
        formB_factor = 1 + gv
        a0line_factor = 1 + y
        btfr_rows.append({"gN_over_a0": y, "formB_factor": formB_factor,
                          "a0line_factor": a0line_factor})
    distinct = all(abs(r["formB_factor"] - r["a0line_factor"]) > 1e-12 for r in btfr_rows)
    check("N5", "form-B and a0-line BTFR corrections differ at every probe",
          btfr_rows, "all distinct", distinct)

    # Exact free-boundary radii. No fitted parameter is adjusted here.
    G = 6.67430e-11
    MSUN = 1.98847e30
    KPC = 3.0856775814913673e19
    d0 = 0.0741
    footings = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
    edge_rows = {}
    for foot, a0v in footings.items():
        edge_rows[foot] = {}
        for mass_exp in (10, 11):
            mb = 10.0**mass_exp * MSUN
            re_m = math.sqrt(G * mb / a0v * (1 - d0) / d0**2)
            re_kpc = re_m / KPC
            edge_rows[foot][f"1e{mass_exp}"] = re_kpc
    grh3b_reference = {
        "canonical": {"1e10": 48.0, "1e11": 155.0},
        "alt": {"1e10": 44.0, "1e11": 141.0},
    }
    edge_rel = {
        f: {m: edge_rows[f][m] / grh3b_reference[f][m] - 1 for m in ("1e10", "1e11")}
        for f in footings
    }
    edge_err = max(abs(edge_rel[f][m]) for f in footings for m in ("1e10", "1e11"))
    check("N6", "exact edge radii against GRH3B outer-grid radii at its reported worst miss",
          {"computed_kpc": edge_rows, "grh3b_outer_grid_kpc": grh3b_reference,
           "fractional_difference": edge_rel},
          "max |fractional difference| < 0.05 (regression comparison, not a fit or detection)",
          edge_err < 0.05)

    shell_ratio_num = (1 - d0) / d0
    shell_ratio_direct = 1 / d0 - 1
    check("N7", "D0=0.0741 shell/baryon ratio (1-D0)/D0", shell_ratio_num,
          f"1/D0-1 = {shell_ratio_direct}; older 12.4878 not used",
          math.isclose(shell_ratio_num, shell_ratio_direct, rel_tol=1e-15))

    # Thin-shell projection: the profile, its central two-layer value, and its
    # enclosed-mass normalization are known-answer controls.  The 1/r_e factor matters.
    Mshell = 12.5
    re_kpc = 50.0
    R_kpc = 0.5 * re_kpc
    s = math.sqrt(re_kpc**2 - R_kpc**2)
    sigma_profile = Mshell / (2 * math.pi * re_kpc * s)
    sigma_two_paths = 2 * (Mshell / (4 * math.pi * re_kpc**2)) * (re_kpc / s)
    sigma_center = Mshell / (2 * math.pi * re_kpc**2)
    sigma_two_layers = 2 * Mshell / (4 * math.pi * re_kpc**2)
    check("N8", "projected thin-shell profile and central two-layer known answer",
          {"profile": sigma_profile, "two_path_formula": sigma_two_paths,
           "center": sigma_center, "two_layers": sigma_two_layers},
          "profile equals two-path formula; center equals two layers",
          math.isclose(sigma_profile, sigma_two_paths, rel_tol=1e-15)
          and math.isclose(sigma_center, sigma_two_layers, rel_tol=1e-15))

    enclosed_formula = Mshell * (1 - s / re_kpc)
    # Integrate the printed surface-density profile itself.  Comparing two
    # algebraically identical closed forms would not test its normalization.
    def sigma_at(r):
        return Mshell / (2 * math.pi * re_kpc * math.sqrt(re_kpc**2 - r**2))

    def projected_mass_integrand(r):
        return sigma_at(r) * 2 * math.pi * r

    n_intervals = 10000
    h = R_kpc / n_intervals
    simpson = (projected_mass_integrand(0.0) + projected_mass_integrand(R_kpc)
               + 4 * sum(projected_mass_integrand((2*i - 1) * h)
                         for i in range(1, n_intervals // 2 + 1))
               + 2 * sum(projected_mass_integrand(2*i * h)
                         for i in range(1, n_intervals // 2)))
    enclosed_quadrature = h * simpson / 3
    edge_limit = Mshell / re_kpc * (re_kpc - 0.0)
    check("N9", "thin-shell enclosed-mass normalization by quadrature",
          {"quadrature": enclosed_quadrature, "closed_form": enclosed_formula,
           "abs_error": abs(enclosed_quadrature - enclosed_formula),
           "edge_limit": edge_limit},
          f"quadrature of printed Sigma(R); closed form = {enclosed_formula}; edge limit = {Mshell}",
          math.isclose(enclosed_quadrature, enclosed_formula,
                       rel_tol=1e-12, abs_tol=1e-12)
          and math.isclose(edge_limit, Mshell, rel_tol=1e-15))

    n_pass = sum(c["pass"] for c in checks)
    report = {
        "lane": "ERGO1",
        "mode": "MUTATE b=1.2" if args.mutate else "MAIN",
        "scope": "exact algebra + zero-adjusted-parameter consequences; no data fit",
        "footings": "canonical and alt computed separately, never pooled",
        "checks": checks,
        "passed": n_pass,
        "total": len(checks),
    }
    OUT.mkdir(exist_ok=True)
    out = OUT / ("mutate_verification.json" if args.mutate else "verification.json")
    out.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(f"ERGO1 COMPLETE: {n_pass}/{len(checks)} checks PASS. mode={report['mode']}")
    return 0 if n_pass == len(checks) else 1


if __name__ == "__main__":
    raise SystemExit(main())
