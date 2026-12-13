#!/usr/bin/env python3
"""QW4_CARRIER_BUILD machinery control (wave 2026-12-11).

Control for the Poisson quadrature used by scripts/qw4_build.py `held_test` (DEPARTURES D3/D4).
It is not part of K1-K9; it exists so the parent can rerun the two defect checks that were
repaired before any number of this lane was reported:

  M1  exactly integrable field: C(v) = v^3  ->  int C/v^2 dv = v^2/2 (closed form)
  M2  cubic-in-v^3 field against 2e6-node quadrature on every cell
  M3  exact held family rho = alpha j0(k u) at three resolutions: lambda recovered, du^2 convergence
  M4  MUTANT: the pre-fix antiderivative c3 = (4 pi rho/3) C_i^3 (enclosed mass cubed, not radius cubed)
  M5  MUTANT: the pre-fix midpoint increment F(mid) instead of F(mid) - F(a)

M4/M5 must FAIL on content (the exact solution is no longer recovered); M3 must PASS.
Read-only inputs: none. No network. Information only; adopts nothing; changes no gate word.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import math

import numpy as np

T_LAMBDA_REL = 1e-6      # exact-family slope recovery (relative)
T_QUAD = 1e-12           # per-cell quadrature agreement


def antiderivative(rho, ug, C_nodes, baryon, bug_c3=False, bug_fmid=False):
    """Same construction as qw4_build.held_test, with the two pre-fix defects available."""
    a, b = ug[:-1], ug[1:]
    Ca = C_nodes[:-1]
    contrib = np.empty_like(rho)
    Fmids = np.empty_like(rho)
    for i in range(len(rho)):
        ci, ri, ai = Ca[i], rho[i], a[i]
        base = -(1.0 + ci) if baryon else -ci
        c2 = 2.0 * math.pi * ri / 3.0
        c3 = (4.0 * math.pi * ri * (ci ** 3 if bug_c3 else ai ** 3) / 3.0)

        def F(v, base=base, c2=c2, c3=c3):
            return base / v + c2 * v * v + c3 / v

        contrib[i] = F(b[i]) - F(a[i])
        Fmids[i] = F(0.5 * (a[i] + b[i])) if bug_fmid else F(0.5 * (a[i] + b[i])) - F(a[i])
    G = np.concatenate([[0.0], np.cumsum(contrib)])
    return G, (G[:-1] + Fmids) - G[-1], contrib


def held_lambda(rho, ug, C_nodes, baryon, **kw):
    _, phi_mid, _ = antiderivative(rho, ug, C_nodes, baryon, **kw)
    A = np.vstack([np.ones_like(phi_mid), phi_mid]).T
    coef, *_ = np.linalg.lstsq(A, rho, rcond=None)
    resid = rho - (coef[0] + coef[1] * phi_mid)
    span = float(rho.max() - rho.min())
    return float(-coef[1]), float(coef[0]), float(np.sqrt(np.mean(resid ** 2)) / (span + 1e-12))


def j0(z):
    return np.sin(z) / z


def main():
    ok = True

    # M1: C(v) = v^3 (uniform density 3/4pi), F(v) = v^2/2 exactly
    ug = np.linspace(0.01, 1.0, 101)
    C = ug ** 3
    rho = np.full(len(ug) - 1, 3.0 / (4.0 * math.pi))
    G, phi, _ = antiderivative(rho, ug, C, baryon=False)
    m1 = float(np.max(np.abs(phi - (-0.5 * (1.0 ** 2 - (0.5 * (ug[:-1] + ug[1:])) ** 2)))))
    # phi(u) = -int_u^1 v dv = -(1-u^2)/2
    m1 = float(np.max(np.abs(phi + 0.5 * (1.0 - (0.5 * (ug[:-1] + ug[1:])) ** 2))))
    print(f"M1 exact cubic field: max |phi - (u^2-1)/2| = {m1:.3e}  threshold {T_QUAD:.0e}  "
          f"{'PASS' if m1 <= T_QUAD else 'FAIL'}")
    ok &= m1 <= T_QUAD

    # M2: random smooth field, cubic-in-v^3 reconstruction vs per-cell Simpson quadrature
    # (the reference integrates INSIDE each cell, where the field is smooth, so cell jumps
    #  never enter the reference and the check is of the machinery alone)
    rng = np.random.default_rng(7)
    ug = np.linspace(0.02, 2.0, 401)
    rho = np.exp(-((ug[:-1] - 0.8) ** 2) / 0.2) + 0.1 * rng.random(len(ug) - 1)
    C = np.concatenate([[0.0], np.cumsum(rho * (4.0 * math.pi / 3.0) * np.diff(ug ** 3))])
    G, phi, _ = antiderivative(rho, ug, C, baryon=True)
    ref = np.empty_like(phi)
    acc = 0.0
    for i in range(len(rho) - 1, -1, -1):
        a_, b_ = ug[i], ug[i + 1]
        s = np.linspace(a_, b_, 2001)
        Cv = C[i] + (4.0 * math.pi / 3.0) * rho[i] * (s ** 3 - a_ ** 3)
        f = (1.0 + Cv) / s ** 2
        cell = (b_ - a_) / 3.0 * (f[0] + f[-1] + 4.0 * f[1:-1:2].sum() + 2.0 * f[2:-1:2].sum()) / 2000.0
        acc += cell
        # phi at the midpoint = -(integral from midpoint to U)
        sm = 0.5 * (a_ + b_)
        f2 = np.linspace(a_, sm, 1001)
        C2 = C[i] + (4.0 * math.pi / 3.0) * rho[i] * (f2 ** 3 - a_ ** 3)
        g2 = (1.0 + C2) / f2 ** 2
        half = (sm - a_) / 3.0 * (g2[0] + g2[-1] + 4.0 * g2[1:-1:2].sum() + 2.0 * g2[2:-1:2].sum()) / 1000.0
        ref[i] = -(acc - half)        # acc = int_{a_i}^{U}, half = int_{a_i}^{mid}
    m2 = float(np.max(np.abs(phi - ref)))
    print(f"M2 cubic field vs per-cell Simpson: max |dphi| = {m2:.3e}  threshold {T_QUAD:.0e}  "
          f"{'PASS' if m2 <= T_QUAD else 'FAIL'}")
    ok &= m2 <= T_QUAD

    # M3: exact held family rho = alpha j0(k u), k^2 = 4 pi lambda, at three resolutions
    alpha, k, U = 0.3, math.sqrt(4.0 * math.pi), 0.8
    lam_exact = k * k / (4.0 * math.pi)
    norms = []
    for N in (40001, 80001, 160001):
        ug = np.linspace(1e-3, U, N)
        mid = 0.5 * (ug[:-1] + ug[1:])
        rho = alpha * j0(k * mid)
        Cin = 4.0 * math.pi * alpha * (math.sin(k * ug[0]) - k * ug[0] * math.cos(k * ug[0])) / k ** 3
        C = np.concatenate([[Cin], Cin + np.cumsum(rho * (4.0 * math.pi / 3.0) * np.diff(ug ** 3))])
        lam, c0, nr = held_lambda(rho, ug, C, baryon=False)
        norms.append(nr)
        good = abs(lam - lam_exact) <= T_LAMBDA_REL * lam_exact and nr <= 1e-9
        print(f"M3 N={N:7d}: lambda*={lam:.9f} (exact {lam_exact:.9f}, rel "
              f"{abs(lam - lam_exact) / lam_exact:.2e}) rho0={c0:.6f} norm_resid={nr:.3e} "
              f"{'PASS' if good else 'FAIL'}")
        ok &= good
    ratio = norms[-2] / max(norms[-1], 1e-300)
    print(f"M3 du^2 convergence: norm(80001)/norm(160001) = {ratio:.3f} (expected 4)  "
          f"{'PASS' if ratio >= 3.0 else 'FAIL'}")
    ok &= ratio >= 3.0

    # M4/M5: planted pre-fix defects must FAIL on content
    ug = np.linspace(1e-3, U, 40001)
    mid = 0.5 * (ug[:-1] + ug[1:])
    rho = alpha * j0(k * mid)
    Cin = 4.0 * math.pi * alpha * (math.sin(k * ug[0]) - k * ug[0] * math.cos(k * ug[0])) / k ** 3
    C = np.concatenate([[Cin], Cin + np.cumsum(rho * (4.0 * math.pi / 3.0) * np.diff(ug ** 3))])
    for name, kw in (("M4", dict(bug_c3=True)), ("M5", dict(bug_fmid=True))):
        lam, c0, nr = held_lambda(rho, ug, C, baryon=False, **kw)
        bad = (abs(lam - lam_exact) > T_LAMBDA_REL * lam_exact) or (nr > 1e-9)
        print(f"{name} MUTANT ({'c_i^3 for a_i^3' if name == 'M4' else 'F(mid) for F(mid)-F(a)'}): "
              f"lambda*={lam:.3e} rho0={c0:.6f} norm_resid={nr:.3e}  "
              f"{'CAUGHT (fails on content)' if bad else 'MISSED'}")
        ok &= bad

    print(f"QW4_MACHINERY_CHECK {'OK' if ok else 'BROKEN'}")
    print("qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
          "adopts nothing; changes no gate word.")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
