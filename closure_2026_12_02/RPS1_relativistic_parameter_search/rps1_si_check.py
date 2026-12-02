#!/usr/bin/env python3
"""RPS1 check C2: independent SI recomputation (does not import rps1_scan.py). Exit 0 if every line passes."""
import math, sys
c, G = 2.99792458e8, 6.67430e-11
Mpc, pc = 3.0856775814913673e22, 3.0856775814913673e16
ok = True
def line(name, got, want, tol):
    global ok
    p = abs(got - want) <= tol
    ok &= p
    print(f"{'PASS' if p else 'FAIL'}  {name}: got {got:.6g}, want {want:.6g} (tol {tol:g})")
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
bands = {"canonical": (1.889e-10, 2.199e-10), "alt": (1.982e-10, 2.299e-10)}
for f, a0 in A0.items():
    # law: g^2 = g_N (a0 + g) -> quadratic root; band edges at kappa 1/2 round trip
    for gb in bands[f]:
        gN = gb * gb / (a0 + gb)
        g = (gN + math.sqrt(gN ** 2 + 4 * a0 * gN)) / 2
        line(f"{f} law round trip at band edge {gb:.3e}", g, gb, 1e-16)
    # kappa 0.6: QAC1 band-edge distance recomputed in SI
    a06 = a0 * 0.6 / 0.5
    lo, hi = [((gN := b * b / (a0 + b)) + math.sqrt(gN ** 2 + 4 * a06 * gN)) / 2 for b in bands[f]]
    d = max(0.0, 2.668e-10 - hi) / 0.120e-10
    print(f"INFO  {f} QAC1 at kappa 0.6: band {lo:.4e}-{hi:.4e}, d {d:.3f}")
    # v*(0) = a0 / (10 (1 + X) H0), with H0 from a0 = kappa c sqrt(G rho_DE) is not needed: XJ1's file gives H0 implicitly;
    # here check the stated v*(0) against a0 / (10 * 6.41 * H0) for H0 = 67.4 km/s/Mpc (information only)
    H0 = 67.4e3 / Mpc
    print(f"INFO  {f} v*(0) at H0 67.4: {a0 / (10 * 6.41 * H0) / 1e3:.1f} km/s (record 668.5 / 807.9)")
line("BBN threshold log10(8.890e6)", math.log10(8.890e6), 6.94890, 5e-5)
line("forest threshold log10(17.0)", math.log10(17.0), 1.23045, 5e-5)
line("KiDS host log10(0.063)", math.log10(0.063), -1.20066, 5e-5)
line("capture log10(79.43)", math.log10(79.43), 1.89998, 5e-5)
line("L* floor canonical log10(21.682)", math.log10(21.682), 1.33610, 5e-5)
line("L* floor alt log10(22.849)", math.log10(22.849), 1.35887, 5e-5)
line("Cassini graded from log10(24)", math.log10(24), 1.38021, 5e-5)
line("KDR4 sigma canonical", math.hypot((0.6775 - 0.4975) / 2, (0.630 - 0.545) / 2), 0.09953, 5e-5)
line("KDR4 sigma alt", math.hypot((0.5600 - 0.4125) / 2, (0.520 - 0.450) / 2), 0.08163, 5e-5)
line("WB sigma_tot canonical", math.hypot(0.0475, 0.02), 0.0515, 1e-4)
line("WB sigma_tot alt", math.hypot(0.0487, 0.02), 0.0526, 1e-4)
sys.exit(0 if ok else 1)
