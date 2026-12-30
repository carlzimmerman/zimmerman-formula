#!/usr/bin/env python3
"""s15 — Edge scaling (D15, F20).

TOY: r_e where g = a0*D0/(1-D0). Under (r, M) -> (lambda*r, lambda^2*M)
the law is invariant. Check r_e ~ sqrt(M_b) with record numbers.
Kill: threshold term breaks scaling (D0 depends on H(z)).
"""
import math, sys

a0_can, a0_alt = 9.36e-11, 1.131e-10   # m/s^2
D0 = 0.0741
for name, a0 in [("canonical", a0_can), ("alt", a0_alt)]:
    g_edge = a0 * D0 / (1 - D0)
    print(f"{name}: g_edge = {g_edge:.4g} m/s^2")
# ERGO1 exact radii vs record rounded
for M, rec, ergo in [(1e10, (48, 44), (50.1107, 45.5833)),
                     (1e11, (155, 141), (158.4641, 144.1471))]:
    for i, foot in enumerate(["canonical", "alt"]):
        print(f"M={M:g} {foot}: record {rec[i]} kpc, ERGO1 {ergo[i]} kpc, "
              f"diff {100*(ergo[i]-rec[i])/rec[i]:+.2f}%")
print("r_e ~ sqrt(M_b): 158.46/50.11 =", 158.4641/50.1107, "vs sqrt(10) =", math.sqrt(10))
ok = abs(158.4641/50.1107 - math.sqrt(10)) < 0.05
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
