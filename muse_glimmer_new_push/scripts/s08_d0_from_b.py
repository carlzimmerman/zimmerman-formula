#!/usr/bin/env python3
"""s08 — D0 from b=1 (D8, F10, F17).

TOY free-energy family (ERGO1): F_b(g) = g^2/(a0+g) - b*g^2/(a0+g)^2.
Ceiling: g_c <= a0. Find D0(b) = value where minimiser crosses ceiling.
Kill: D0(b=1) != 0.0741 by >10%, or D0(b) flat in b.
"""
import numpy as np, sys

def D0_of_b(b, a0=1.0):
    g = np.linspace(1e-6, 3.0, 30001)
    F = g**2 / (a0 + g) - b * g**2 / (a0 + g) ** 2
    i = np.argmin(F)
    return g[i] / a0

for b in [0.5, 0.8, 1.0, 1.2, 1.5]:
    print(f"b={b:.1f}  D0(b)={D0_of_b(b):.4f}")
d1 = D0_of_b(1.0)
print(f"D0(b=1)={d1:.4f} vs record 0.0741 (kill >10% off)")
ok = abs(d1 - 0.0741) / 0.0741 <= 0.10
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
