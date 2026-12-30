#!/usr/bin/env python3
"""s06 — kappa from horizon area (D6, F08).

TOY: a0 = c^2/R_H * f. Record: a0 = kappa*c*sqrt(G*rho), kappa=1/2.
With rho = 3*H^2/(8*pi*G) (critical), c*sqrt(G*rho) = c*H*sqrt(3/(8*pi)).
So a0 = kappa*c*H*sqrt(3/(8*pi)) = c*H/Z with Z = 2*sqrt(8*pi/3).
Check: does f=1/2 fall out of "two sides of the horizon" or is it chosen?
Kill: if both sides count, kappa = 1.
"""
import math, sys

Z = 2 * math.sqrt(8 * math.pi / 3)
print(f"Z = {Z:.6f} (record: 5.7888...)")
print(f"c*sqrt(G*rho_crit) = c*H*sqrt(3/(8*pi)) = c*H*{math.sqrt(3/(8*math.pi)):.6f}")
print(f"a0 = kappa*c*H*sqrt(3/(8*pi)); kappa=1/2 gives a0 = c*H/{Z:.4f}")
# Two-sided argument: horizon has in/out; if both count, f=1.
# Only the OUT side (the one a galaxy sees) counts -> f=1/2 by choice of side.
print("VERDICT: 1/2 is the choice of ONE side; both sides give kappa=1.")
ok = abs(Z - 5.7888) < 1e-3
print("PASS" if ok else "FAIL", "(arithmetic; the physics is a choice)")
sys.exit(0 if ok else 1)
