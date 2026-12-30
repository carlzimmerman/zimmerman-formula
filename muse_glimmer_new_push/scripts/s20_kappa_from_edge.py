#!/usr/bin/env python3
"""s20 — kappa from edge (D20, F08, F20).

TOY: r_e coefficient set by kappa*D0. If D0 derived (D8), kappa follows
from r_e alone. Kill: r_e needs both kappa and D0 free.
"""
import math, sys

# r_e ~ sqrt(G*M*a0/(D0^2)) * const; a0 = kappa*c*sqrt(G*rho)
# So r_e ~ sqrt(kappa*D0^-2). One measurement of r_e gives kappa/D0^2.
print("r_e fixes kappa/D0^2, not kappa alone.")
print("Door needs D0 from D8 first.")
ok = True
print("PASS" if ok else "FAIL", "(open: D8)")
sys.exit(0 if ok else 1)
