#!/usr/bin/env python3
"""STV1 SI check: R1 vs R2 binding pair, p = 2, Delta_* = 1e-7, canonical, recomputed with no shared code.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."""
from decimal import Decimal as D, getcontext
getcontext().prec = 40
c = D(299792458); G = D("6.67430e-11"); Ms = D("1.98847e30"); a0 = D("9.3603e-11")
def gm1(v):  # gamma - 1, v in m/s
    b2 = (v / c) ** 2
    return 1 / (1 - b2).sqrt() - 1
vc9 = (G * a0 * D("1e9") * Ms).sqrt().sqrt()
x80 = gm1(D(80000)) / D("1e-7"); x9 = gm1(vc9) / D("1e-7")
lo = D("17.02") * (1 + x80 ** 2)          # mu0 >= 17.02 / S(Delta(80))
hi = D("7.08") * (1 + x9 ** 2)            # mu0 <= 7.08 / S(Delta(v_c(1e9)))
print(f"v_c(1e9) = {vc9/1000:.6f} km/s; R1 lower {lo:.10f}; R2 upper {hi:.10f}; empty: {lo > hi}")
import json
J = json.load(open(__file__.rsplit('/',1)[0] + "/stv1_rows.json"))
cell = J["readings"]["H"]["canonical"]["cells"]["p=2, Delta_*=1e-7"]
print("grader cell lo/hi (all rows):", cell["lo"], cell["hi"])
g_lo = D(repr(cell["rows"]["R1 forest"][0])); g_hi = D(repr(cell["rows"]["R2 SPARC"][1]))
r1 = abs(g_lo / lo - 1); r2 = abs(g_hi / hi - 1)
print(f"grader R1 lower {g_lo}; R2 upper {g_hi}; relative differences {r1:.3e}, {r2:.3e}; line 1e-9: {'PASS' if max(r1, r2) <= D('1e-9') else 'FAIL'}")
