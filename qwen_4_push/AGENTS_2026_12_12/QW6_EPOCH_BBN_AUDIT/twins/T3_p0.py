#!/usr/bin/env python3
"""TWIN T3 (p0) — must FAIL on content.

Mutation: p = 0 is asserted to pass the BBN floor |Delta N_eff| < 0.1.
The frozen a^-6 term at z = 3e8 gives R = 6.7e7 and Delta N_eff = 5.0e8.
Exit 1 with the measured numbers.
"""
import json
import os
import sys
from decimal import Decimal as D, getcontext

getcontext().prec = 60

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "T3_p0.out")
JSON = os.path.join(HERE, "T3_p0.json")

R0 = D("7.44184506443264182319560646817833129019751332984748750094823688004703635631199372058453450E-10")
Z = D("3e8")
F_NU = (D(7) / D(8)) * (D(4) / D(11)) ** (D(4) / D(3))
NEFF = D("3.046")
RMAX = D("0.1") * F_NU / (D(1) + NEFF * F_NU)

R_p0 = R0 * (D(1) + Z) ** 2
dN_p0 = R_p0 * (D(1) + NEFF * F_NU) / F_NU
claim = "constant mu (p = 0) passes |Delta N_eff| < 0.1"
passes = (R_p0 < RMAX) and (dN_p0 < D("0.1"))
reason = []
if R_p0 >= RMAX:
    reason.append(f"R(z=3e8) = {R_p0} > Rmax = {RMAX}")
if dN_p0 >= D("0.1"):
    reason.append(f"Delta N_eff = {dN_p0} > 0.1")
reason.append(f"overshoot in Delta N_eff = {dN_p0 / D('0.1')} x the floor")

lines = [
    "TWIN T3 p0 — constant mu asserted BBN-safe",
    f"claim: {claim}",
    f"R(z=3e8, p=0) = {R_p0}; Delta N_eff = {dN_p0}",
    f"frozen criterion violated: {'; '.join(reason)}",
    "TWIN T3 FAILS AS REQUIRED (the mutation is caught on content)",
    "termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.",
]
with open(OUT, "w") as f:
    f.write("\n".join(lines) + "\n")
with open(JSON, "w") as f:
    json.dump(dict(twin="T3_p0", claimed=claim, R_p0=str(R_p0), dN_p0=str(dN_p0),
                   Rmax=str(RMAX), fails=reason, status="FAILS AS REQUIRED",
                   termination=lines[-1].removeprefix("termination: ")), f, indent=1)
print("\n".join(lines))
sys.exit(0 if passes else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
