#!/usr/bin/env python3
"""TWIN T2 (drop_a6) — must FAIL on content.

Mutation: the a^-6 is dropped.  The stiff term is treated as radiation-like
(rho_stiff ~ a^-4), so R(z) = R0 = 7.44e-10 at every z, and the twin asserts
that constant mu is BBN-safe.

Frozen criterion it must fail: the term is a^-6; the a^-6 value at z=3e8 is
6.7e7, and |Delta N_eff| > 0.1.  Exit 1 with the measured numbers.
"""
import json
import os
import sys
from decimal import Decimal as D, getcontext

getcontext().prec = 60

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "T2_drop_a6.out")
JSON = os.path.join(HERE, "T2_drop_a6.json")

R0 = D("7.44184506443264182319560646817833129019751332984748750094823688004703635631199372058453450E-10")
Z = D("3e8")
F_NU = (D(7) / D(8)) * (D(4) / D(11)) ** (D(4) / D(3))
NEFF = D("3.046")
RMAX = D("0.1") * F_NU / (D(1) + NEFF * F_NU)

# mutated: R = R0 at every z (a^-4 stiff)
R_mut = R0
dN_mut = R_mut * (D(1) + NEFF * F_NU) / F_NU
# true a^-6 value
R_true = R0 * (D(1) + Z) ** 2
dN_true = R_true * (D(1) + NEFF * F_NU) / F_NU
orders = (R_true / R_mut).log10()

claim = "with the a^-6 dropped, R = 7.44e-10 < Rmax and constant mu is BBN-safe"
passes = (R_mut >= D(1)) and (dN_mut > D("0.1"))
reason = []
if R_mut < D(1):
    reason.append(f"its R(z=3e8) = {R_mut} is below the blow-up line R > 1")
if dN_mut <= D("0.1"):
    reason.append(f"its Delta N_eff = {dN_mut} is below 0.1")
reason.append(f"the frozen a^-6 value is R = {R_true} ({orders} orders above the mutant)")

lines = [
    "TWIN T2 drop_a6 — mutated stiff term treated as a^-4",
    f"claim: {claim}",
    f"R_mut(z=3e8) = {R_mut}; Delta N_eff = {dN_mut}",
    f"R_true(a^-6, z=3e8) = {R_true}; Delta N_eff = {dN_true}",
    f"frozen criterion violated: {'; '.join(reason)}",
    "TWIN T2 FAILS AS REQUIRED (the mutation is caught on content)",
    "termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.",
]
with open(OUT, "w") as f:
    f.write("\n".join(lines) + "\n")
with open(JSON, "w") as f:
    json.dump(dict(twin="T2_drop_a6", claimed=claim, R_mut=str(R_mut), dN_mut=str(dN_mut),
                   R_true=str(R_true), dN_true=str(dN_true), orders=str(orders),
                   fails=reason, status="FAILS AS REQUIRED", termination=lines[-1].removeprefix("termination: ")), f, indent=1)
print("\n".join(lines))
sys.exit(0 if passes else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
