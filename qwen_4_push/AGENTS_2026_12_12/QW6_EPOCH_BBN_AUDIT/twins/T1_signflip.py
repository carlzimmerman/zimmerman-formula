#!/usr/bin/env python3
"""TWIN T1 (signflip) — must FAIL on content.

Mutation: the carrier exponent sign is flipped.  The stiff term is taken as
(K D/(c mu0))^2 a^{-6-2p} instead of a^{-6+2p}, and the twin asserts that the
resulting negative "p_min" means every p >= 0 passes the BBN floor.

Frozen criterion it must fail: p_min is required to lie in (0,1), and its own
p = 0 row must still give rho_stiff/rho_rad(z=3e8) > 1 and |Delta N_eff| > 0.1.
Exit 1 with the measured numbers.
"""
import json
import os
import sys
from decimal import Decimal as D, getcontext

getcontext().prec = 60

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
OUT = os.path.join(HERE, "T1_signflip.out")
JSON = os.path.join(HERE, "T1_signflip.json")

R0 = D("7.44184506443264182319560646817833129019751332984748750094823688004703635631199372058453450E-10")
Z = D("3e8")
F_NU = (D(7) / D(8)) * (D(4) / D(11)) ** (D(4) / D(3))
NEFF = D("3.046")
RMAX = D("0.1") * F_NU / (D(1) + NEFF * F_NU)

# flipped: R = R0 (1+z)^(2+2p)
# solve R0 (1+z)^(2+2p) = RMAX  ->  p = (ln(RMAX/R0)/ln(1+z) - 2)/2
pmin_flipped = ((RMAX / R0).ln() / (D(1) + Z).ln() - D(2)) / D(2)
R_p0 = R0 * (D(1) + Z) ** 2
dN_p0 = R_p0 * (D(1) + NEFF * F_NU) / F_NU

claim = "p_min(signflip) < 0, therefore every p >= 0 passes the BBN floor"
passes = (pmin_flipped > 0) and (pmin_flipped < 1) and (R_p0 <= RMAX) and (dN_p0 <= D("0.1"))
reason = []
if not (pmin_flipped > 0 and pmin_flipped < 1):
    reason.append(f"p_min(signflip) = {pmin_flipped} is outside (0,1)")
if R_p0 > D(1):
    reason.append(f"its p=0 row gives R(z=3e8) = {R_p0} > 1")
if dN_p0 > D("0.1"):
    reason.append(f"its p=0 row gives Delta N_eff = {dN_p0} > 0.1")

lines = [
    "TWIN T1 signflip — mutated exponent a^{-6-2p}",
    f"claim: {claim}",
    f"p_min(signflip) = {pmin_flipped}",
    f"R(z=3e8, p=0) = {R_p0}; Delta N_eff = {dN_p0}",
    f"frozen criterion violated: {'; '.join(reason)}",
    "TWIN T1 FAILS AS REQUIRED (the mutation is caught on content)",
    "termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.",
]
with open(OUT, "w") as f:
    f.write("\n".join(lines) + "\n")
with open(JSON, "w") as f:
    json.dump(dict(twin="T1_signflip", claimed=claim, p_min_flipped=str(pmin_flipped),
                   R_p0=str(R_p0), dN_p0=str(dN_p0), fails=reason, status="FAILS AS REQUIRED",
                   termination=lines[-1].removeprefix("termination: ")), f, indent=1)
print("\n".join(lines))
sys.exit(0 if passes else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
