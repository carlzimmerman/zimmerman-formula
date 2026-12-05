#!/usr/bin/env python3
"""GTL3, G0a (the static weak-field limit of the law's action): execute the record's own reduced static spherical
Lagrangian of v3s at the pinned commit, take the weak-field part, and print its Euler-Lagrange equations.

Source (read with `git show 21f11e37cc:<path>`, never from the working tree):
  rebuild_2026_10_22/V3W_v3s_weak_spots/w1_ppn.py
    lines 27-31   symbols, K = 4 pi G, gamma_L, Phi, Psi, P
    line 34-36    EL
    lines 39-40   Wfun (the record's W)
    lines 44-50   L_GR, L_LAM, L_KQ, Smod, uP, gLuse, L_P
    line 87       LT = L_GR + L_LAM + L_KQ + L_P
  executed with MUT = True at line 49 only through `gLuse = 0` (the record's own switch removing the screening term
  (gamma_L / 2)(D.P)^2): hypothesis H-screen, the region where the screening term is negligible (r >> L*).

Weak-field scaling (hypothesis H-weak): Phi -> eps phi, Psi -> eps psi, P -> eps p and a0 -> eps a0 (accelerations and
a0 of one order, small against c^2 / r); Lambda = mu_K = 0 (hypothesis H-vac, as the record's own expansion,
w1_ppn.py:96). The eps^2 coefficient is compared with the lane's written L2 string (difference must be 0).

Run:  OMP_NUM_THREADS=1 nice -n 15 python3 gtl3_sympy_g0a.py           (writes gtl3_sympy_g0a.json / .out)
      OMP_NUM_THREADS=1 nice -n 15 python3 gtl3_sympy_g0a.py --twin    (planted: P Phi' -> 2 P Phi' in L_P; must fail)
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import json
import os
import subprocess
import sys

import sympy as sp

PIN = "21f11e37cc"
SRC = "rebuild_2026_10_22/V3W_v3s_weak_spots/w1_ppn.py"
TWIN = "--twin" in sys.argv
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.check_output(["git", "rev-parse", "--show-toplevel"], cwd=HERE).decode().strip()
TAG = "_TWIN" if TWIN else ""
OUTL = []

# the lane's written L2 (the same string the Lean file uses; the audit checks equality)
L2_LANE = ("r**2*(psid**2 - 2*phid*psid)/(2*K) + r**2*(p*phid - (a0**2/K)*(-(K*p)/a0 - log(1 - K*p/a0)))")


def P_(s=""):
    print(s, flush=True)
    OUTL.append(str(s))


L = subprocess.check_output(["git", "show", f"{PIN}:{SRC}"], cwd=ROOT).decode("utf-8").split("\n")


def seg(a, b):
    return "\n".join(L[a - 1:b]) + "\n"


ns = {"sp": sp, "MUT": True}
exec(seg(27, 31), ns)
exec(seg(34, 36), ns)
exec(seg(39, 40), ns)
lp = seg(44, 50)
if TWIN:
    old = "sp.exp(2 * Psi) * Pr * sp.diff(Phi, r)"
    assert old in lp
    lp = lp.replace(old, "2 * sp.exp(2 * Psi) * Pr * sp.diff(Phi, r)")
exec(lp, ns)
exec(seg(87, 87), ns)
r, K, a0, eps, Lam, muK = ns["r"], ns["K"], ns["a0"], ns["eps"], ns["Lam"], ns["muK"]
Phi, Psi, Pr, LT = ns["Phi"], ns["Psi"], ns["Pr"], ns["LT"]
P_(f"GTL3 G0a  pin {PIN}  source {SRC} (lines 27-31, 34-36, 39-40, 44-50 with gLuse = 0, 87)"
   + ("  [TWIN: 2 P Phi']" if TWIN else ""))
P_(f"  gLuse executed = {ns['gLuse']} (screening term absent: hypothesis H-screen)")

phi, psi, p = [sp.Function(nm)(r) for nm in ("phi", "psi", "p")]
e = LT.subs({Lam: 0, muK: 0}).subs({Phi: eps * phi, Psi: eps * psi, Pr: eps * p}).doit()
e = e.subs(a0, eps * a0)
ser = sp.series(e, eps, 0, 3).removeO()
c0 = sp.simplify(ser.coeff(eps, 0))
c1 = sp.simplify(ser.coeff(eps, 1))
c2 = ser.coeff(eps, 2)
phid, psid, pS = sp.symbols("phid psid p")
c2s = c2.subs({sp.Derivative(phi, r): phid, sp.Derivative(psi, r): psid}).subs({p: pS, phi: sp.Symbol("phi0"),
                                                                                  psi: sp.Symbol("psi0")})
loc = {"r": r, "K": K, "a0": a0, "p": pS, "phid": phid, "psid": psid, "log": sp.log}
L2lane = sp.sympify(L2_LANE, locals=loc)
diff = sp.simplify(sp.expand(c2s - L2lane))
P_(f"  eps^0 part: {c0}; eps^1 part: {c1}")
P_(f"  eps^2 part (Phi' = phid, Psi' = psid, P = p): {sp.simplify(c2s)}")
P_(f"  lane L2: {L2lane}")
P_(f"  eps^2 part - lane L2 = {diff}")
undiff = sorted(str(s) for s in c2s.free_symbols if str(s) in ("phi0", "psi0"))
P_(f"  undifferentiated Phi or Psi in the eps^2 part: {undiff or 'none'}")

# Euler-Lagrange pieces of the lane's L2 (no undifferentiated phi or psi: their equations are d/dr(momentum) = 0)
mom_phi = sp.simplify(sp.diff(L2lane, phid))
mom_psi = sp.simplify(sp.diff(L2lane, psid))
eq_p = sp.simplify(sp.diff(L2lane, pS))
P_(f"  Phi' momentum: {mom_phi}")
P_(f"  Psi' momentum: {mom_psi}")
P_(f"  P equation (dL2/dp = 0): {sp.factor(eq_p)} = 0")
# the law from the two equations, solved by sympy as a cross-check of the Lean algebra
g, u, gN = sp.symbols("g u g_N", positive=True)
sol_u = sp.solve(sp.Eq(eq_p.subs({phid: g, pS: u / K}) / r ** 2, 0), u)
law = [sp.simplify(g - su) for su in sol_u]
P_(f"  P equation solved for u = K p: {sol_u}; g_N = g - u = {law}")

out = {"lane": "GTL3", "item": "G0a", "pin": PIN, "source": SRC, "twin": TWIN,
       "lines_executed": "27-31, 34-36, 39-40, 44-50 (gLuse = 0), 87",
       "eps0": str(c0), "eps1": str(c1), "eps2": str(sp.simplify(c2s)), "L2_lane": L2_LANE,
       "difference": str(diff), "undifferentiated": undiff,
       "mom_phi": str(mom_phi), "mom_psi": str(mom_psi), "eq_P": str(sp.factor(eq_p)),
       "u_solution": [str(s) for s in sol_u], "gN_from_g": [str(x) for x in law]}
with open(os.path.join(HERE, f"gtl3_sympy_g0a{TAG}.json"), "w") as f:
    json.dump(out, f, indent=1)
holds = (diff == 0 and c0 == 0 and c1 == 0 and not undiff)
P_(("TWIN: comparison " + ("FAILS (bites)" if not holds else "HOLDS (does not bite)")) if TWIN
   else ("G0a sympy: " + ("HOLDS" if holds else "FAILS")))
with open(os.path.join(HERE, f"gtl3_sympy_g0a{TAG}.out"), "w") as f:
    f.write("\n".join(OUTL) + "\n")
sys.exit(0 if (holds if not TWIN else not holds) else 1)
