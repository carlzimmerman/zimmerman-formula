#!/usr/bin/env python3
"""GTL3, G8a (H1, no ghost): execute the record's own FRW expression lines of C5 at the pinned commit and read off the
quadratic kinetic matrix of the scalar sector on the record's beta = 0 route; then a Minkowski tensor-sector check with
the lane's own transverse-traceless ansatz substituted into C5's Lagrangian lines.

Source (read with `git show 21f11e37cc:<path>`, never from the working tree):
  covariant_push_2026_10_22/C5_health/c5_health.py
    line 30            XI (clock coefficient; MUTATE = False here)
    lines 67-71        symbols t, x, y, z, eps, w, k, beta, eta, gL, ...
    lines 494-552      FRW perturbation, Lagrangian LgF + LPF (line 528, 536), second-order part, symbol substitutions
    lines 555-559      Dt
    lines 562-585      background equations (Lambda, dH/dt)
    lines 588-614      frw_reduce, frw_forms
    lines 655, 657     LrB = frw_reduce(LF1, True); KinB, GyB, VB = frw_forms(LrB)   (the record's beta = 0 route)
  covariant_push_2026_10_22/C5_health/c5_health.out line 31: the record's printed KinB (compared string-for-string).

Run:  OMP_NUM_THREADS=1 nice -n 15 python3 gtl3_sympy_g8a.py            (writes gtl3_sympy_g8a.json / .out)
      OMP_NUM_THREADS=1 nice -n 15 python3 gtl3_sympy_g8a.py --twin     (planted: the K(Q) term's sign flipped in line
                                                                          528; the comparison must fail)
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import json
import os
import subprocess
import sys
import time

import mpmath as mp
import sympy as sp

PIN = "21f11e37cc"
SRC = "covariant_push_2026_10_22/C5_health/c5_health.py"
SRC_OUT = "covariant_push_2026_10_22/C5_health/c5_health.out"
TWIN = "--twin" in sys.argv
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.check_output(["git", "rev-parse", "--show-toplevel"], cwd=HERE).decode().strip()
TAG = "_TWIN" if TWIN else ""
OUTL = []


def P_(s=""):
    print(s, flush=True)
    OUTL.append(str(s))


def git_lines(path):
    return subprocess.check_output(["git", "show", f"{PIN}:{path}"], cwd=ROOT).decode("utf-8").split("\n")


L = git_lines(SRC)


def seg(a, b):
    return "\n".join(L[a - 1:b]) + "\n"


T0 = time.time()
ns = {"sp": sp, "mp": mp, "time": time, "T0": T0, "MUTATE": False, "res": {}}
ns["log"] = lambda s: P_("  [record log] " + str(s))
exec(seg(30, 30), ns)                       # XI = 2 if MUTATE else 1  -> 1
exec(seg(67, 71), ns)                       # symbols
part2 = seg(494, 552)
if TWIN:
    old = "+ 2 * Kq(1 / Nf))"
    assert old in part2, "twin plant site not found"
    part2 = part2.replace(old, "- 2 * Kq(1 / Nf))")
exec(part2, ns)
exec(seg(555, 559), ns)
exec(seg(562, 585), ns)
exec(seg(588, 614), ns)
exec(seg(655, 655) + seg(657, 657), ns)    # LrB = frw_reduce(LF1, True); KinB, GyB, VB = frw_forms(LrB)
KinB, GyB, VB = ns["KinB"], ns["GyB"], ns["VB"]
P_(f"GTL3 G8a  pin {PIN}  source {SRC} (lines 30, 67-71, 494-552, 555-559, 562-585, 588-614, 655, 657)"
   + ("  [TWIN: K(Q) sign flipped]" if TWIN else ""))
P_(f"  KinB (beta = 0 route) = {KinB}")
rec_line = git_lines(SRC_OUT)[31 - 1]
rec_str = rec_line.split("H9 kinetic matrix (beta = 0):")[1].strip()
same = (str(KinB) == rec_str)
P_(f"  record c5_health.out:31 = {rec_str}")
P_(f"  KinB equals the record's printed matrix string: {same}")
gL, eta, XI = ns["gL"], ns["eta"], ns["XI"]
free = sorted(str(s) for s in KinB.free_symbols)
P_(f"  KinB free symbols: {free}; contains gamma_L: {KinB.has(gL)}")

# the v3s action has eta = 0 (C5 README:18, 'beta = 0 and eta = 0 exactly')
Kin_v3s = KinB.subs(eta, 0)
P_(f"  KinB at eta = 0: {Kin_v3s}")
zz = sp.factor(Kin_v3s[0, 0])
# sigma has no kinetic term at eta = 0; eliminate it through its own equation:
# L = 1/2 Kin_zz z'^2 + Gy (z' s - s' z) - 1/2 (Vzz z^2 + 2 Vzs z s + Vss s^2); Gy (z's - s'z) = 2 Gy z' s + total
# derivative + (dGy/dt) z s, so s = (2 Gy z' - (Vzs - dGy/dt) z)/Vss and the z'^2 coefficient becomes Kin_zz + 4 Gy^2 / Vss.
Gy0 = sp.factor(GyB.subs(eta, 0))
Vss0 = sp.factor(VB[1, 1].subs(eta, 0))
P_(f"  GyB at eta = 0: {Gy0}")
P_(f"  VB[sigma, sigma] at eta = 0: {Vss0}")
eff = sp.factor(sp.cancel(2 * zz / 2 + 4 * Gy0 ** 2 / Vss0)) if Vss0 != 0 else None
P_(f"  effective z'^2 coefficient (x 2) after eliminating sigma: Kin_zz + 4 Gy^2 / Vss = {eff}")

# ---------------------------------------------------------------- Minkowski tensor sector (lane's ansatz)
# a transverse-traceless wave along x: h = a^2 diag(1, e^{eps h C}, e^{-eps h C}), C = cos(k x); N = Nb, no shift, P = 0.
# C5's lines 512-536 are executed unchanged on this metric (they accept any diagonal h).
tns = {"sp": sp, "XI": XI}
exec(seg(67, 71), tns)
exec(seg(495, 503), tns)                    # eps2, kF, KF, Lam, af, Nbf, Kq, cs_, sn_, zt, nn, ps, sg, C, Sn
hp_ = sp.Function("hplus")(tns["t"])
tns["hp_"] = hp_
lane = ("Zf = 0\nNf = Nbf\nXs = (x, y, z)\n"
        "hF = af ** 2 * sp.diag(1, sp.exp(eps2 * hp_ * C), sp.exp(-eps2 * hp_ * C))\n"
        "hiF = af ** -2 * sp.diag(1, sp.exp(-eps2 * hp_ * C), sp.exp(eps2 * hp_ * C))\n"
        "sqF = af ** 3\nNloF = [0, 0, 0]\nPloF = [0, 0, 0]\n")
exec(lane, tns)
exec(seg(512, 537), tns)                    # Gamma, Ricci, R3, K_ij, K K, theta, LgF, LPF, L2F
L2T = tns["L2F"]
L2T = sp.expand(L2T.subs({tns["C"]: sp.Symbol("cs"), tns["Sn"]: sp.Symbol("sn")}))
L2T = sp.expand(L2T.subs({sp.Symbol("cs") ** 2: sp.Rational(1, 2), sp.Symbol("sn") ** 2: sp.Rational(1, 2)})
                .subs({sp.Symbol("cs") * sp.Symbol("sn"): 0}).subs({sp.Symbol("cs"): 0, sp.Symbol("sn"): 0}))
hd = sp.Symbol("hd")
hv = sp.Symbol("hv")
a1, N1 = sp.symbols("a_ Nb_", positive=True)
L2T = L2T.subs(sp.Derivative(hp_, tns["t"]), hd).subs(hp_, hv)
L2T = L2T.replace(lambda e: isinstance(e, sp.Subs), lambda e: e.doit())
L2T = sp.expand(L2T.subs({sp.Derivative(tns["af"], tns["t"]): 0, sp.Derivative(tns["Nbf"], tns["t"]): 0})
                .subs({tns["af"]: 1, tns["Nbf"]: 1}))
# Minkowski: a = 1, N = 1, Lambda = 0, and K(Q) at Q = 1/N = 1 is the record's mu_K^2 (Q - 1)^2 = 0
Kq = tns["Kq"]
L2T = sp.expand(L2T.subs(tns["Lam"], 0).replace(lambda e: isinstance(e, sp.Function) and e.func == Kq, lambda e: 0))
kin_T = sp.factor(sp.diff(L2T, hd, 2) / 2)
grad_T = sp.factor(-sp.diff(L2T, hv, 2) / 2)
cross_T = sp.simplify(sp.diff(L2T, hd, hv))
P_(f"  Minkowski tensor L2 = {L2T}")
P_(f"  tensor kinetic coefficient (of hd^2) = {kin_T}; gradient coefficient (of -hv^2) = {grad_T}; cross {cross_T}")
P_(f"  omega^2 = grad/kin = {sp.simplify(grad_T / kin_T)}")

out = {
    "lane": "GTL3", "item": "G8a", "pin": PIN, "source": SRC, "twin": TWIN,
    "lines_executed": "30, 67-71, 494-552, 555-559, 562-585, 588-614, 655, 657",
    "KinB": str(KinB), "record_KinB_c5_out_31": rec_str, "KinB_equals_record": same,
    "KinB_has_gamma_L": bool(KinB.has(gL)), "KinB_free_symbols": free,
    "Kin_eta0": str(Kin_v3s), "Kin_eta0_zz": str(zz), "Gy_eta0": str(Gy0), "Vss_eta0": str(Vss0),
    "effective_kinetic_x2_after_sigma": str(eff),
    "tensor_L2": str(L2T), "tensor_kin": str(kin_T), "tensor_grad": str(grad_T), "tensor_cross": str(cross_T),
    "tensor_omega2_over_k2": str(sp.simplify(grad_T / kin_T / tns["kF"] ** 2)),
    "seconds": round(time.time() - T0, 1),
}
P_(f"  seconds {out['seconds']}")
with open(os.path.join(HERE, f"gtl3_sympy_g8a{TAG}.json"), "w") as f:
    json.dump(out, f, indent=1)
with open(os.path.join(HERE, f"gtl3_sympy_g8a{TAG}.out"), "w") as f:
    f.write("\n".join(OUTL) + "\n")
ok = same and not KinB.has(gL)
P_(("TWIN: comparison with the record " + ("FAILS (bites)" if not same else "HOLDS (does not bite)")) if TWIN
   else ("G8a sympy: " + ("HOLDS" if ok else "FAILS")))
sys.exit(0 if (ok if not TWIN else not same) else 1)
