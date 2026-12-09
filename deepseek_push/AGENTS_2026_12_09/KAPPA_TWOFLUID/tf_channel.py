#!/usr/bin/env python3
"""KAPPA_TWOFLUID -- Part 2: the channel count with a two-fluid second channel.

The framework's chain (PD01 A1-A4 / PD08 A1-B1 / PD10 A1):
    mu(Y) = 1 - (1-p)^n ,  p'(0) = cp  =>  mu'(0) = n cp  =>  kappa = 1/(n cp),
with n the number of EQUAL independent engaged channels and cp = 1 measured (k01 zero mode,
SPARC deep slope n = 2.000 -> cp = 1.0000 +- 0.0029).

The two-fluid crack changes the SOURCE: a second stress (Pi_s) sources the second metric
channel.  Its per-channel engagement is p_B = cp_B * |grad(Phi-Psi)|/s.  With
Phi-Psi = 2 eps Phi (eps = Pi_s/(rho c^2), tf_lensing.py), the drive is 2 eps Y:

    mu'(0) = cp_A + 2 eps cp_B ,      kappa = 1/(cp_A + 2 eps cp_B).

This script computes kappa(eps) in the framework's own best case (cp_A = cp_B = 1, the
one-scale fraction identity of PD08 step 3), the eps required for kappa = 1/2, the
coefficient required if one insists eps stays cold, and the exclusion against the measured
kappa.  Runs in <1 s.  No network.  Adopts nothing.
"""
import json
import math
import os
import sys

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tf_common as K

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []
RES = {}


def P(s=""):
    print(s, flush=True)
    OUT.append(str(s))


P("=" * 88)
P("PART A -- the OR composition with a two-fluid second channel")
P("=" * 88)

# ---- control: reproduce the framework's count-2 and the capstone's count-1 values
P("  CONTROL (reproduce before contradict):")
Yc = sp.symbols("Yc", positive=True)
mu2 = 1 - (1 - Yc) ** 2
mu1 = Yc
P(f"     two EQUAL unit channels: mu = 1-(1-Y)^2 -> mu'(0) = {sp.limit(sp.diff(mu2, Yc), Yc, 0)}"
  f" -> kappa = 1/2  (PD01/PD08, reproduced)")
P(f"     one channel (dust):      mu = Y          -> mu'(0) = {sp.limit(sp.diff(mu1, Yc), Yc, 0)}"
  f" -> kappa = 1    (capstone rank-1, reproduced)")
assert sp.limit(sp.diff(mu2, Yc), Yc, 0) == 2 and sp.limit(sp.diff(mu1, Yc), Yc, 0) == 1

Y, cpA, cpB, eps = sp.symbols("Y cp_A cp_B epsilon", positive=True)
pA = cpA * Y
pB = cpB * (2 * eps * Y)          # the second channel's drive is |grad(Phi-Psi)|/s = 2 eps Y
mu = 1 - (1 - pA) * (1 - pB)
mu_slope = sp.simplify(sp.limit(sp.diff(mu, Y), Y, 0))
P(f"  mu(Y) = 1 - (1 - cp_A Y)(1 - 2 eps cp_B Y)")
P(f"  mu'(0) = {mu_slope}")
kap = sp.simplify(1 / mu_slope)
P(f"  kappa = a0/s = 1/mu'(0) = {kap}")

P("")
P("  framework's own best case: cp_A = cp_B = 1 (the one-scale fraction identity, PD08 step 3,")
P("  applied to both channels of the same carrier).  Then")
kap_best = sp.simplify(kap.subs({cpA: 1, cpB: 1}))
P(f"     kappa(eps) = {kap_best}")
eps_half = sp.solve(sp.Eq(kap_best, sp.Rational(1, 2)), eps)[0]
P(f"     kappa = 1/2  <=>  eps = {eps_half}")
RES["kappa_best_case"] = str(kap_best)
RES["eps_for_kappa_half"] = float(eps_half)

P("")
P("  if one insists the second channel stays COLD (eps = v^2/c^2 <= 1e-5) and still wants")
P("  kappa = 1/2, the coefficient must be chosen:")
for v_kms in (150.0, 300.0, 1000.0):
    e = (v_kms * 1e3 / K.C_SI) ** 2
    cB = 1.0 / (2.0 * e)
    P(f"     v = {v_kms:6.0f} km/s -> eps = {e:.3e} ; required cp_B = 1/(2 eps) = {cB:.3e}")
    RES[f"required_cpB_v_{int(v_kms)}"] = cB
P("  a coefficient of 1e5-1e6 is not fixed by any action: it is exactly the k01 zero-mode")
P("  freedom (no action fixes a per-channel linear coefficient) purchased by hand.")

# =====================================================================================
P("")
P("=" * 88)
P("PART B -- the two readings of the crack, and what each costs")
P("=" * 88)
P("  READING 1 (coefficient reading, the framework's own chain): the slope is the sum of the")
P("  per-channel linear coefficients, so kappa = 1/(cp_A + 2 eps cp_B).  At the cold two-fluid")
P("  values this is kappa = 1 - 2 eps = 1 - O(1e-5).")
P("  READING 2 (rank reading, the capstone's vocabulary): the source rank is 2, so the count")
P("  is 2 and kappa = 1/2.  This reading is only self-consistent if the second channel's")
P("  engagement is O(1), i.e. eps = O(1/2) -- otherwise the second channel is present but")
P("  not engaged at the order the count needs.  So READING 2 forces eps = 1/2.")
P("")
P("  Both readings therefore meet at the same place: kappa = 1/2 requires eps = 1/2.")
P("  eps = 1/2 is NOT cold dust: v = 0.707c (tf_stress Part D), w_eos = 1/6 (rule 3 fails).")

# =====================================================================================
P("")
P("=" * 88)
P("PART C -- exclusion against the measured kappa")
P("=" * 88)
kap_meas = K.get("kappa_slope")          # 0.5000
kap_sig = 0.0015                          # PD10 B2 (0.33% on cp)
P(f"  measured (SPARC deep slope, L232 via PD10):  kappa = {kap_meas:.4f} +- {kap_sig:.4f}")
P("")
P(f"  {'source':22s} {'eps':>10s} {'kappa_pred':>16s} {'sigma from 0.5':>16s}")
rows = []
for name, v_kms in [("dwarf", 30.0), ("SPARC", 150.0), ("massive", 300.0), ("cluster", 1000.0)]:
    e = (v_kms * 1e3 / K.C_SI) ** 2
    kp = 1.0 / (1.0 + 2.0 * e)
    sig = abs(kp - kap_meas) / kap_sig
    rows.append(dict(system=name, v_kms=v_kms, eps=e, kappa_pred=kp, sigma=float(sig)))
    P(f"  {name:22s} {e:10.3e} {kp:16.10f} {sig:16.1f}")
RES["exclusion_table"] = rows

P("")
P("  the zero points select 1/2 over 1 (PD01 C1):")
for key, nm in (("btfr_kappa", "BTFR"), ("dfree_kappa", "distance-free")):
    k0, s0 = K.get(key), K.get(key.replace("kappa", "sigma"))
    P(f"     {nm:14s} kappa = {k0:.3f} +- {s0:.3f}:  kappa=1 is {abs(1-k0)/s0:.1f} sigma away")
    RES[f"kappa1_sigma_{nm}"] = float(abs(1 - k0) / s0)

# =====================================================================================
P("")
P("=" * 88)
P("PART D -- the scale the crack would have to move")
P("=" * 88)
P("  kappa = 1/(1+2 eps) with eps <= (v/c)^2: the two-fluid route lands at kappa = 1 - O(1e-5),")
P("  i.e. it REPRODUCES the capstone's count-1 value, not the measured 1/2.  To land on 1/2 it")
P("  needs eps = 1/2, an O(1) anisotropic stress: not a cold dust sector (rule 3) and an O(1)")
P("  metric slip (tf_lensing.py).")
P("")
P("  The exact constraint that fails: the PER-CHANNEL COEFFICIENT IDENTITY of the count-2 OR --")
P("  both channels must enter with the same unit coefficient cp = 1 in the vacuum's s-units.")
P("  A cold second channel enters with 2 eps <= 2(v/c)^2, not with 1.")

kap_pred_max = 1.0 / (1.0 + 2.0 * (1000e3 / K.C_SI) ** 2)
P(f"  the largest cold value (clusters, v = 1000 km/s): kappa = {kap_pred_max:.9f}")
P(f"  measured: {kap_meas:.4f} +- {kap_sig:.4f}  ->  separation {(kap_pred_max-kap_meas)/kap_sig:.0f} sigma")
RES["kappa_cluster_pred"] = float(kap_pred_max)
RES["sigma_cluster_vs_measured"] = float((kap_pred_max - kap_meas) / kap_sig)

# =====================================================================================
P("")
P("=" * 88)
P("PART E -- consistency with the adopted action (SEF2's static-exact member)")
P("=" * 88)
u = sp.symbols("u", positive=True)
rel = sp.Eq(2 * u - u ** 2, sp.Rational(1, 2))
usol = sp.solve(rel, u)
P(f"  SEF2's member has the SAME fitted kappa as kappa = 2u - u^2, K0 = kappa/(1-kappa).")
P(f"  kappa = 1/2  <=>  2u - u^2 = 1/2  ->  u = {usol} ; the physical branch u = 1 - 1/sqrt(2) = "
  f"{float(1 - 1/sp.sqrt(2)):.6f}")
P("  A source-side two-fluid sector can change the channel count; it cannot fix the clock-sector")
P("  u.  So even a successful count 2 would leave the action's half (u = 0.2929) a fitted input.")
RES["sef2_u_for_kappa_half"] = float(1 - 1 / sp.sqrt(2))
RES["sef2_u_exact"] = str(usol)

json.dump(RES, open(os.path.join(HERE, "tf_channel.json"), "w"), indent=1)
open(os.path.join(HERE, "tf_channel.out"), "w").write("\n".join(OUT) + "\n")
P("")
P("[tf_channel done]")
