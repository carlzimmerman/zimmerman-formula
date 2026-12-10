#!/usr/bin/env python3
"""DRV1 addendum A9, R3n2 (FROZEN_CRITERIA_A9_AMENDMENT_R3n2.md; R3n of FROZEN_CRITERIA_A9.md section 4 with the Newtonian-frame variables): does the code that produced the primary-CMB row (F1A's
camb_theory: CAMB 1.6.6) integrate exactly the Lean-stated cold-sector equations (`Perturb.cdm_reduction`)?
CAMB set up as F1A's camb_theory with F1A's stored canonical B2 cold best fit. Newtonian-gauge delta_c, v_c, Psi_N,
Phi_N and the conformal Hubble rate H from camb.symbolic, on a uniform eta grid; with psi = Psi_N, phi = Phi_N,
theta = k v_c:  E1 = delta' + theta - 3 phi',  E2 = theta' + H theta - k^2 psi  (4th-order central differences),
each scaled by the max |term| over the window: <= 1e-3.  Twin R3n-M: theta = -k v_c must FAIL.
    python3 drv1_a9_camb.py   (writes drv1_a9_camb_r3n2.out)"""
import os, json, math
import numpy as np
import camb
from camb import symbolic as cs
HERE = os.path.dirname(os.path.abspath(__file__))
F1A = os.path.join(HERE, "..", "..", "closure_2026_11_07", "F1A_primary_cmb_audit")
out = []; ok_all = True
def P(s=""):
    print(s, flush=True); out.append(s)
pr = json.load(open(os.path.join(F1A, "parts", "fit_B2_canonical_cold.json")))["pars"]
TCMB = 2.7255
p = camb.CAMBparams()
p.set_cosmology(H0=100 * pr["h"], ombh2=pr["ob"], omch2=max(pr["oc"], 1e-7), tau=pr["tau"], mnu=0.0,
                num_massive_neutrinos=0, nnu=3.046, TCMB=TCMB)
p.InitPower.set_params(As=math.exp(pr["lnA"]) * 1e-10, ns=pr["ns"]); p.set_for_lmax(7000, lens_potential_accuracy=1)
res = camb.get_results(p)
P(f"CAMB {camb.__version__}; F1A canonical B2 cold fit: {pr}")
vars_ = [cs.make_frame_invariant(cs.Delta_c, "Newtonian"), cs.make_frame_invariant(cs.v_c, "Newtonian"), cs.Psi_N, cs.Phi_N, cs.H]
eta = np.linspace(200.0, 12000.0, 4001); h = eta[1] - eta[0]
def d4(y):
    return (-y[4:] + 8 * y[3:-1] - 8 * y[1:-3] + y[:-4]) / (12 * h)
worst = 0.0; worstM = 0.0
for k in (0.01, 0.05, 0.2):
    ev = res.get_time_evolution(k, eta, vars_)
    dc, vc, psi, phi, H = (ev[:, i] for i in range(5))
    for sgn, tag in ((1, "R3n"), (-1, "R3n-M")):
        th = sgn * k * vc
        s = slice(2, -2)
        t1 = [d4(dc), th[s], 3 * d4(phi)]; E1 = t1[0] + t1[1] - t1[2]
        t2 = [d4(th), H[s] * th[s], k ** 2 * psi[s]]; E2 = t2[0] + t2[1] - t2[2]
        r1 = float(np.max(np.abs(E1)) / max(np.max(np.abs(t)) for t in t1))
        r2 = float(np.max(np.abs(E2)) / max(np.max(np.abs(t)) for t in t2))
        P(f"  {tag} k = {k}: scaled max |delta' + theta - 3 phi'| = {r1:.2e}; |theta' + H theta - k^2 psi| = {r2:.2e}")
        if sgn == 1: worst = max(worst, r1, r2)
        else: worstM = max(worstM, r1, r2)
ok = worst <= 1e-3
P(f"R3n2 CAMB 1.6.6 integrates Perturb.cdm_reduction's equations: max {worst:.2e} against 1e-3 -> {'PASS' if ok else 'FAIL'}")
P(f"R3n2-M twin (theta = -k v_c): max {worstM:.2e} -> {'FAILS as predicted' if worstM > 1e-3 else 'DOES NOT FAIL (twin did not bite)'}")
open(os.path.join(HERE, "drv1_a9_camb_r3n2.out"), "w").write("\n".join(out) + "\n")
