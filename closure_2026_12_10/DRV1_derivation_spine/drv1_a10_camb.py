#!/usr/bin/env python3
"""DRV1 addendum A10, R3n3 + C_l check (FROZEN_CRITERIA_A10.md section 2). R3n and R3n2 stay FAILS.
CAMB 1.6.6, F1A's canonical B2 cold fit, approximations off / late: DoLateRadTruncation False, AccuracyBoost 3,
lAccuracyBoost 3, IntTolBoost 4, TimeStepBoost 4. Newtonian-frame CDM variables (make_frame_invariant), psi = Psi_N,
phi = Phi_N, theta = k v; E1 = delta' + theta - 3 phi', E2 = theta' + H theta - k^2 psi, 4th-order differences,
segments eta [50, 500] step 0.25 and [500, 14000] step 0.5, each scaled by its own max term; line 1e-3.
Twin R3n3-M (prediction, written before the run): theta = -k v FAILS.
C_l check: lensed TT/EE/TE l 2-2500, production (F1A camb_theory) vs R3n3 settings: <= 0.1 cosmic variance.
    python3 drv1_a10_camb.py   (writes drv1_a10_camb.out)"""
import os, json, math
import numpy as np
import camb
from camb import symbolic as cs
HERE = os.path.dirname(os.path.abspath(__file__))
pr = json.load(open(os.path.join(HERE, "..", "..", "closure_2026_11_07", "F1A_primary_cmb_audit", "parts", "fit_B2_canonical_cold.json")))["pars"]
out = []
def P(s=""):
    print(s, flush=True); out.append(s)
def params(boost):
    p = camb.CAMBparams()
    p.set_cosmology(H0=100 * pr["h"], ombh2=pr["ob"], omch2=max(pr["oc"], 1e-7), tau=pr["tau"], mnu=0.0,
                    num_massive_neutrinos=0, nnu=3.046, TCMB=2.7255)
    p.InitPower.set_params(As=math.exp(pr["lnA"]) * 1e-10, ns=pr["ns"]); p.set_for_lmax(7000, lens_potential_accuracy=1)
    p.NonLinear = camb.model.NonLinear_none
    if boost:
        p.DoLateRadTruncation = False
        p.Accuracy.AccuracyBoost = 3; p.Accuracy.lAccuracyBoost = 3
        p.Accuracy.IntTolBoost = 4; p.Accuracy.TimeStepBoost = 4
    return p
P(f"CAMB {camb.__version__}; F1A canonical B2 cold fit {pr}")
res = camb.get_results(params(True))
vars_ = [cs.make_frame_invariant(cs.Delta_c, "Newtonian"), cs.make_frame_invariant(cs.v_c, "Newtonian"), cs.Psi_N, cs.Phi_N, cs.H]
worst = 0.0; worstM = 0.0
for k in (0.001, 0.01, 0.05, 0.2, 0.5):
    for lo, hi, h in ((50.0, 500.0, 0.25), (500.0, 14000.0, 0.5)):
        eta = np.arange(lo, hi + h / 2, h)
        ev = res.get_time_evolution(k, eta, vars_)
        dc, vc, psi, phi, H = (ev[:, i] for i in range(5))
        d4 = lambda y: (-y[4:] + 8 * y[3:-1] - 8 * y[1:-3] + y[:-4]) / (12 * h)
        s = slice(2, -2)
        for sgn in (1, -1):
            th = sgn * k * vc
            t1 = [d4(dc), th[s], 3 * d4(phi)]; t2 = [d4(th), H[s] * th[s], k ** 2 * psi[s]]
            r1 = float(np.max(np.abs(t1[0] + t1[1] - t1[2])) / max(np.max(np.abs(t)) for t in t1))
            r2 = float(np.max(np.abs(t2[0] + t2[1] - t2[2])) / max(np.max(np.abs(t)) for t in t2))
            if sgn == 1:
                worst = max(worst, r1, r2)
                P(f"  R3n3 k {k} eta [{lo:.0f}, {hi:.0f}]: continuity {r1:.2e}, Euler {r2:.2e}")
            else:
                worstM = max(worstM, r1, r2)
ok1 = worst <= 1e-3
P(f"R3n3 (approximations off / late): max scaled residual {worst:.2e} against 1e-3 -> {'PASS' if ok1 else 'FAIL'}")
P(f"R3n3-M twin (theta = -k v): max {worstM:.2e} -> {'FAILS as predicted' if worstM > 1e-3 else 'DOES NOT FAIL (twin did not bite)'}")
L = np.arange(2, 2501)
cl0 = camb.get_results(params(False)).get_total_cls(2500, CMB_unit="muK")
cl1 = res.get_total_cls(2500, CMB_unit="muK")
TT0, EE0, TE0 = cl0[2:, 0], cl0[2:, 1], cl0[2:, 3]; TT1, EE1, TE1 = cl1[2:, 0], cl1[2:, 1], cl1[2:, 3]
cv = np.sqrt(2 / (2 * L + 1))
mTT = float(np.max(np.abs(TT1 - TT0) / (TT0 * cv))); mEE = float(np.max(np.abs(EE1 - EE0) / (EE0 * cv)))
mTE = float(np.max(np.abs(TE1 - TE0) / np.sqrt((TT0 * EE0 + TE0 ** 2) / (2 * L + 1))))
ok2 = max(mTT, mEE, mTE) <= 0.1
P(f"C_l check (production vs R3n3 settings, l 2-2500, units of cosmic variance): TT {mTT:.3f}, EE {mEE:.3f}, TE {mTE:.3f}; line 0.1 -> {'PASS' if ok2 else 'FAIL'}")
P(f"A10 S13d VERDICT: {'R3n3 PASS and C_l PASS -> COMPLETE-WITH-NUMERICS (P17)' if ok1 and ok2 else 'OPEN'}")
open(os.path.join(HERE, "drv1_a10_camb.out"), "w").write("\n".join(out) + "\n")
