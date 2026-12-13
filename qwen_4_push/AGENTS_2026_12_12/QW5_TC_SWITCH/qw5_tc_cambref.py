#!/usr/bin/env python3
"""QW5_TC_SWITCH: the CAMB 1.6.6 reference at the record's own fitted parameters.

Writes camb_ref.out: the derived parameters used by R1/R2/L2 (zstar, rstar, thetastar, l_A,
tau_maxvis), the Recfast x_e(z) table used by K-REC, the lensed TT/EE/TE D_l used by C-KA,
K-ISW, K-E, and C0's two settings.  No network: CAMB is the local build.

Run:  python3 qw5_tc_cambref.py
kappa = 1/2 FITTED; no a0 enters; adopts nothing; changes no gate word.
"""
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
import qw5_tc_recomb as R

OUT = []


def P(s=""):
    print(s, flush=True)
    OUT.append(s)


def main():
    import camb
    pr = R.load_params()
    P("QW5_TC_SWITCH CAMB reference (CAMB %s) at the record's fitted parameters" % camb.__version__)
    P("parameters (closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_canonical_cold.json,")
    P("pin 215ea5a09c): " + ", ".join(f"{k}={v}" for k, v in sorted(pr.items())))
    P("")
    p = camb.CAMBparams()
    p.set_cosmology(H0=100 * pr["h"], ombh2=pr["ob"], omch2=pr["oc"], tau=pr["tau"],
                    mnu=0.0, num_massive_neutrinos=0, nnu=3.046, TCMB=2.7255)
    p.InitPower.set_params(As=math.exp(pr["lnA"]) * 1e-10, ns=pr["ns"])
    p.set_for_lmax(2500)
    r = camb.get_results(p)
    dp = r.get_derived_params()
    P(f"zstar = {dp['zstar']:.7f}")
    P(f"rstar = {dp['rstar']:.8f} Mpc")
    P(f"thetastar = {dp['thetastar']:.7f} (100 theta)")
    P(f"l_A = pi/theta = {float(np.pi/(dp['thetastar']/100.0)):.4f}")
    P(f"tau_maxvis = {float(r.tau_maxvis):.4f} Mpc")
    P("")
    zg = np.array([1500., 1400., 1300., 1200., 1100., 1000., 900., 800.])
    xe = r.get_background_redshift_evolution(zg, ["x_e"], format="dict")["x_e"]
    P("Recfast x_e(z) (the K-REC reference):")
    for z, x in zip(zg, xe):
        P(f"  z = {z:6.0f}  x_e = {float(x):.6e}")
    P("")
    tot = r.get_total_cls(2500, CMB_unit="muK")
    P("lensed D_l (muK^2) at the C-KA/K-ISW multipoles:")
    for ll in (2, 10, 221, 300, 550, 1000, 2000):
        P(f"  l = {ll:5d}  TT {float(tot[ll, 0]):10.1f}  EE {float(tot[ll, 1]):10.1f}  "
          f"TE {float(tot[ll, 3]):10.1f}")
    P("")
    P("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
    P("footings never pooled; adopts nothing; changes no gate word.")
    with open(os.path.join(HERE, "camb_ref.out"), "w") as f:
        f.write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
