#!/usr/bin/env python3
"""QW6_BOLTZ3_RECONCILE: the CAMB 1.6.6 reference at the record's own parameters.

Local build, no network.  Writes camb_ref.out.
kappa = 1/2 FITTED; no a0 enters; footings never pooled; adopts nothing; changes no gate word.
"""
import math
import os

import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "4")
import camb  # noqa: E402

import qw5_tc_recomb as R  # noqa: E402

OUT = []


def P(s=""):
    print(s, flush=True)
    OUT.append(s)


def main():
    pr = R.load_params()
    As = math.exp(pr["lnA"]) * 1e-10
    p = camb.CAMBparams()
    p.set_cosmology(H0=100 * pr["h"], ombh2=pr["ob"], omch2=pr["oc"], tau=pr["tau"],
                    mnu=0.0, num_massive_neutrinos=0, nnu=3.046, TCMB=2.7255)
    p.InitPower.set_params(As=As, ns=pr["ns"])
    p.set_for_lmax(2500)
    r = camb.get_results(p)
    dp = r.get_derived_params()
    P(f"QW6_BOLTZ3_RECONCILE: CAMB {camb.__version__} reference at the record's B2 fit "
      f"(closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_canonical_cold.json)")
    P(f"  H0 = {100*pr['h']:.6f}; omega_b = {pr['ob']:.9f}; omega_c = {pr['oc']:.9f}; "
      f"tau = {pr['tau']:.9f}; ln(1e10 A_s) = {pr['lnA']:.9f}; n_s = {pr['ns']:.9f}; "
      f"T_CMB = 2.7255 K; N_eff = 3.046; massless neutrinos")
    P(f"  zstar = {dp['zstar']:.6f}; rstar = {dp['rstar']:.6f} Mpc; "
      f"l_A = {np.pi/(dp['thetastar']/100.0):.4f}; tau_maxvis = {r.tau_maxvis:.4f}")
    zg = np.array([1500., 1400., 1300., 1200., 1100., 1000., 900., 800.])
    xe = r.get_background_redshift_evolution(zg, ["x_e"], format="dict")["x_e"]
    P("  x_e (CAMB Recfast): " + " ".join(f"z={z:.0f}:{x:.6f}" for z, x in zip(zg, xe)))
    D = r.get_total_cls(2500, CMB_unit="muK")
    P("  D_l (muK^2) TT / EE / TE at the reported multipoles:")
    for l in (2, 5, 10, 15, 20, 30, 60, 100, 150, 200, 221, 300, 400, 500, 550, 700, 800,
              1000, 1500, 2000):
        P(f"    l = {l:5d}  TT {D[l,0]:11.3f}  EE {D[l,1]:11.3f}  TE {D[l,3]:11.3f}")
    P("")
    P("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
    P("footings never pooled; adopts nothing; changes no gate word.")
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "camb_ref.out"), "w") as f:
        f.write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
