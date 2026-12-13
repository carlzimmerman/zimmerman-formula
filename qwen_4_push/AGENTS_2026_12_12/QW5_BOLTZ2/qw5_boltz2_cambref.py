#!/usr/bin/env python3
"""QW5_BOLTZ2 reference capture: CAMB 1.6.6 at the record's B2 parameters.

The record's recombination reference.  CAMB's default recombination model IS Recfast
(RECFAST_fudge = 1.125, RECFAST_fudge_He = 0.86, RECFAST_Heswitch = 6), so this is the
known answer the lane's own RECFAST-type solver is checked against (K-REC, R1, R2).
Writes camb_ref.out.

kappa = 1/2 FITTED; footings never pooled; adopts nothing.  No a0 enters: this is GR + the
record's own B2 fit.
"""
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
PARFILE = os.path.join(REPO, "closure_2026_11_07", "F1A_primary_cmb_audit", "parts",
                       "fit_B2_canonical_cold.json")


def main():
    import camb
    pr = json.load(open(PARFILE))["pars"]
    out = []

    def P(s=""):
        print(s, flush=True)
        out.append(s)
    p = camb.CAMBparams()
    p.set_cosmology(H0=100 * pr["h"], ombh2=pr["ob"], omch2=pr["oc"], tau=pr["tau"],
                    mnu=0.0, num_massive_neutrinos=0, nnu=3.046, TCMB=2.7255)
    p.InitPower.set_params(As=math.exp(pr["lnA"]) * 1e-10, ns=pr["ns"])
    p.set_for_lmax(2500)
    r = camb.get_results(p)
    dp = r.get_derived_params()
    P("CAMB reference at the record's B2 parameters (closure_2026_11_07/F1A_primary_cmb_audit/"
      "parts/fit_B2_canonical_cold.json)")
    P(f"CAMB version: {camb.__version__}")
    P(f"parameters: {pr}")
    P(f"recombination model: {type(p.Recomb).__name__} (CAMB default; RECFAST_fudge = "
      f"{p.Recomb.RECFAST_fudge}, fudge_He = {p.Recomb.RECFAST_fudge_He}, Heswitch = "
      f"{p.Recomb.RECFAST_Heswitch})")
    P("")
    P(f"zstar            = {dp['zstar']:.10f}")
    P(f"rstar            = {dp['rstar']:.8f} Mpc")
    P(f"thetastar        = {dp['thetastar']:.10f}  (l_A = pi/theta = "
      f"{np.pi/(dp['thetastar']/100.0):.6f})")
    P(f"tau_maxvis       = {r.tau_maxvis:.6f} Mpc  (conformal time at the visibility maximum)")
    P(f"zdrag            = {dp['zdrag']:.6f};  rdrag = {dp['rdrag']:.6f} Mpc")
    P(f"zeq              = {dp['zeq']:.6f}")
    P("")
    P("x_e(z) (CAMB's own Recfast history, electrons per H nucleus):")
    zg = np.array([3000., 2500., 2000., 1500., 1400., 1300., 1200., 1150., 1100., 1050.,
                   1000., 950., 900., 800., 500., 200., 100., 0.])
    xe = r.get_background_redshift_evolution(zg, ["x_e"], format="dict")["x_e"]
    for zz, xx in zip(zg, xe):
        P(f"   z = {zz:7.1f}  x_e = {xx:.6e}")
    P("")
    P("note: CAMB's get_total_cls(CMB_unit='muK') returns D_l = l(l+1)C_l/2pi in muK^2; the")
    P("lane converts to C_l before applying the record's cosmic-variance statistic.")
    P("")
    P("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
    P("footings never pooled; adopts nothing; changes no gate word.")
    with open(os.path.join(HERE, "camb_ref.out"), "w") as f:
        f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
