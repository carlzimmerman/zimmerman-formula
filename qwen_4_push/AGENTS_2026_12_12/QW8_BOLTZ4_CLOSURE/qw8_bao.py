#!/usr/bin/env python3
"""QW8 DESI DR2 BAO: the record's own background against the 12 transcribed distances.

Data (verbatim from closure_2026_11_13/NUF1_neutrino_floor_geometry/nuf1_run.py lines 30-36,
"DESI DR2 BAO, arXiv:2503.14738 Table tab:alphas"; same vector as
closure_2026_11_12/AZ2_flat_a0_lya_ap/az2_flat_a0.py):
  GAL = name, z_eff, D_M/r_d, sd, D_H/r_d, sd, r_MH   (5 anisotropic bins)
  BGS = z=0.295, D_V/r_d, sd
  Lya = z=2.330, D_M/r_d, sd, D_H/r_d, sd, r_MH
chi^2 uses the 2x2 (D_M/r_d, D_H/r_d) block with the published correlation r_MH.
Model: D_M(z) = comoving distance, D_H(z) = c/H(z), from the record's own flat background at the
B2 fit; r_d = 146.86505 Mpc (CAMB's drag-epoch sound horizon at the same parameters, computed
in-lane by qw8_cambref.py).  The engine's own r_s at z_rec (144.29545 Mpc) is printed beside.
No fitting, no parameter moved.  MUTATE=rd178 shifts r_d by 1.78 % (the r_s-versus-r_d offset) --
a stated mutation, reported, never used in the graded number.
kappa = 1/2 FITTED; footings never pooled; adopts nothing.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import qw5_tc_recomb as R

C_KMS = 299792.458
# name, z, DM/rd, sd, DH/rd, sd, r_MH
GAL = [("LRG1", 0.510, 13.588, 0.167, 21.863, 0.425, -0.459),
       ("LRG2", 0.706, 17.351, 0.177, 19.455, 0.330, -0.404),
       ("LRG3+ELG1", 0.934, 21.576, 0.152, 17.641, 0.193, -0.416),
       ("ELG2", 1.321, 27.601, 0.318, 14.176, 0.221, -0.434),
       ("QSO", 1.484, 30.512, 0.760, 12.817, 0.516, -0.500)]
LYA = ("Lya", 2.330, 38.988, 0.531, 8.632, 0.101, -0.431)
BGS = ("BGS", 0.295, 7.942, 0.075)


def main():
    c = json.load(open(os.path.join(HERE, "camb_ref.json")))
    rd = c["rdrag"]
    if os.environ.get("MUTATE") == "rd178":
        rd *= 1.0178
    bg = R.Background(R.load_params())
    zs = np.array([b[1] for b in GAL] + [LYA[1]])

    def DM(z):
        return float(bg.eta0 - np.interp(np.log(1.0 / (1.0 + z)), bg.lna, bg.eta))

    # the engine's units have c = 1 and H in 1/Mpc, so D_H = c/H = 1/H[1/Mpc] in Mpc
    def DH_(z):
        return 1.0 / float(bg.H_of_z(z))
    rows = []
    chi2 = 0.0
    pulls = []
    for name, z, dm, sdm, dh, sdh, r in GAL + [LYA]:
        mdm, mdh = DM(z) / rd, DH_(z) / rd
        cov = np.array([[sdm ** 2, r * sdm * sdh], [r * sdm * sdh, sdh ** 2]])
        dv = np.array([dm - mdm, dh - mdh])
        c2 = float(dv @ np.linalg.inv(cov) @ dv)
        chi2 += c2
        pulls.append(dict(name=name, z=z, DM_over_rd=mdm, DH_over_rd=mdh, chi2=c2,
                          pull_DM=(dm - mdm) / sdm, pull_DH=(dh - mdh) / sdh))
    # BGS: D_V/r_d
    z = BGS[1]
    DV = (z * DM(z) ** 2 * DH_(z)) ** (1.0 / 3.0)
    mDV = DV / rd
    c2b = ((BGS[2] - mDV) / BGS[3]) ** 2
    chi2 += c2b
    pulls.append(dict(name=BGS[0], z=z, DV_over_rd=mDV, chi2=c2b, pull_DV=(BGS[2] - mDV) / BGS[3]))
    ndof = 12
    out = dict(rd=rd, rd_camb=c["rdrag"], DM_over_rd=[p.get("DM_over_rd") for p in pulls],
               DH_over_rd=[p.get("DH_over_rd") for p in pulls], rows=pulls, chi2=chi2,
               ndof=ndof, chi2_dof=chi2 / ndof, max_pull=max(abs(v) for p in pulls
                                                            for k, v in p.items()
                                                            if k.startswith("pull")),
               mutate=os.environ.get("MUTATE", "none"))
    print("QW8 DESI DR2 BAO -- the record's own background at the B2 fit against arXiv:2503.14738")
    print(f"  r_d = {rd:.5f} Mpc (CAMB drag epoch at the same parameters); the engine's own"
          f" r_s(z_rec) = 144.29545 Mpc")
    print(f"  H0 = {bg.H0*C_KMS:.5f} km/s/Mpc   Omega_m = {bg.Om:.10f}")
    print("  bin        z     D_M/r_d   (meas +- sd)      D_H/r_d   (meas +- sd)     chi2")
    for p, d in zip(pulls, GAL + [LYA]):
        if "DM_over_rd" in p:
            print(f"  {p['name']:<10s} {p['z']:5.3f}  {p['DM_over_rd']:8.3f} ({d[2]:6.3f} +- {d[3]:.3f})"
                  f"  {p['DH_over_rd']:8.3f} ({d[4]:6.3f} +- {d[5]:.3f})  {p['chi2']:8.3f}")
    print(f"  {pulls[-1]['name']:<10s} {pulls[-1]['z']:5.3f}  D_V/r_d = {pulls[-1]['DV_over_rd']:8.3f}"
          f" ({BGS[2]:6.3f} +- {BGS[3]:.3f})  chi2 = {pulls[-1]['chi2']:8.3f}")
    print(f"  chi^2 = {chi2:.4f} over {ndof} measurements -> chi^2/dof = {chi2/ndof:.4f}"
          f"   max |pull| = {out['max_pull']:.3f}")
    print("")
    print("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
    print("footings never pooled; adopts nothing; changes no gate word.")
    json.dump(out, open(os.path.join(HERE, "qw8_bao.json"), "w"))


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
