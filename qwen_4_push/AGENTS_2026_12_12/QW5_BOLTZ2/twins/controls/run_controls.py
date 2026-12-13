#!/usr/bin/env python3
"""CONTROLS (each must PASS): K1 no-op, K2 RHS-vs-trajectory, K3 the momentum constraint,
K-REC the recombination known answer, K-E polarisation, K-ISW the ISW combination.

All are the functions of qw5_boltz2_checks.py, run here on their own so each control has its
own captured output.  A control that fails forces NO VERDICT on the row it guards.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
import qw5_boltz2_recomb as R
import qw5_boltz2_solve as SOL
import qw5_boltz2_checks as C

OUT = []


def P(s=""):
    print(s, flush=True)
    OUT.append(s)


if __name__ == "__main__":
    pars = R.load_params()
    bg = R.Background(pars)
    rec = R.solve_recombination(bg)
    P("QW5_BOLTZ2 controls (FROZEN_CRITERIA section 7)")
    P("")
    # K1: the same settings twice
    a = SOL.run_one(nmax=120, lmax=500, tcl=2.0, dtmax=0.2, tag="K1_a", verbose=False)
    b = SOL.run_one(nmax=120, lmax=500, tcl=2.0, dtmax=0.2, tag="K1_b", verbose=False)
    rel = float(np.max(np.abs(np.array(b["TT"]) - np.array(a["TT"]))
                       / np.maximum(np.abs(np.array(a["TT"])), 1e-300)))
    P(f"K1 (no-op, same settings twice): max relative C_l difference {rel:.2e} (thr 1e-10) -> "
      f"{'PASS' if rel <= 1e-10 else 'FAIL'}")
    # K2
    k2 = C.k2_rhs(bg, rec)
    P(f"K2 (RHS vs a 4th-order difference of the trajectory): {k2['rel_h05']:.2e} at h=0.0025 Mpc, "
      f"{k2['rel_h1']:.2e} at h=0.005 Mpc (thr 1e-8) -> {'PASS' if k2['pass_'] else 'FAIL'}")
    # K3
    k3 = C.k3_constraint(bg, rec)
    P(f"K3 (Poisson-constraint residual, graded on the subhorizon k=0.05/0.1): "
      f"{k3['max_subhorizon']:.3e}; superhorizon k=1e-3/1e-2 max {k3['max_residual']:.3e} "
      f"(thr 1e-3) -> {'PASS' if k3['pass_'] else 'FAIL'}")
    P(f"    per eta: {json.dumps(k3['eta_residuals'])}")
    # K-REC
    ref = C.camb_reference()
    rows = []
    for zz, xc in zip(ref["xe_z"], ref["xe"]):
        xm = float(np.interp(zz, rec["z"], rec["xe"]))
        rows.append((zz, xm, float(xc), xm / float(xc)))
    ok = all(0.90 <= q[3] <= 1.10 for q in rows)
    P(f"K-REC (x_e vs CAMB Recfast, thr 10 %): {'PASS' if ok else 'FAIL'}")
    for zz, xm, xc, rr in rows:
        P(f"    z = {zz:6.0f}  code {xm:.6e}  CAMB {xc:.6e}  ratio {rr:.4f}")
    # K-E / K-ISW
    run_p = SOL.run_one(nmax=120, lmax=500, tcl=2.0, dtmax=0.2, tag="KE_run", verbose=False)
    l = np.array(run_p["l"]); TT = np.array(run_p["TT"])
    D = l * (l + 1) * TT / (2 * np.pi)
    ke = C.ke_isw_cka(run_p, ref, l, TT, D)
    P(f"K-E (TE cross-correlation vs CAMB, thr 0.9): {ke['K_E']['te_corr']:.3f} -> "
      f"{'PASS' if ke['K_E']['pass_'] else 'FAIL'}")
    P(f"K-ISW (l=2..15 correlation >= 0.95, mean ratio in [0.8,1.2]): corr "
      f"{ke['K_ISW']['corr']:.3f}, ratio {ke['K_ISW']['mean_ratio']:.3f} -> "
      f"{'PASS' if ke['K_ISW']['pass_'] else 'FAIL'}")
    P("")
    P("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
    P("footings never pooled; adopts nothing; changes no gate word.")
    with open(os.path.join(HERE, "controls.out"), "w") as f:
        f.write("\n".join(OUT) + "\n")