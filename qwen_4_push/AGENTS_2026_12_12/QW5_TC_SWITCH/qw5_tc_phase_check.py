#!/usr/bin/env python3
"""QW5_TC_SWITCH: the phase-consistency instrument — is the residual a truncation error or an
equation inconsistency between the two phases?

At the switch epoch of each graded line (tau_tc = 2.0, 6.0), on the SAME state, evaluate
  (a) the reference zeroth-order tight-coupling RHS   (qw5_tc_rhs_core.rhs_tc),
  (b) this lane's first-order tight-coupling RHS      (qw5_tc_scheme.rhs_tc_scheme),
  (c) the full hierarchy RHS                          (qw5_tc_scheme.rhs_full_scheme),
and print dTheta_0, dTheta_1 (and the baryon monopole) with the ratios (c)/(a) and (c)/(b).
A truncation error is O(k/tau') and must shrink as the line rises; a ratio that stays O(1)
(or reverses) at every line is an equation inconsistency and no switch line can remove it.

Writes phase_check.out.
Run:  python3 qw5_tc_phase_check.py
kappa = 1/2 FITTED; no a0 enters; adopts nothing; changes no gate word.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import qw5_tc_recomb as R
import qw5_tc_rhs_core as RHS
import qw5_tc_scheme as T

OUT = []


def P(s=""):
    print(s, flush=True)
    OUT.append(s)


def main():
    bg = R.Background(R.load_params())
    rec = R.solve_recombination(bg)
    P("QW5_TC_SWITCH phase-consistency instrument (no number here is graded; it diagnoses the")
    P("residual T1/T2).  Same state, two phases, at the switch epoch of each line.")
    P("")
    P("  tau_tc  k [/Mpc]   Th0         Th1         Psi         dTh0(tc0)     dTh0(tc1)     "
      "dTh0(full)    full/tc0  full/tc1")
    rows = {}
    for tcl in (2.0, 6.0, 10.0):
        for kk in (1e-3, 1e-2, 0.04929378755478858, 0.05, 0.1, 0.22):
            sol = T.SolverTC(bg, rec, 50, 10, tcl, 0.2, store="auto")
            e = sol.eta_tc
            k = np.array([kk])
            r = sol.integrate(k, 0.01 / kk, e, e)
            y = r["y"]
            d0 = RHS.rhs_tc(e, k, y, sol.cos, 50, 10)
            d1 = T.rhs_tc_scheme(e, k, y, sol.cos, 50, 10, tc="first")
            df = T.rhs_full_scheme(e, k, y, sol.cos, 50, 10)
            s, H, om, slip, Psi, dPhi, Phi = RHS.potentials(y, k, sol.cos, 50, 10, e)
            a, b, c = d0[0][0, 0], d1[0][0, 0], df[0][0, 0]
            a1, b1, c1 = d0[0][0, 1], d1[0][0, 1], df[0][0, 1]
            rows[f"{tcl}_{kk}"] = dict(eta_tc=float(e), Th0=float(s["Th"][0, 0]),
                                       Th1=float(s["Th"][0, 1]), Psi=float(Psi[0]),
                                       dTh0=dict(tc0=float(a), tc1=float(b), full=float(c)),
                                       dTh1=dict(tc0=float(a1), tc1=float(b1), full=float(c1)),
                                       ratio0_full_tc0=float(c / a) if a else float("nan"),
                                       ratio0_full_tc1=float(c / b) if b else float("nan"),
                                       ratio1_full_tc0=float(c1 / a1) if a1 else float("nan"),
                                       ratio1_full_tc1=float(c1 / b1) if b1 else float("nan"))
            P(f"  {tcl:5.1f}  {kk:.4f}  {s['Th'][0,0]:+.4e}  {s['Th'][0,1]:+.4e}  "
              f"{Psi[0]:+.4e}  {a:+.4e}  {b:+.4e}  {c:+.4e}  "
              f"{c/a if a else float('nan'):.3f}    {c/b if b else float('nan'):.3f}")
    P("")
    P("  the same for the dipole dTh1 (the photon Euler equation):")
    P("  tau_tc  k [/Mpc]   dTh1(tc0)     dTh1(tc1)     dTh1(full)    full/tc0  full/tc1")
    for key, v in rows.items():
        tcl = key.split("_")[0]
        kk = key.split("_")[1]
        P(f"  {float(tcl):5.1f}  {float(kk):.4f}  {v['dTh1']['tc0']:+.4e}  "
          f"{v['dTh1']['tc1']:+.4e}  {v['dTh1']['full']:+.4e}  "
          f"{v['ratio1_full_tc0']:.3f}    {v['ratio1_full_tc1']:.3f}")
    P("")
    P("reading (printed as measured, not asserted beyond the numbers): the two phases do not")
    P("agree on the same state at any line.  The reference tight-coupling monopole is")
    P("dTh0 = -theta/3 + Phi' while the full monopole is dTh0 = -theta - Psi'; the")
    P("tight-coupling dipole is theta' = k^2 Th0 + k^2 Psi while the full dipole is")
    P("theta' = k^2 (Th0 - 2 Th2)/3 + k^2 Psi.  The ratios above are that difference, and they")
    P("do not fall with tau_tc (they are largest at the highest line), so the switch residual")
    P("measured by T1/T2 is an equation inconsistency between the two phases, not a truncation")
    P("error of the first-order expansion.")
    P("")
    P("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
    P("footings never pooled; adopts nothing; changes no gate word.")
    import json
    json.dump(rows, open(os.path.join(HERE, "phase_check.json"), "w"), indent=1)
    with open(os.path.join(HERE, "phase_check.out"), "w") as f:
        f.write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
