#!/usr/bin/env python3
"""QW6_BOLTZ3_RECONCILE: the phase instrument (P1) and the factor-3 provenance.

On the SAME state at the SAME epoch (the switch epoch of each frozen line) evaluate
  (a) the published tight-coupling pair  (qw5_tc_scheme.rhs_tc_scheme, tc="first")
  (b) this lane's repaired tight-coupling pair (qw6_b3_correction.rhs_tc)
  (c) the published full hierarchy (qw5_tc_scheme.rhs_full_scheme)
  (d) this lane's repaired full hierarchy (qw6_b3_correction.rhs_full)
and print dTheta_0, dTheta_1 with the ratios.  The frozen P1 line: with the repair the ratio
full/tc is 1 to <= 0.05; before the repair it is the measured 3.18-3.80.

Writes phase.out and phase.json.  No number here is graded except P1's own frozen line.

kappa = 1/2 FITTED; no a0 enters; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import qw5_tc_recomb as R
import qw5_tc_rhs_core as RHS
import qw5_tc_scheme as T
import qw6_b3_correction as C
import qw6_b3_engine as E

OUT = []


def P(s=""):
    print(s, flush=True)
    OUT.append(s)


def main():
    bg = R.Background(R.load_params())
    rec = R.solve_recombination(bg)
    P("QW6_BOLTZ3_RECONCILE phase instrument (P1): the record-level l=0/l=1 equation diff")
    P("")
    P("THE ONE-LINE DIFF (theta = k Theta_1, as the engine stores it):")
    P("  tight coupling :  dTheta_0 = -theta/3 + Phi'   theta' = k^2 Theta_0            + k^2 Psi")
    P("  full hierarchy :  dTheta_0 = -theta   - Psi'   theta' = k^2(Theta_0-2Theta_2)/3 + k^2 Psi")
    P("")
    P("PROVENANCE OF THE 3: Theta(k,mu) = sum_l (-i)^l (2l+1) Theta_l P_l(mu) gives")
    P("  int mu P_1 dmu/2 = 1/3  and  int mu Theta dmu/2 = -i Theta_1, while the momentum flux")
    P("  T^0_i = (4/3) rho v_i fixes v_gamma = 3 Theta_1, i.e. theta_gamma = 3 k Theta_1.")
    P("The tight-coupling pair IS the fluid conservation system (continuity")
    P("delta' = -(4/3)theta + 4Phi', Euler theta' = k^2 delta/4 + k^2 Psi) written for the PHYSICAL")
    P("velocity but stored in the slot the full hierarchy reads as the Legendre coefficient.")
    P("One slot, two variables, ratio exactly 3.")
    P("")
    P("The repaired pair (this lane), one normalisation -- the exact Legendre moments:")
    P("  l=0 : Theta_0' = -k Theta_1 + Phi'          l=1 : Theta_1' = k(Theta_0-2Theta_2)/3 + k Psi/3")
    P("  drag: -Gamma(Theta_1 - v_b/3);  baryon: (Gamma/R)(3 k Theta_1 - theta_b)")
    P("")
    P("  tau_tc  k [/Mpc]   dTh0(tc.pub)  dTh0(full.pub)  ratio   | dTh0(tc.rep)  dTh0(full.rep)  ratio")
    rows = {}
    for tcl in (2.0, 6.0, 10.0):
        for kk in (1e-3, 0.04929378755478858, 0.1):
            solp = T.SolverTC(bg, rec, 50, 10, tcl, 0.2, store="auto")
            solr = E.SolverRep(bg, rec, 50, 10, tcl, 0.2, repair="all")
            e = solr.eta_tc
            k = np.array([kk])
            yp = solp.integrate(k, 0.01 / kk, solp.eta_tc, solp.eta_tc)["y"]
            yr = solr.integrate(k, 0.01 / kk, e, e)["y"]
            d_tc_p = T.rhs_tc_scheme(solp.eta_tc, k, yp, solp.cos, 50, 10, tc="first")
            d_fu_p = T.rhs_full_scheme(solp.eta_tc, k, yp, solp.cos, 50, 10)
            d_tc_r = C.rhs_tc(e, k, yr, solr.cos, 50, 10, repair="all")
            d_fu_r = C.rhs_full(e, k, yr, solr.cos, 50, 10, repair="all")
            a0, c0 = d_tc_p[0][0, 0], d_fu_p[0][0, 0]
            b0, e0 = d_tc_r[0][0, 0], d_fu_r[0][0, 0]
            a1, c1 = d_tc_p[0][0, 1], d_fu_p[0][0, 1]
            b1, e1 = d_tc_r[0][0, 1], d_fu_r[0][0, 1]
            rows[f"{tcl}_{kk}"] = dict(
                eta_tc=float(e),
                pub=dict(tc0=float(a0), full0=float(c0), tc1=float(a1), full1=float(c1),
                         ratio0=float(c0 / a0), ratio1=float(c1 / a1)),
                rep=dict(tc0=float(b0), full0=float(e0), tc1=float(b1), full1=float(e1),
                         ratio0=float(e0 / b0), ratio1=float(e1 / b1)))
            P(f"  {tcl:5.1f}  {kk:.4f}  {a0:+.4e}  {c0:+.4e}  {c0/a0:+.4f}   | {b0:+.4e}  "
              f"{e0:+.4e}  {e0/b0:+.5f}")
    P("")
    P("  tau_tc  k [/Mpc]   dTh1(tc.pub)  dTh1(full.pub)  ratio   | dTh1(tc.rep)  dTh1(full.rep)  ratio")
    for key, v in rows.items():
        tcl, kk = key.split("_")
        pub, rep = v["pub"], v["rep"]
        P(f"  {float(tcl):5.1f}  {float(kk):.4f}  {pub['tc1']:+.4e}  {pub['full1']:+.4e}  "
          f"{pub['ratio1']:+.4f}   | {rep['tc1']:+.4e}  {rep['full1']:+.4e}  {rep['ratio1']:+.5f}")
    p1_pub = max(abs(v["pub"]["ratio0"] - 1) for v in rows.values())
    p1_rep = max(abs(v["rep"]["ratio0"] - 1) for v in rows.values())
    p1_rep1 = max(abs(v["rep"]["ratio1"] - 1) for v in rows.values())
    P("")
    P(f"P1 (dTheta_0 full/tc, max |ratio-1| over the table):  published {p1_pub:.4f}  ->  "
      f"repaired {p1_rep:.2e}")
    P(f"P1 (dTheta_1 full/tc, max |ratio-1| over the table):  repaired {p1_rep1:.2e}")
    P("  frozen line: <= 0.05 with the repair (the O(1/Gamma) truncation of the switch seeding), "
      "and the published value must be the 3.18-3.80 class.")
    P("")
    P("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
    P("footings never pooled; adopts nothing; changes no gate word.")
    json.dump(dict(rows=rows, p1_pub=p1_pub, p1_rep=p1_rep, p1_rep_dipole=p1_rep1,
                   line=0.05, pass_=bool(p1_rep <= 0.05 and p1_pub > 1.0)),
              open(os.path.join(HERE, "phase.json"), "w"), indent=1)
    with open(os.path.join(HERE, "phase.out"), "w") as f:
        f.write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
