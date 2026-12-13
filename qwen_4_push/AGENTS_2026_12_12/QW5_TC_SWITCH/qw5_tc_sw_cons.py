#!/usr/bin/env python3
"""QW5_TC_SWITCH: the superhorizon evolution of (Theta_0+Psi) under the improved scheme (T3).

Recomputes, from this lane's own engine: (Theta_0+Psi)/zeta at k eta = 0.3, 0.6, 1.0, at
eta_hc = 1/k and at eta_rec, for k = 1e-3, 3e-3, 1e-2 /Mpc; the frozen L1(c) ratio; the drift
across the superhorizon window; and the analytic tight-coupling reading
exp(-(k eta)^2/2) (the R -> 0 solution of (Theta_0+Psi)' = -k Theta_1, Theta_1' = k(Theta_0+Psi)).
Writes sw_cons.out.

Run:  python3 qw5_tc_sw_cons.py
kappa = 1/2 FITTED; no a0 enters; adopts nothing; changes no gate word.
"""
import math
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
    P("QW5_TC_SWITCH superhorizon evolution of (Theta_0 + Psi)/zeta; improved scheme")
    P(f"eta_rec = {rec['eta_rec']:.2f} Mpc, eta_0 = {bg.eta0:.2f} Mpc")
    P("")
    P("  k [/Mpc]   0.3/k        0.6/k        1.0/k        eta_hc      eta_rec     "
      "drift(0.3->1)  analytic")
    rows = {}
    for kk in (1e-3, 3e-3, 1e-2):
        sol = T.SolverTC(bg, rec, 50, 10, 2.0, 0.2, store="auto")
        v = {}
        for tag, e in (("03", 0.3 / kk), ("06", 0.6 / kk), ("10", 1.0 / kk),
                       ("hc", 1.0 / kk), ("rec", rec["eta_rec"])):
            r = sol.integrate(np.array([kk]), 0.01 / kk, e, e)
            s, H, om, slip, Psi, dPhi, Phi = RHS.potentials(r["y"], np.array([kk]), sol.cos,
                                                            50, 10, e)
            v[tag] = float(s["Th"][0, 0] + Psi[0])
        drift = v["10"] / v["03"] - 1.0
        ana = math.exp(-0.5 * (1.0 ** 2 - 0.3 ** 2)) - 1.0
        rows[str(kk)] = dict(v=v, drift=drift, analytic=ana,
                             l1c=abs(v["rec"] / v["hc"] - 1.0))
        P(f"  {kk:.4f}  {v['03']:+.6f}  {v['06']:+.6f}  {v['10']:+.6f}  {v['hc']:+.6f}  "
          f"{v['rec']:+.6f}  {drift:+.4f}      {ana:+.4f}")
    P("")
    P("reading: the frozen L1(c) ratio compares eta_rec with eta_hc = 1/k; for k = 1e-3 and 3e-3")
    P("both points are superhorizon at recombination, so that ratio measures superhorizon")
    P("evolution, not horizon crossing (the predecessor's D7).  The analytic column is the")
    P("tight-coupling superhorizon solution of the same window: (Theta_0+Psi) is NOT exactly")
    P("conserved at k eta ~ 1; it decays as exp(-(k eta)^2/2) in the R -> 0 limit, i.e. by")
    P(f"{abs(math.exp(-0.5*(1.0**2-0.3**2))-1.0)*100:.0f} % across the window.  The measured drift is reported against")
    P("that expectation, per k, in QW5_TC_SWITCH_results.json (T3).")
    P("")
    P("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
    P("footings never pooled; adopts nothing; changes no gate word.")
    with open(os.path.join(HERE, "sw_cons.out"), "w") as f:
        f.write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
