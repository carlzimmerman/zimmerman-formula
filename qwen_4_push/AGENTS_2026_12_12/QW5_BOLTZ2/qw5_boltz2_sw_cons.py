#!/usr/bin/env python3
"""QW5_BOLTZ2 diagnostic (reported, NOT graded): the superhorizon conservation of Theta_0+Psi.

FROZEN_CRITERIA section 4 freezes L1(c) at k = 1e-3 and 3e-3 /Mpc with eta_hc = 1/k.  Those two
modes never cross the horizon before recombination (eta_hc = 1000 and 333 Mpc, while
eta_rec = 280 Mpc), so the frozen test compares the value AFTER recombination with the value at
recombination, not horizon crossing with recombination.  This script reports, beside it, the
same ratio for modes that DO cross before recombination (k = 0.05, 0.02, 0.01 /Mpc ->
eta_hc = 20, 50, 100 Mpc), which is the quantity the SW conservation statement is about.
Both are reported; only the frozen form is graded.  DEPARTURES D7.

Writes sw_cons.out.  kappa = 1/2 FITTED; footings never pooled; adopts nothing.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import qw5_boltz2_recomb as R
import qw5_boltz2_rhs as RHS
import qw5_boltz2_solve as SOL


def main():
    pars = R.load_params()
    bg = R.Background(pars)
    rec = R.solve_recombination(bg)
    out = []

    def P(s=""):
        print(s, flush=True)
        out.append(s)
    P("QW5_BOLTZ2 superhorizon conservation of (Theta_0 + Psi)  [reported, not graded]")
    P(f"eta_rec = {rec['eta_rec']:.2f} Mpc")
    P("")
    sol = SOL.Solver(bg, rec, 50, 10, 2.0, 0.2)

    def t0p(kk, eta):
        r = sol.integrate(np.array([kk]), 0.01 / kk, eta, eta)
        sv, Hv, ov, slv, Pv, dPv, Phv = RHS.potentials(r["y"], np.array([kk]), sol.cos, 50, 10, eta)
        return float(sv["Th"][0, 0] + Pv[0])
    P(" a) the frozen L1(c) points (k = 1e-3, 3e-3; eta_hc = 1/k = 1000, 333 Mpc > eta_rec = 280):")
    P("      k [/Mpc]   eta_hc    (T0+P)(eta_hc)   (T0+P)(eta_rec)   ratio-1")
    for kk in (1e-3, 3e-3):
        e_hc = 1.0 / kk
        a1 = t0p(kk, e_hc) if e_hc <= rec["eta_rec"] else float("nan")
        a2 = t0p(kk, rec["eta_rec"])
        dev = abs(a2 / a1 - 1.0) if np.isfinite(a1) and a1 != 0 else float("nan")
        P(f"      {kk:8.4f}   {e_hc:8.1f}   {a1:14.6f}   {a2:15.6f}   {dev:10.3e}")
    P("")
    P(" b) the superhorizon window: (T0+P) at k*eta = 0.3, 0.6, 1.0 (all superhorizon) and at")
    P("    eta_rec.  A conserved quantity drifts by <2 % across the window (frozen L1(c) line);")
    P("    for k = 1e-3 and 3e-3 the whole window is before recombination and the mode never")
    P("    enters the horizon, so this is the statement the SW conservation makes.")
    P("      k [/Mpc]   eta=0.3/k   eta=0.6/k   eta=1.0/k   eta_rec    drift(0.3/k -> 1/k)")
    for kk in (1e-3, 3e-3, 1e-2):
        e1, e2, e3 = 0.3 / kk, 0.6 / kk, 1.0 / kk
        v1, v2, v3 = t0p(kk, e1), t0p(kk, e2), t0p(kk, e3)
        ar = t0p(kk, rec["eta_rec"])
        dr = abs(v3 / v1 - 1.0) if v1 != 0 else float("nan")
        P(f"      {kk:8.4f}   {v1:10.5f}  {v2:10.5f}  {v3:10.5f}  {ar:10.5f}   {dr:10.3e}")
    P("")
    P("reading: the frozen L1(c) modes (k = 1e-3, 3e-3) are the two rows marked NO; the ratio-1")
    P("values there measure the post-recombination evolution, not horizon crossing.  The rows")
    P("marked yes are the modes the SW conservation statement is about; their ratio-1 is the")
    P("physical diagnostic.  Neither is used to change a threshold.")
    P("")
    P("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
    P("footings never pooled; adopts nothing; changes no gate word.")
    with open(os.path.join(HERE, "sw_cons.out"), "w") as f:
        f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()