#!/usr/bin/env python3
"""FBR1 A2, diagnostic (information): where the inside-r_ta neighbours' ESD comes from, to check the sign of the
audit's materiality line. Uses fbr1_g11a_audit.py's setup (executed up to its reproduction block). Canonical, CENTRAL
inputs. Adopts nothing."""
import os, sys, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "fbr1_g11a_audit.py")).read(); cut = src.index("# ---------------- reproduction")
g = {"__file__": os.path.join(HERE, "fbr1_g11a_audit.py"), "__name__": "audit_setup"}
exec(compile(src[:cut], "fbr1_g11a_audit.py", "exec"), g)
NS = g["NS"]; SC, MJ, NCNT, BINS, RR = NS["SC"], NS["MJ"], NS["NCNT"], NS["BINS"], NS["RR"]
f = "canonical"; dall, dimf = 0.095, NS["FIMF"]["central"]; dnb = dall + 0.5 * dimf
iR = [int(np.argmin(np.abs(RR - r))) for r in (0.304, 0.762, 1.915)]
for ib, b in enumerate(BINS):
    lg = b["lmG_med"] + dall + b["fe"] * dimf; rta = g["r_ta"](f, lg); ins = (SC < rta)
    n = NCNT[ib]; full = NS["nb_M3list"]("B", f, 3, b["z"], dnb, "R6c", 1.0)
    pts = [(lambda r, m=m * 10 ** dnb: m * np.ones_like(np.asarray(r, float))) for m in MJ]
    e_in_full = NS["nb_esd"](n * ins[:, None], full); e_in_pts = NS["nb_esd"](n * ins[:, None], pts)
    e_out = NS["nb_esd"](n * (~ins)[:, None], full)
    mass_s = (n * MJ[None, :] * 10 ** dnb).sum(1)
    print(f"bin {ib + 1}: r_ta {rta:.2f} Mpc; excess M_b by s ring (Mpc: M_b): " + ", ".join(f"{s:.2f}: {m:+.1e}" for s, m in zip(SC, mass_s) if s < 3.0))
    print(f"   ESD at R 0.30 / 0.76 / 1.92 Mpc: inside full halos {e_in_full[iR[0]]:+.3f} {e_in_full[iR[1]]:+.3f} {e_in_full[iR[2]]:+.3f}; "
          f"inside as points {e_in_pts[iR[0]]:+.3f} {e_in_pts[iR[1]]:+.3f} {e_in_pts[iR[2]]:+.3f}; outside {e_out[iR[0]]:+.3f} {e_out[iR[1]]:+.3f} {e_out[iR[2]]:+.3f} Msun/pc^2")
