#!/usr/bin/env python3
"""MUT2 charge bound: the derived chameleon/symmetron ESD against the fifth-force bounds.

Computes, on the committed cluster stack:
  (1) the fractional OUTER/MID ESD boost per unit beta^2 eps (eps = 1), i.e. dU/base;
  (2) the beta^2 eps needed for G13a's |Z| <= 2;
  (3) the maximum eps_cl allowed by the galaxy law bound eps_gal <= 1e-3/(2 beta^2),
      for each chameleon power p_s, and the resulting maximum boost.
The point: the same potential fixes eps_cl/eps_gal = (rho_gal/rho_cl)^p_s; the required
boost and the allowed boost are compared.  Information only; no gate word.
"""
import os, sys, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import mut2_core as M
import mut2_charge as CH

P = M.M1.P
m13 = CH._load13()
RG = m13.RG
rho_gal, rho_cl = CH.RHO_GAL, CH.RHO_CL

def boost(beta2, eps, m=1.0):
    co = CH.yukawa_g13(beta2, m, eps)
    out = {}
    for hk in m13.HK:
        base, dU = co[hk]["outer"]
        out[hk] = dU / base
    return out

def Z_at(beta2, eps, m=1.0):
    co = CH.yukawa_g13(beta2, m, eps)
    Z, Zm = CH.grade_yukawa_g13(co)
    return Z, Zm

P("MUT2 charge bound; kappa = 1/2 and 5.41 FITTED; no network")
P(f"rho_gal {rho_gal:.2g}, rho_cl {rho_cl:.2g} kg/m^3; ratio {rho_gal/rho_cl:.3g}")
# (1) the boost per unit beta^2 eps
b1 = boost(1.0, 1.0, 1.0)
P("(1) OUTER dU/base at beta^2 eps = 1, m = 1/Mpc: " + ", ".join(f"{k} {v:.4f}" for k, v in b1.items()))
Z1, Z1m = Z_at(1.0, 1.0, 1.0)
P("    Z at beta^2 eps = 1: OUTER " + ", ".join(f"{k} {v:+.3f}" for k, v in Z1.items())
  + "; MID " + ", ".join(f"{k} {v:+.3f}" for k, v in Z1m.items()))
# (2) the beta^2 eps needed for |Z| <= 2 (linear interpolation from A = 0)
Z0 = {hk: (m13.ZN4[hk]["G-OUT-M3"]["meas"] - m13.ZN4[hk]["G-OUT-M3"]["pred"]) / m13.ZN4[hk]["G-OUT-M3"]["s"] for hk in m13.HK}
P("    Z at A = 0: " + ", ".join(f"{k} {v:+.3f}" for k, v in Z0.items()))
need = {}
for hk in m13.HK:
    dz = Z0[hk] - Z1[hk]
    need[hk] = (Z0[hk] - 2.0) / dz if dz != 0 else float("inf")
P("(2) beta^2 eps needed for Z <= 2: " + ", ".join(f"{k} {v:.3f}" for k, v in need.items()))
# (3) the allowed eps_cl from the galaxy law bound
P("(3) the galaxy law bound eps_gal <= 1e-3/(2 beta^2) and eps_cl/eps_gal = (rho_gal/rho_cl)^p_s")
rows = []
for ps in (1 / 3, 0.5, 1.0, 2.0):
    ratio = (rho_gal / rho_cl) ** ps
    # at the beta^2 needed (max over h cells), the largest eps_cl allowed
    b2n = max(need.values())
    eps_cl_max = ratio * (1e-3 / (2.0 * b2n))
    boost_max = max(b1.values()) * b2n * eps_cl_max
    rows.append(dict(p_s=ps, ratio=ratio, beta2_needed=b2n, eps_cl_max=eps_cl_max, boost_max=boost_max))
    P(f"    p_s {ps:.3g}: eps_cl/eps_gal {ratio:.3g}; beta^2 needed {b2n:.3f}; eps_cl <= {eps_cl_max:.3g}; "
      f"max OUTER boost {boost_max:.4f} (needed {max(b1.values())*b2n:.4f})")
json.dump(dict(boost_per_unit=b1, Z_at_unit=Z1, Z_mid_at_unit=Z1m, Z0=Z0, needed=need, rows=rows),
          open(os.path.join(HERE, "charge_bound.json"), "w"), indent=1, default=float)
P("written charge_bound.json")
