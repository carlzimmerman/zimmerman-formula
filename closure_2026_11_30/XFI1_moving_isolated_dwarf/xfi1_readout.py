#!/usr/bin/env python3
"""XFI1 readout (shared by xfi1_grade.py): sphere-averaged inward radial acceleration of a test body at the readout radii,
snapped to the nearest coarse radial face, g_dyn = g_N + <a_dq, inward>, against the law g(g_N). kappa = 1/2 and 5.41 FITTED."""
import os, sys, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_08", "XF1_moving_host_field"))
import xf1_field as XF  # noqa: E402
from scipy.special import eval_legendre


def cell_legendre(te_, lmax=XF.LMAX):
    cm, cp = np.cos(te_[:-1]), np.cos(te_[1:]); W = np.zeros((lmax + 1, len(cm))); W[0] = 1.0
    for l in range(1, lmax + 1):
        W[l] = ((eval_legendre(l + 1, cm) - eval_legendre(l - 1, cm)) - (eval_legendre(l + 1, cp) - eval_legendre(l - 1, cp))) / ((2 * l + 1) * (cm - cp))
    return W


def snap_radius(r, rin=0.05, dln=0.05):
    k = round(np.log(r / rin) / dln); return rin * np.exp(dln * k)


def readout(snap, r_list):
    z = np.load(snap); par = json.loads(str(z["par"])); re, te = z["re"], z["te"]
    grid = XF.Grid(re, te); mp = XF.Multipole(grid); PL = cell_legendre(te)
    dq = (z["q"] - 1.0) + z["s"]; kq = float(z["kq"]); a0c = float(z["a0c"]); gpar = float(z["gpar"]); core = float(z["core"])
    mom = mp.moments(dq * grid.dV, Pl=PL)
    out = []
    for r0 in r_list:
        r = snap_radius(r0)
        ar, at = mp.accel(mom, grid.rc, np.array([r]), grid.tc, extra_point=core)
        ar = ar[0] * kq / (4 * np.pi)
        gN = gpar / (r + 1.0) ** 2; g = 0.5 * (gN + np.sqrt(gN * gN + 4 * gN * a0c))
        w = grid.w_sphere; up = np.cos(grid.tc) > 0.5; dn = np.cos(grid.tc) < -0.5; sd = ~(up | dn)
        gin = gN - ar                                                     # inward
        gd = float(np.sum(gin * w))
        hemi = {k_: float(np.sum((gin * w)[m_]) / np.sum(w[m_])) for k_, m_ in (("up", up), ("side", sd), ("down", dn))}
        out.append(dict(r_code=float(r), r_req=float(r0), gN=float(gN), g_law=float(g), g_dyn=gd, D=float(np.log10(gd / g)) if gd > 0 else None,
                        R=float((gd - gN) / (g - gN)), D_hemi={k_: (float(np.log10(v_ / g)) if v_ > 0 else None) for k_, v_ in hemi.items()}))
    return par, float(z["t"]), out
