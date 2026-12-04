#!/usr/bin/env python3
"""KLP2 gate 2: AQUAL Q2 by ARA2's solver (closure_2026_12_03/ARA2_bare_law_relativistic_action/q2_aqual_new.py @ 354225bc75,
imported read-only, code unchanged) on a grid whose inner boundary is moved inward to 1e-4 r_M (FROZEN_CRITERIA section 2.2):
rin 1e-4, rout 1000, ns 420, nt 96, lmax 24, quadrupole fit window 1.2e-4 to 5e-4 r_M. The record's grid (rin 0.01, ns 300,
fit 0.012-0.05) is also available for calibration.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import os
import sys
import time

import numpy as np

import klp2_common as K

sys.path.insert(0, os.path.join(K.REPO, "closure_2026_12_03", "ARA2_bare_law_relativistic_action"))
import q2_aqual_new as A2  # noqa: E402
sys.path.pop(0)

GRIDS = {"moved": dict(rin=1e-4, rout=1000.0, ns=420, nt=96, lmax=24, rfit=(1.2e-4, 5e-4), ymin_newton=4e6),
         "record": dict(rin=0.01, rout=1000.0, ns=300, nt=96, lmax=24, rfit=(0.012, 0.05), ymin_newton=1e4)}
GEXT = 1.778e-10


def admissible(nm1, ymin):
    yy = np.logspace(np.log10(ymin), 16, 4001)
    return bool(np.all(np.abs(nm1(yy)) == 0.0)) or float(np.max(np.abs(nm1(yy)))) < 1e-300


def q2_over_park(mufun, foot, grid="moved"):
    g = GRIDS[grid]
    a0 = A2.A0[foot]
    Gd = A2.Grid(rin=g["rin"], rout=g["rout"], ns=g["ns"], nt=g["nt"], lmax=g["lmax"])
    t0 = time.time()
    u, it, du, mu_e, L_e = A2.solve(Gd, mufun, GEXT / a0)
    qzz, sp = A2.quadrupole(Gd, u, g["rfit"])
    return dict(ratio=float(A2.q2_si(abs(qzz), a0) / A2.PARK_2S), qzz=float(qzz), iters=int(it), change=float(du), spread=float(sp),
                seconds=time.time() - t0, grid=grid)


def q2_table_kernel(v, foot, grid="moved"):
    """tabulated kernel (nu - 1 at KLP1's nodes): admissibility check, then the AQUAL solve with mu from the dense table."""
    nm1 = K.nm1_table(v)
    ok = admissible(nm1, GRIDS[grid]["ymin_newton"])
    if not ok:
        yy = np.logspace(np.log10(GRIDS[grid]["ymin_newton"]), 16, 4001)
        return dict(ratio=None, status="NOT RUN (inner region not Newtonian)", max_nm1_inside=float(np.max(np.abs(nm1(yy)))))
    T = K.AqualTable(nm1)
    r = q2_over_park(T.mu, foot, grid)
    r["status"] = "RUN"
    return r
