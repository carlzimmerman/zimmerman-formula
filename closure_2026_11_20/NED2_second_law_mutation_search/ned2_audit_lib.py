#!/usr/bin/env python3
"""NED2 audit helpers (AMENDMENT_A2.md, post hoc): key parser and the extra probes.
kappa = 1/2 FITTED; not theory closed. Adopts nothing."""
import math
from fractions import Fraction

import numpy as np

import ned2_core as nc
from ned2_core import MSUN, KPC, MSPC3


def parse(ks):
    return {t.split("^")[0]: float(Fraction(t.split("^")[1])) for t in ks.split()}


SPARC_RHO = [2.199575533957976e-4, 6.848609082207164e-4, 2.6484694225574483e-3]     # SLR2b regime table (computed, N 175)
SATURN_RHO = 1.6248153618906944e-3                                                   # SLR2b regime table (FROM MEMORY)


def probes(env):
    """SPARC probes: three masses x three measured mean densities, z 0; and the Solar System probe with a density."""
    d = {p: [] for p in nc.PRIMS}
    for Mb in (1e9, 1e10, 1e11):
        for rho in SPARC_RHO:
            r_kpc = (3 * Mb / (4 * math.pi * rho)) ** (1 / 3) / 1e3
            st = env._state_at(Mb * MSUN, np.array([r_kpc * KPC]), 0.0)
            for p in nc.STATE:
                d[p].append(float(st[p][0]))
            d["rb"].append(rho * MSPC3 / env.rhoDE)
            d["db"].append(rho / nc._RHOB05)
            d["ts"].append(env.t_full * nc.GYR * env.HDE)
            d["No"].append((env.rta(0.0, math.log10(Mb)) / r_kpc) ** 1.5 - 1.0)
    sp = nc._L({p: np.array(v) for p, v in d.items()})
    ss = {p: v.copy() for p, v in env.blk["ss"]["L"].items()}
    ss["rb"] = np.log10(np.array([SATURN_RHO * MSPC3 / env.rhoDE]))
    ss["db"] = np.log10(np.array([SATURN_RHO / nc._RHOB05]))
    zg = np.linspace(0.0, 3.0, 301)
    return sp, ss, (env.frw(zg)["L"], zg)


