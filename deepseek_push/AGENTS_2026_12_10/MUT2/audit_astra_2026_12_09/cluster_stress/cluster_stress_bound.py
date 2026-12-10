import json
import math
from pathlib import Path
import sys
import numpy as np

repo = Path(sys.argv.pop())
source = repo / 'deepseek_push/AGENTS_2026_12_10/MUT2'
sys.path.insert(0, str(source))
import mut2_core as M
C = M.CH

m13 = C._load13()
beta2 = json.loads((source / 'member_chameleon_best.json').read_text())['charge']['beta']**2
c2 = 299792458.0**2
for hk in m13.HK:
    cell = m13.GLOB[hk]
    r = m13.RM
    M = np.asarray(cell['MB3'])
    assert np.all(M[:, 0] == 0) and np.all(np.diff(M, axis=1) >= 0)
    # Each mass shell is conservatively moved to its inner grid edge to bound |Phi_N(0)|/c^2.
    depth = m13.G / c2 * np.sum(np.diff(M, axis=1) / r[:-1], axis=1)
    # E_chi <= beta^2 M_tot depth for linear Yukawa and <= 2 beta^2 M_tot depth
    # for convex, monotone perturbations with the same uniform-background source.
    stress_mass = (4.0 / 3.0) * beta2 * M[:, -1] * depth
    # Candidate MW scalar couples to baryons in the graded call. Keep true baryon masses
    # and baseline fixed, mirroring the claimed independently added fifth-force ESD.
    result = dict(depth_max=float(depth.max()), mass_max_Msun=float((M[:, -1] / m13.MSUN).max()), bands={})
    for band, jj, name in [('outer', [6, 7], 'G-OUT-M3'), ('mid', [3, 4, 5], 'G-MID-T3')]:
        # Projected scalar null stress is positive; even after offsetting, ESD <= M_null/(pi R^2).
        # Use the lowest edges (below each center and its interpolation neighbor) for extra margin.
        edges = m13.NS['EDGES'][jj] * m13.MPC
        dsig_max = stress_mass[:, None] / (np.pi * edges[None, :]**2 * m13.KG_PC2)
        numerator = float((cell['Wm'][:, jj] * dsig_max).sum())
        baseline = float((cell['Wm'][:, jj] * cell['S1'][:, jj]).sum())
        ratio = numerator / baseline
        zn4 = m13.ZN4[hk][name]
        need = (zn4['meas'] - 2 * zn4['s']) / zn4['pred'] - 1
        result['bands'][band] = dict(max_relative=ratio, min_required_relative=need,
                                    Z_min=(zn4['meas'] - (1 + ratio)*zn4['pred']) / zn4['s'])
    print(hk, json.dumps(result), flush=True)
