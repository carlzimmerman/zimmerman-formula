#!/usr/bin/env python3
"""RGT1 (criteria RGT1_CRITERIA.md, committed alone before this script): TSS1's own code (tss1.py, exec'd from its file)
with the grid cut to form B-T's one point (n 0.7, T* = 10^(-25.375)), outputs renamed into this lane, and optionally the
carrier's l = 0 key-variation (S') term added to each pair's gamma_avg:
    gamma_carrier = 1 + S (gamma_PQ - 1) + (dC/dr + 3 C / r) / g_N,   C = S'(K) <W_Q(|g|)> / 3,  K = 2 G M / r^3 + T_host.
    nice -n 15 python3 -I -B rgt1_tss1.py sun|bins|g2 [--sp | --sp-flip]
--sp-flip is MUTATE (the S' term's sign flipped). kappa = 1/2 and 5.41 FITTED; n and T* FITTED. Adopts nothing.
"""
import os, sys, math
import numpy as np
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
TSS = os.path.join(REPO, "closure_2026_12_08/TSS1_smooth_tidal_screen/tss1.py")
MODE = sys.argv[1] if len(sys.argv) > 1 else ""; SP = 0 if "--sp" not in sys.argv and "--sp-flip" not in sys.argv else (-1 if "--sp-flip" in sys.argv else 1)
TAG = {0: "", 1: "_sp", -1: "_sp_MUTATE"}[SP]
TPT = 10 ** (-203 / 8); NPT = 0.7
G_SI, MSUN, T_HOST, GPRI = 6.6743e-11, 1.98892e30, 9.078628914060305e-30, 1.9e-10
nu = lambda y: 0.5 + np.sqrt(0.25 + 1 / np.maximum(y, 1e-300))
_YS = np.logspace(-8, 9, 8001); _I = 2 * _YS * (nu(_YS) - 1)
_CUM = np.concatenate([[(4 / 3) * _YS[0] ** 1.5], (4 / 3) * _YS[0] ** 1.5 + np.cumsum(0.5 * (_I[1:] + _I[:-1]) * np.diff(_YS))])
def WQ(g, a0): return a0 ** 2 * np.interp(np.log(g / a0), np.log(_YS), _CUM)           # W_Q(g) = a0^2 Int 2y(nu-1) dy
def dWQ(g, a0): return 2 * g * (nu(g / a0) - 1)
MU, WMU = np.polynomial.legendre.leggauss(48)
def sp_terms(M, r, a0, ge, n, Ts, Th=T_HOST):
    """Extra inward l = 0 acceleration of the S' term, dC/dr + 3C/r (SI), for masses M (kg) at radii r (m)."""
    M = np.asarray(M, float)[:, None]; r = np.asarray(r, float)[:, None]; mu = MU[None, :]
    gs = G_SI * M / r ** 2; gm = np.sqrt(np.maximum(gs ** 2 + ge ** 2 - 2 * gs * ge * mu, 1e-300))
    W = np.sum(WMU * WQ(gm, a0), 1) / 2; dW = np.sum(WMU * dWQ(gm, a0) * (-2 * gs * (gs - ge * mu) / (r * gm)), 1) / 2
    M, r = M[:, 0], r[:, 0]; K = 2 * G_SI * M / r ** 3 + Th; dK = -6 * G_SI * M / r ** 4
    u = (K / Ts) ** n; uK = n * u / K; uKK = n * (n - 1) * u / K ** 2
    S1 = -uK / (1 + u) ** 2; S2 = -uKK / (1 + u) ** 2 + 2 * uK ** 2 / (1 + u) ** 3
    C = S1 * W / 3; dC = (S2 * dK * W + S1 * dW) / 3
    return dC + 3 * C / r
def eta_ge(a0): return a0 * brentq(lambda y: y * float(nu(y)) - GPRI / a0, 1e-9, GPRI / a0)
def RGT1_DG(f, n, T, pop):
    if SP == 0 or not isinstance(n, float) or math.isinf(n): return 0.0
    a0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}[f]; M = pop["Mt"] * MSUN; r = pop["r3d"]
    ge = eta_ge(a0); M = np.broadcast_to(np.asarray(M, float), np.shape(r)); r = np.asarray(r, float); out = np.empty(r.shape)
    for i in range(0, r.size, 20000):                     # chunked: KR's memory line
        out[i:i + 20000] = sp_terms(M[i:i + 20000], r[i:i + 20000], a0, ge, n, T)
    return SP * out / (G_SI * M / r ** 2)
if __name__ == "__main__":
    src = open(TSS).read()
    subs = [("if ADD1: N_GRADED, N_EXT, N_CTRL, TGRID = [0.6, 0.7, 0.8, 0.9], [], [], [10 ** (k / 8) for k in range(-208, -191)]",
             "if ADD1: N_GRADED, N_EXT, N_CTRL, TGRID = [0.7], [], [], [10 ** (-203 / 8)]"),
            ("    return sorted(set(TGRID + [sparc_primary(n, f), T_LINE[f], TSTAR[f]] + list(extra)))", "    return sorted(set(TGRID + list(extra)))"),
            ('dump(os.path.join(HERE, f"tss1_{SFX}.json"), RES); open(os.path.join(HERE, f"tss1_{SFX}.out")',
             'dump(os.path.join(HERE, f"rgt1_tss1_{SFX}{RGT1_TAG}.json"), RES); open(os.path.join(HERE, f"rgt1_tss1_{SFX}{RGT1_TAG}.out")'),
            ('f"tss1_sun{ADD}_ckpt.json"', 'f"rgt1_tss1_sun{ADD}_ckpt.json"'),
            ('f"tss1_{SFX}_ckpt.json"', 'f"rgt1_tss1_{SFX}{RGT1_TAG}_ckpt.json"'),
            ('f"tss1_{MODE}{ADD}_ckpt.json"', 'f"rgt1_tss1_{MODE}{ADD}{RGT1_TAG}_ckpt.json"'),
            ("        return mix(Sfun(TAU0 / T, n), GPQ[f])", "        return mix(Sfun(TAU0 / T, n), GPQ[f]) + RGT1_DG(f, n, T, popF)"),
            ('gam = mix(Sfun(tau, n), SPQ[f].gamma_avg((pop["g_true"] / A0[f]) ** -0.5))',
             'gam = mix(Sfun(tau, n), SPQ[f].gamma_avg((pop["g_true"] / A0[f]) ** -0.5)) + RGT1_DG(f, n, T, pop)')]
    for a, b in subs:
        assert src.count(a) == 1, a; src = src.replace(a, b)
    n_sun = src.count('f"tss1_sun{ADD}.json"'); src = src.replace('f"tss1_sun{ADD}.json"', 'f"rgt1_tss1_sun{ADD}.json"')
    print(f"RGT1: tss1.py exec'd with {len(subs)} substitutions + {n_sun} sun-file reads renamed; point n {NPT} T* {TPT!r}; S' term {SP}")
    sys.argv = ["tss1.py", MODE, "--add1"]
    g = dict(__file__=os.path.join(HERE, "tss1.py"), __name__="__main__", RGT1_DG=RGT1_DG, RGT1_TAG=TAG)
    exec(compile(src, "tss1.py (RGT1 cut)", "exec"), g)
