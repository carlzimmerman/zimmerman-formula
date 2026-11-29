#!/usr/bin/env python3
"""NED2 independent re-derivation of one audit-pass formula (POST HOC; AMENDMENT_A2.md): the key
X = db^2 / rb = delta_b rho_DE / mean baryon density, STEP form, at one threshold inside both footings' windows.
Written without importing ned2_core: its own FLD1 reader, its own halo model with root finding (no radial grid).
kappa = 1/2 FITTED; not theory closed. Adopts nothing.
Usage (from this folder): python3 ned2_check.py -> check.out"""
import json, math, sys
from pathlib import Path
import numpy as np
from scipy.optimize import brentq

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "a0kit")); import a0kit
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); OUT.append(s)

LOG_XC = 2.7
G, C, MSUN, MPC = a0kit.G, a0kit.C, a0kit.MSUN, a0kit.MPC
PCM = MPC / 1e6
h, omb, omc = 0.6736, 0.02237, 0.1200                      # CFG556, the reference layout's cosmology
Om = (omb + omc) / h ** 2; FB = omb / (omb + omc)
RHOM = Om * 2.77536627e11                                   # (Msun/h)/(Mpc/h)^3
RHOB0 = omb * 2.77536627e11 / 1e18 * MSUN / PCM ** 3        # kg/m^3 today
E1 = {"canonical": 0.722, "alt": 0.725}; E4 = {"canonical": 1.004, "alt": 1.050}
SPARC = [2.199575533957976e-4, 6.848609082207164e-4, 2.6484694225574483e-3]
MS = [6.5, 7, 8, 9, 9.4, 10, 10.45, 10.7, 10.9, 11.2, 11.5, 12]
m = lambda x: math.log1p(x) - x / (1 + x)
P(f"NED2 independent check of db^2 / rb, STEP, log10 X_c = {LOG_XC}. kappa = 1/2 FITTED; not theory closed.")
allok = True
for foot in ("canonical", "alt"):
    a0 = a0kit.footings()[foot]
    rhoDE = 4 * a0 ** 2 / (G * C ** 2)
    ser = {M: np.array(json.load(open(REPO / "fable52_push/FLD1_fold_reach/runs" / f"hubble_{foot}_M{M:g}_zi10_N2400.json"))["series"]) for M in MS}
    def rfold(z, lM):
        v = []
        for M in MS:
            S = ser[M]; o = np.argsort(S[:, 1]); v.append(np.interp(z, S[o, 1], S[o, 2]))
        return 10 ** np.interp(lM, MS, np.log10(v))
    pd1 = json.load(open(REPO / "closure_2026_11_09/PD1_phantom_is_dust/pd1.json"))
    xsh = {k: float(np.median([r["share_over_Mb"] for r in pd1[foot]["share_tables"][k]])) for k in ("z0.0", "z1.0")}
    def halo(lMh, z):
        M = 10 ** lMh
        c = 10.14 * (M / 2e12) ** -0.081 * (1 + z) ** -1.01
        r200 = (3 * M / (4 * math.pi * 200 * RHOM)) ** (1 / 3)
        omz = Om * (1 + z) ** 3 / (Om * (1 + z) ** 3 + 1 - Om)
        dta = 5.55 + 6.26 * (1 - omz) / (1 - Om)
        xta = brentq(lambda x: m(c * x) / m(c) / x ** 3 - dta / 200, 1, 80, xtol=1e-13)
        return M, c, r200, xta, M * m(c * xta) / m(c)
    def f_set(z, lMb, dth):
        X = xsh["z0.0"] if z < 1 else xsh["z1.0"]
        lMh = brentq(lambda l: math.log10((1 - FB) * halo(l, z)[4] / X / h) - lMb, 8, 15.5, xtol=1e-12)
        M, c, r200, xta, Mta = halo(lMh, z)
        rs = r200 / c; Mbh = 10 ** lMb * h
        dlt = lambda r: (FB * Mta - Mbh) / Mta * M / m(c) / (4 * math.pi * rs ** 3) / ((r / rs) * (1 + r / rs) ** 2) / (FB * RHOM)
        rta = xta * r200
        if dlt(rta) >= dth: r = rta
        elif dlt(1e-4 * rs) < dth: r = 0.0
        else: r = math.exp(brentq(lambda u: math.log(dlt(math.exp(u)) / dth), math.log(1e-4 * rs), math.log(rta), xtol=1e-12))
        return r * 1e3 / (h * (1 + z)) / rfold(z, lMb), dlt
    dth = lambda z: 10 ** LOG_XC * RHOB0 * (1 + z) ** 3 / rhoDE        # soft where delta_b >= this
    fk = [f_set(0.3, lM, dth(0.3))[0] for lM in (10.75, 10.9, 11.0)]
    ff = [f_set(z, 10.0, dth(z))[0] for z in (2.2, 2.5, 2.8)]
    frc = f_set(2.29, 10.45, dth(2.29))[0]
    # W1g in the reference layout's own baryons: soft from 30 kpc to E4 R_fold (delta_b falls outward, so the edge decides)
    edge_ok = all(f_set(0.3, lM, 1.0)[1](E4[foot] * rfold(0.3, lM) * 1e-3 * h * 1.3) >= dth(0.3) for lM in (10.75, 11.0))
    frw_soft_a = (10 ** LOG_XC * RHOB0 / rhoDE) ** (1 / 3)              # scale factor at which the mean background goes soft
    sparc_ok = all(r_ / (RHOB0 / (MSUN / PCM ** 3)) >= dth(0.0) for r_ in SPARC)
    ok = min(fk) >= E4[foot] and max(ff) <= E1[foot] and frc >= 0.391 and edge_ok and frw_soft_a > 1 and sparc_ok
    allok &= ok
    P(f"{foot}: rho_DE / mean baryon density today {rhoDE / RHOB0:.3f}; delta_b threshold {dth(0.3):.1f} at z 0.3, {dth(2.29):.0f} at z 2.29, "
      f"{dth(2.5):.0f} at z 2.5")
    P(f"   f = R_set / R_fold: KiDS z 0.3 (10.75, 10.9, 11.0) {[round(v, 3) for v in fk]} (need >= {E4[foot]}); forest z 2.2, 2.5, 2.8 "
      f"{[round(v, 3) for v in ff]} (need <= {E1[foot]}); RC100 z 2.29 {frc:.3f} (need >= 0.391)")
    P(f"   soft at the KiDS region's edge in the layout's own baryons: {edge_ok}; mean background goes soft at a = {frw_soft_a:.2f} "
      f"(stiff until then); soft at SPARC's three densities: {sparc_ok} -> {'PASS' if ok else 'FAIL'}")
P(f"independent check {'AGREES with the engine (passes on both footings)' if allok else 'DISAGREES with the engine'}")
open(HERE / "check.out", "w").write("\n".join(OUT) + "\n")
