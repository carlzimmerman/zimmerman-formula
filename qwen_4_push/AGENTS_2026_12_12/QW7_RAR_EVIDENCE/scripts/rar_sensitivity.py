#!/usr/bin/env python3
"""QW7_RAR_EVIDENCE sensitivity: the a0* location under four U_d conventions.

Post-freeze addition (DEPARTURES D3): the frozen statistic is the algebraic law; this
script reports how a0* and S move when the U_d convention moves. Data and law as frozen.
Run: python3 -B scripts/rar_sensitivity.py -> rar_sensitivity.out.
"""
import math
import os
import sys

sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "sparc_data")
KMS2 = 1e6 / 3.0856775814913673e19
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
UG = 0.70


def law(gb, a0):
    return 0.5 * gb + np.sqrt(0.25 * gb * gb + a0 * np.maximum(gb, 0.0))


def load():
    gals = []
    for f in sorted(f for f in os.listdir(DATA) if f.endswith("_rotmod.dat")):
        d = np.loadtxt(os.path.join(DATA, f), comments="#")
        r, V, eV, Vg, Vd, Vb = (d[:, i] for i in range(6))
        m = (r > 0) & (V > 0) & (eV > 0) & (Vg ** 2 + Vd ** 2 + Vb ** 2 > 0)
        if m.sum() < 3:
            continue
        rr = r[m]
        gals.append((KMS2 * V[m] ** 2 / rr, KMS2 * Vg[m] ** 2 / rr,
                     KMS2 * Vd[m] ** 2 / rr, KMS2 * Vb[m] ** 2 / rr))
    return gals


GALS = load()
GRID = np.linspace(0.40e-10, 2.50e-10, 121)


def S(a0, U=None, ugrid=None, cut=None):
    num = ntot = 0.0
    for gv, gas, disk, bul in GALS:
        gb0 = gas + (U if U is not None else 0.5) * disk + UG * bul
        m = np.ones(len(gv), bool) if cut is None else cut(gb0)
        gv2, gas2, disk2, bul2 = gv[m], gas[m], disk[m], bul[m]
        if len(gv2) == 0:
            continue
        if U is not None:
            rms = math.sqrt(np.mean((np.log10(gv2) - np.log10(law(gas2 + U * disk2 + UG * bul2, a0))) ** 2))
        else:
            G = gas2[None, :] + ugrid[:, None] * disk2[None, :] + UG * bul2[None, :]
            R = np.log10(gv2)[None, :] - np.log10(law(G, a0))
            rms = float(np.min(np.sqrt(np.mean(R * R, axis=1))))
        num += len(gv2) * rms * rms
        ntot += len(gv2)
    return math.sqrt(num / ntot)


def main():
    out = []
    arms = [("U=0.50 fixed", 0.50, None, None),
            ("U free [0.20,1.20]", None, np.arange(0.20, 1.2001, 0.02), None),
            ("U free [0.20,0.80]", None, np.arange(0.20, 0.8001, 0.02), None),
            ("U free, rows g_bar < 1e-10", None, np.arange(0.20, 1.2001, 0.02), lambda gb: gb < 1.0e-10)]
    for tag, U, ug, cut in arms:
        ss = np.array([S(a, U=U, ugrid=ug, cut=cut) for a in GRID])
        i = int(np.argmin(ss))
        sc, sa = S(A0["canonical"], U=U, ugrid=ug, cut=cut), S(A0["alt"], U=U, ugrid=ug, cut=cut)
        line = (f"{tag}: a0* = {GRID[i]:.4e}  Smin = {ss[i]:.6f}  "
                f"S(can) = {sc:.6f}  S(alt) = {sa:.6f}  can-alt = {sc - sa:+.6f}")
        out.append(line)
        print(line, flush=True)
    with open(os.path.join(LANE, "rar_sensitivity.out"), "w") as fh:
        fh.write("\n".join(out) + "\n")
        fh.write("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;\n"
                 "adopts nothing; changes no gate word.\n")


if __name__ == "__main__":
    main()
