#!/usr/bin/env python3
"""QW7_RAR_EVIDENCE arm B: the record's own SPARC convention (QX8/P4/EM1), replicated.

Post-freeze arm (DEPARTURES D5), written after D1 exposed the convention split.
Convention: one U_d per galaxy on {0.30..1.20 step 0.01}; U_b = 1.4 U_d (the SPARC mass
model); mask GB > 0, GO > 0, Vobs > 0; weights W = 1/(eV/Vobs)^2; pooled weighted rms
sqrt(sum W r^2 / sum W). Law as frozen. Run: python3 -B scripts/rar_qx8_convention.py
-> rar_qx8_convention.out (+ JSON). No network. Footings never pooled.
"""
import json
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
UPS = np.round(np.arange(0.30, 1.2001, 0.01), 2)
GRID = np.linspace(0.40e-10, 2.50e-10, 121)


def law(gb, a0):
    return 0.5 * gb + np.sqrt(0.25 * gb * gb + a0 * np.maximum(gb, 0.0))


def load():
    gals = []
    for f in sorted(x for x in os.listdir(DATA) if x.endswith("_rotmod.dat")):
        d = np.loadtxt(os.path.join(DATA, f), comments="#")
        r, V, eV, Vg, Vd, Vb = (d[:, i] for i in range(6))
        if len(r) < 3:
            continue
        r = r[r > 0]
        m = np.ones(len(r), bool)
        go = KMS2 * V[m] ** 2 / r
        gas = KMS2 * np.sign(Vg[m]) * Vg[m] ** 2 / r
        disk = KMS2 * Vd[m] ** 2 / r
        bul = KMS2 * Vb[m] ** 2 / r
        w = (np.clip(V[m], 1, None) / np.clip(eV[m], 1, None)) ** 2
        gals.append((go, gas, disk, bul, w))
    return gals


def stats(gals, a0, weighted=True):
    num = den = 0.0
    for go, gas, disk, bul, w in gals:
        gb = gas[None, :] + UPS[:, None] * (disk[None, :] + 1.4 * bul[None, :])
        ok = (gb > 0) & (go > 0)[None, :]
        R = np.where(ok, np.log10(go)[None, :] - np.log10(law(gb, a0)), 0.0)
        W = np.where(ok, w[None, :], 0.0)
        if weighted:
            r2 = (W * R * R).sum(1) / np.maximum(W.sum(1), 1e-300)
            j = int(np.argmin(r2))
            num += W[j].sum() * r2[j]
            den += W[j].sum()
        else:
            r2 = (R * R).sum(1) / np.maximum(ok.sum(1), 1)
            j = int(np.argmin(r2))
            num += (R[j] ** 2 * ok[j]).sum()
            den += ok[j].sum()
    return math.sqrt(num / den)


def main():
    gals = load()
    out = {"galaxies": len(gals), "arms": {}}
    lines = []
    for tag, wf in (("weighted", True), ("unweighted", False)):
        ss = [stats(gals, a, wf) for a in GRID]
        i = int(np.argmin(ss))
        sc, sa = stats(gals, A0["canonical"], wf), stats(gals, A0["alt"], wf)
        out["arms"][tag] = dict(a0star=float(GRID[i]), Smin=float(ss[i]), S_can=float(sc), S_alt=float(sa))
        line = (f"{tag}: a0* = {GRID[i]:.4e}  Smin = {ss[i]:.6f}  S(can) = {sc:.6f}  "
                f"S(alt) = {sa:.6f}  can-alt = {sc - sa:+.6f}")
        lines.append(line)
        print(line, flush=True)
    with open(os.path.join(LANE, "rar_qx8_convention.out"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
        fh.write("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;\n"
                 "adopts nothing; changes no gate word.\n")
    with open(os.path.join(LANE, "rar_qx8_convention.json"), "w") as fh:
        json.dump(out, fh, indent=1)
        fh.write("\n")


if __name__ == "__main__":
    main()
