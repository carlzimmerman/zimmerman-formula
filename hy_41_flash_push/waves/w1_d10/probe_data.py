#!/usr/bin/env python3
"""w1/d10 probe: read EVP1's own data for the three gas-rich dwarfs.

Prints, for each of the three dwarfs, the catalogue numbers at the last measured
point and the supply X each one needs to sit on its measured speed.
Nothing here is a graded number; it only reads the record.
"""
import os, sys, math, json
import numpy as np

EVP1 = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..",
                                    "closure_2026_12_28", "EVP1_every_part_at_once"))
sys.path.insert(0, EVP1)
import evp1_lib as E

GK = E.GK
CV = E.CV
for foot in ("canonical", "alt"):
    a0 = E.AK[foot]
    print("=" * 78)
    print("footing", foot, "a0 =", a0, "(km/s)^2/kpc")
    K5 = E.K5
    print("K5 index (M/L=0.5):", K5, "UPS[K5] =", E.UPS[K5])
    for name in ("NGC3741", "DDO154"):
        j = list(E.NB).index(name)
        g = E.L.GALS[j]
        print("\n--", name)
        print("  R (kpc)      :", np.round(np.asarray(g["R"], float), 3))
        print("  Vobs (km/s)  :", np.round(np.asarray(g["Vobs"], float), 3))
        print("  eV           :", np.round(np.asarray(g["eV"], float), 3))
        i = E.LB[j]
        print("  catalog row i:", i, "last measured R:", E.S_["R"][i], "GO:", E.S_["GO"][i])
        gbk = E.GBK[i, K5]
        gask = E.GAS[i, 0]
        gstk = E.GST[i, K5]
        mb = E.S_["Mb"][i, K5]
        ssh = E.SSH[i, K5]
        print("  gbar tot   (km/s)^2/kpc :", gbk)
        print("  g_stars    (km/s)^2/kpc :", gstk)
        print("  g_gas      (km/s)^2/kpc :", gask)
        print("  Mb (baryon) Msun        :", mb)
        print("  s = stars/(stars+gas)   :", ssh)
        print("  C = gbar/a0             :", gbk / a0)
        print("  Sigma = Mb/(pi R^2)     :", mb / (math.pi * E.S_["R"][i] ** 2))
        print("  V_last^2/(R*a0)         :", (E.S_["GO"][i] * 0 + g["Vobs"][-1] ** 2 / E.S_["R"][i]) / a0)
        print("  law boost avail 1+sqrt(a0/gbar):", 1 + math.sqrt(a0 / gbk))
        print("  needed  g_obs/g_bar     :", (g["Vobs"][-1] ** 2 / E.S_["R"][i]) / gbk)
    A = E.AGC
    print("\n-- AGC114905")
    print(" ", A, " a0 =", a0)
    V = (E.GK * A["M"] * a0) ** 0.25 * 10 ** (E.D4[foot][0] / 2.0)
    print("  law speed used by evp1_lib, shifted by part 4's own offset:", V)
    gn = GK * A["M"] / A["r"] ** 2
    print("  gbar (km/s)^2/kpc:", gn, " C = gbar/a0:", gn / a0)
    print("  Sigma:", A["M"] / (math.pi * A["r"] ** 2))
    print("  law boost 1+sqrt(a0/gbar):", 1 + math.sqrt(a0 / gn))
