#!/usr/bin/env python3
"""KMP1, information: what clusters read on the same gauge at R500, from INV1's masses (nothing new is measured).
Law g^2 / (a0 + g) = g_N; the reading is the kappa that would give the seen pull from the seen matter alone. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import json, os, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); d = json.load(open(os.path.join(H, "..", "..", "closure_2026_12_07", "INV1_residual_source_tomography", "inv1.json"))); L = []
for ft, a0 in (("canonical", 9.36e-11), ("alt", 1.13e-10)):
    k = []
    for q in d["foot"][ft]["systems"]:
        if q["cls"] != "X": continue
        r = q["shells"][-1]["r2"] * 3.0857e19; law = q["dM_ap"] / q["dM_over_Mlaw"]; g = lambda M: 6.6743e-11 * M * 1.98841e30 / r ** 2
        gl, go = g(law), g(law + q["dM_ap"]); k.append(.5 * (go ** 2 / (gl ** 2 / (a0 + gl)) - go) / a0)
    L.append(f"[{ft}] {len(k)} X-COP clusters at R500: kappa read as {np.median(k):.2f} (from {min(k):.2f} to {max(k):.2f}); by R1 dark energy {np.median(k) ** 2 * 4:.0f} times denser there, by R2 unseen mass {np.median([q['K'] for q in d['foot'][ft]['systems'] if q['cls'] == 'X']):.1f} times the gas")
ra = np.array([[s["ratio_gas"] for s in (q["shells"][0], q["shells"][-1])] for q in d["foot"]["canonical"]["systems"] if q["cls"] == "X"]); L.append(f"[canonical] unseen over gas, shell by shell: innermost {np.median(ra[:, 0]):.1f}, outermost {np.median(ra[:, 1]):.1f}")
open(os.path.join(H, "kmp1_clusters.out"), "w").write("\n".join(L) + "\n"); print("\n".join(L))
