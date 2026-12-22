#!/usr/bin/env python3
"""GAX1 azimuth (information, written after the results were read; no word): is the outer excess over form B the same in every direction, for Cepheids and for the repaired giants?
  python3 -B gax1_azimuth.py        stored cells only: NCM1's ncm1.json and gax1.json. kappa = 1/2, 5.41, L* FITTED; footings never pooled; adopts nothing."""
import json, math, os
import numpy as np
import gax1_core as C, gax1 as X
A = lambda x: np.array(x, float); G = json.load(open(os.path.join(C.HERE, "gax1.json"))); k = np.array(G["T1b"]["k"], bool); LOG, O = [], {}
def say(s=""): print(s); LOG.append(s)
def cells(f):                                    # both tracers as flat lists: ring radius, azimuth (deg), excess, variance
    n = X.NC[f"cells {f}"]; ic = np.array(n["ceph"]); g = {q: A(G["cells"][q]) for q in ("R", "t", "V", "vV")}; q = ic & (A(n["R"]) >= 12)
    return dict(Cepheids=(A(n["R"])[q], np.degrees(A(n["th"])[q]), A(n["E"])[q], A(n["C"])[q][:, 1]), giants=(g["R"][k], np.degrees(g["t"][k]), (A(G["T1b"]["E"]) + C.fb("canonical", g["R"]) - C.fb(f, g["R"]))[k], g["vV"][k]))
def mean(E, v): w = 1 / (v + 9); m = float(np.average(E, weights=w)); c2 = float(np.sum(w * (E - m) ** 2)); return m, float(math.sqrt(max(1, c2 / max(len(E) - 1, 1)) / w.sum()))
def line(R, t, E, v):                            # one constant per ring + change per radian of azimuth
    r = np.floor(R).astype(int); Y = np.column_stack([(r == x) * 1. for x in np.unique(r)] + [np.radians(t)]); w = 1 / (v + 9); F = Y.T @ (w[:, None] * Y); b = np.linalg.solve(F, Y.T @ (w * E)); c2 = float(np.sum(w * (E - Y @ b) ** 2)); return float(b[-1]), float(math.sqrt(np.linalg.inv(F)[-1, -1] * max(1, c2 / (len(E) - Y.shape[1]))))
say("GAX1 azimuth. Information; no word. Excess over form B beyond 12 kpc, km/s, by direction (20-degree slices, azimuth along rotation); error from the scatter of the cells\n")
S = np.arange(-60, 60, 20)
for f in X.FT:
    c = cells(f); say(f"[{f}]            " + "".join(f"{a + 10:+14d}" for a in S))
    for nm, lo, hi in (("Cepheids", 12, 18), ("Cepheids", 12, 14), ("Cepheids", 14, 18), ("giants", 12, 14), ("giants", 14, 18)):
        R, t, E, v = c[nm]; q = (R >= lo) & (R < hi); row = []
        for a in S: j = q & (t >= a) & (t < a + 20); row.append(mean(E[j], v[j]) if j.sum() > 1 else (float(E[j][0]), math.sqrt(float(v[j][0]) + 9)) if j.sum() == 1 else None)
        z = [x for x in row if x]; w = A([1 / x[1] ** 2 for x in z]); y = A([x[0] for x in z]); c2 = float(np.sum(w * (y - np.average(y, weights=w)) ** 2)); s = line(R[q], t[q], E[q], v[q]); O[f"{f} {nm} {lo}-{hi}"] = dict(slices=row, chi2=c2, dof=len(z) - 1, slope=s); say(f"  {nm:<9}{lo}-{hi} kpc" + "".join(f"{x[0]:+7.1f} +-{x[1]:4.1f}" if x else "             ." for x in row) + f"   even? chi2 {c2:.1f} for {len(z) - 1}; change per radian {s[0]:+.0f} +- {s[1]:.0f}")
D = A(X.SM["d"])[0][3:8][:, C.MID < 20]; Z = A(X.SM["z"])[0][3:8][:, C.MID < 20]; O["near anticentre"] = [float(np.abs(D).max()), float(np.abs(Z).max())]; say(f"\nwithin 20 degrees of the anticentre, 12-17 kpc, distances matter little for the giants: correction at most {np.abs(D).max():.1f} km/s, 10 microarcsec of zero point at most {np.abs(Z).max():.1f} km/s")
json.dump(O, open(os.path.join(C.HERE, "gax1_azimuth.json"), "w"), indent=1); open(os.path.join(C.HERE, "gax1_azimuth.out"), "w").write("\n".join(LOG) + "\n")
