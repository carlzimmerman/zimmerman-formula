#!/usr/bin/env python3
"""NWT33 information: what the best curve does to systems outside the six rows (G13a's light and middle thirds, X-ray ellipticals, X-COP by radius).   python3 -B nwt33_extra.py -> nwt33_extra.out     Footings never pooled."""
import json, math, os, numpy as np
import nwt33_lib as L, nwt33_emu as E
R = json.load(open(os.path.join(L.HERE, "nwt33_curve.json"))); SH = E.Shear(); O = []
for f in L.FEET:
    fam, p, a, lx, n = R[f"{f}|law|v"]["b"]["0"]["rec"]; k = L.curve(fam, "v", a, math.exp(lx), n, p); s = lambda M: k(np.asarray(M), 1.0, "cluster_shear")
    O.append(f"[{f}] G13a Z, light third {', '.join(f'{z:+.2f}' for z in SH.Z(f, s, p, True, 0))}; middle {', '.join(f'{z:+.2f}' for z in SH.Z(f, s, p, True, 1))}; heavy (the row) {', '.join(f'{z:+.2f}' for z in SH.Z(f, s, p, True, 2))}; middle with the law alone {', '.join(f'{z:+.2f}' for z in SH.Z(f, 0.0, 1.0, True, 1))}; light {', '.join(f'{z:+.2f}' for z in SH.Z(f, 0.0, 1.0, True, 0))}")
    for m in (2, 4, 8):
        e_ = []; l_ = []
        for e in L.T27.EL: r = m * e["Re"]; M = float(L.lump_gal(e["Mbar"](1e9))); b = float(L.base(e["Mbar"](r), r, f, True)); e_.append(math.log10(e["Mtot"](r) / (b + float(L.ev(k, M, r, "elliptical") * L.lump(M, r))))); l_.append(math.log10(e["Mtot"](r) / b))
        O.append(f"[{f}] ellipticals at {m} R_e: observed over model, median {np.median(e_):+.3f} dex (law alone {np.median(l_):+.3f}), galaxy to galaxy {np.std(e_, ddof=1):.3f}")
    y = L.xcop(k, f); q = [q["r_kpc"] / L.XS[q["name"]]["R5"] for q in L.XC]; O.append(f"[{f}] X-COP observed over model by radius: " + "; ".join(f"{x} R500 {np.mean([v for v, z in zip(y, q) if abs(z - x) < .03]):+.3f}" for x in (.1, .2, .3, .5, .7)))
print("\n".join(O)); open(os.path.join(L.HERE, "nwt33_extra.out"), "w").write("\n".join(O) + "\n")
