#!/usr/bin/env python3
"""NWT33 information: how steep must the curve be? The three cluster-scale rows only (X-COP, groups at R2500, G13a), family G (b at small lumps, 1 at large), law on: dense scan of b, x0, puff for each steepness n.
Prints, per footing, variable and hydrostatic bias, the least of the largest excess (0 = all three met) and how wide the met region is.   nice -n 10 python3 -B nwt33_steep.py -> nwt33_steep.out     Information only; footings never pooled."""
import math, os, numpy as np
import nwt33_emu as E, nwt33_lib as L
OUT = []; NN = 0
def P(s): print(s, flush=True); OUT.append(s)
SH = E.Shear(); P("NWT33: least largest excess over X-COP, groups (R2500), G13a in units of each line; 0 = all three met. n of escape speed (in mass n/3). Law on baryons; footings never pooled")
for f in L.FEET:
    for bias in (0.0, .1, .2):
        F = E.Fast(f, True, SH, bias)
        for var in ("v", "M"):
            lx = lambda M, k: np.log(L.vesc(M, k)) if var == "v" else np.log(M); xX, xG = lx(F.XM, "cluster"), lx(F.GMs, "group"); hz = []
            for h in E.HH: B = SH.B[f, h]; i = B["T"] == 2; hz.append((lx(10 ** B["lM"][i], "cluster_shear"), B["v"][True][i], {p: (a[i], c[i]) for p, (a, c) in B["a"].items()}, B["vC"][i].sum(), B["key"][2]))
            row = []
            for n in (1, 1.5, 2, 3, 4, 6, 8, 16, 32, 100):
                m = n if var == "v" else n / 3; best = (9e9,); met = 0; tot = 0
                for p in (1.0, 1.25, 1.5, 2.0):
                    for b in np.linspace(0, .6, 25):
                        for x0 in np.linspace(math.log(2000), math.log(9000), 46) if var == "v" else np.linspace(math.log(10 ** 14.0), math.log(10 ** 16.0), 46):
                            s = lambda x: b + (1 - b) / (1 + np.exp(np.clip(m * (x0 - x), -80, 80))); y = abs(np.log10(F.xo / (F.xb + s(xX) * F.xl[p])).mean()) / .05 - 1; z = max(abs((k["meas"] - (v0 + a[p][0] * s(x) + a[p][1] * s(x) ** 2).sum() / vC) / k["s"]) for x, v0, a, vC, k in hz) / 2 - 1; tot += 1; e = max(y, z, 0)
                            if e >= best[0] and e > 0: continue
                            gm, ge, go = F.groups(s(xG), p, True); e = max(e, 0 if go else max(1e-3, (abs(gm) - max(.1, 2 * ge)) / .1)); met += e == 0
                            if e < best[0]: best = (e, b, x0, p)
                NN += tot; row.append(f"n {n:g}: {best[0]:.2f}" + (f" ({met} of {tot} met; b {best[1]:.2f}, puff {best[3]:g})" if best[0] == 0 else ""))
            P(f"[{f}] bias {bias:.0%}, {'escape speed' if var == 'v' else 'lump mass   '}: " + "; ".join(row))
P(f"settings: {NN}"); open(os.path.join(L.HERE, "nwt33_steep.out"), "w").write("\n".join(OUT) + "\n")
