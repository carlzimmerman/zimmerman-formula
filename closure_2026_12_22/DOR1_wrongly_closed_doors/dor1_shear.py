#!/usr/bin/env python3
"""DOR1 recomputation 2: NWT33's near miss "one smooth step with a low floor (0.16 or less of the lump in galaxies) cannot meet X-COP, the groups and gate G13a together", with the KiDS cluster shear on the team's own calibration.
LSC1 section 1: the record's KiDS cluster signal is 5 to 8 per cent too low (median 5.6). One input is changed: G13a's measured value and its error, times 1.056 (range 1.05 and 1.08). Everything else is NWT33's: its scan (nwt33_add_low.py), its fast rows
(nwt33_emu.py), its caches, read-only. Known answer: with factor 1 the stored least excesses 0.12 0.09 0.16 0.10 0.13 0.11 0.00 (canonical) and 0.24 0.24 0.20 0.20 0.20 0.09 0.00 (alt), and G13a -1.75, -1.87 / -1.61, -1.72 for the best curve.
    nice -n 10 python3 -B dor1_shear.py -> dor1_shear.out / .json      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); W33 = os.path.abspath(os.path.join(HERE, "..", "..", "closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT33_wanted_share")); sys.path.insert(0, W33)
import numpy as np, nwt33_emu as E, nwt33_lib as L
O = []; P = lambda s: (print(s, flush=True), O.append(s)); SH = E.Shear(); J = json.load(open(os.path.join(W33, "nwt33_curve.json"))); BS = (0.0, 0.03, 0.05, 0.08, 0.12, 0.16, 0.19); NS = (1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 12, 16, 32, 100); X0 = np.linspace(math.log(1500), math.log(9000), 61)
KNOWN = dict(canonical=(0.12, 0.09, 0.16, 0.10, 0.13, 0.11, 0.00), alt=(0.24, 0.24, 0.20, 0.20, 0.20, 0.09, 0.00)); ok = True; R = {}
for f in L.FEET:
    F = E.Fast(f, True, SH); G = lambda b, x0, n: (lambda M, k: b + (1 - b) / (1 + np.exp(np.clip(n * (x0 - np.log(L.vesc(np.asarray(M, float), k))), -80, 80)))); rec = J[f + "|law|v"]["b"]["0"]["rec"]; hi = G(rec[2], rec[3], rec[4])
    for m in (1.0, 1.05, 1.056, 1.08):
        z = {t: SH.Z(f, lambda M: hi(M, "cluster_shear"), 1.0, True, i, m) for i, t in enumerate(("light", "middle", "heavy"))}; P(f"[{f}] shear x {m:<5g} NWT33's best curve (floor {rec[2]:.2f}): G13a heavy third (the row, line 2) {z['heavy'][0]:+.2f}, {z['heavy'][1]:+.2f} | middle {z['middle'][0]:+.2f}, {z['middle'][1]:+.2f} | light {z['light'][0]:+.2f}, {z['light'][1]:+.2f}")
        R[f"{f}|{m}|best"] = z
        if m == 1.0: w = dict(canonical=(-1.75, -1.87), alt=(-1.61, -1.72))[f]; c = max(abs(a - b) for a, b in zip(z["heavy"], w)) < 0.025; ok &= c; P(f"    known answer {w}: {'PASS' if c else 'FAIL'}")
        z0 = {t: SH.Z(f, 0.0, 1.0, True, i, m) for i, t in enumerate(("light", "middle", "heavy"))}; P(f"    law alone: heavy {z0['heavy'][0]:+.2f}, {z0['heavy'][1]:+.2f} | middle {z0['middle'][0]:+.2f}, {z0['middle'][1]:+.2f} | light {z0['light'][0]:+.2f}, {z0['light'][1]:+.2f}")
    for bi, b in enumerate(BS):
        best = {m: (9e9,) for m in (1.0, 1.05, 1.056, 1.08)}; met = {m: [] for m in best}
        for n in NS:
            for x0 in X0:
                s = G(b, x0, n); y = max(0, abs(float(np.log10(F.xo / (F.xb + s(F.XM, "cluster") * F.xl[1.0])).mean())) / .05 - 1); gm, ge, go = F.groups(s(F.GMs, "group"), 1.0, True); e0 = max(y, 0 if go else max(1e-3, (abs(gm) - max(.1, 2 * ge)) / .1))
                for m in best:
                    zz = SH.Z(f, lambda M: s(M, "cluster_shear"), 1.0, True, 2, m); e = max(e0, max(0, max(map(abs, zz)) / 2 - 1))
                    if e == 0: met[m].append((b, x0, n))
                    if e < best[m][0]: best[m] = (e, math.exp(x0), n)
        g11 = {}
        for m in met:
            if met[m]: q = [F(G(*s), 1.0) for s in met[m]]; k = min(range(len(q)), key=lambda i: q[i]["v"][1]); g11[m] = (q[k]["v"][0], q[k]["v"][1], q[k]["fail"], [float(np.median(G(*met[m][k])(F.GMs, "group"))), math.exp(met[m][k][1]), met[m][k][2]])
        R[f"{f}|{b}"] = dict(best={str(k): v for k, v in best.items()}, met={str(k): len(v) for k, v in met.items()}, rows={str(k): v for k, v in g11.items()})
        P(f"[{f}] one step, floor {b:.2f}: least largest excess x1 {best[1.0][0]:.2f}, x1.05 {best[1.05][0]:.2f}, x1.056 {best[1.056][0]:.2f}, x1.08 {best[1.08][0]:.2f}; settings of 793 that meet all three cluster rows {len(met[1.0])}, {len(met[1.05])}, {len(met[1.056])}, {len(met[1.08])}" + (f"; best of them at x1.056: G10a {g11[1.056][0]:.4f}, G11a (stored masses) {g11[1.056][1]:.1f}, failed {[q for q, u in zip(E.ROWS, g11[1.056][2]) if u]}, v0 {g11[1.056][3][1]:.0f} km/s, n {g11[1.056][3][2]:g}" if 1.056 in g11 else ""))
        c = abs(best[1.0][0] - KNOWN[f][bi]) < 0.0051; ok &= c
    P(f"    known answer, NWT33's stored least excesses for {f}: {'PASS' if ok else 'FAIL'}")
P("Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED.")
open(os.path.join(HERE, "dor1_shear.out"), "w").write("\n".join(O) + "\n"); json.dump(R, open(os.path.join(HERE, "dor1_shear.json"), "w"), indent=1, default=lambda v: bool(v) if isinstance(v, np.bool_) else float(v)); sys.exit(0 if ok else 1)
