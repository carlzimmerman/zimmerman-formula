"""NWT33 addition by the coordinating session (post hoc, unreviewed): a curve that leaves little in galaxies, as SYN14's discs ask (nwt33_add_discs.out). (1) the lane's one-step family G with its floor b held low: least largest
excess over X-COP, groups at R2500 and G13a (0 = all met); (2) two steps: a low share in lumps up to 1000 km/s, the lane's best curve above 1700 km/s, straight in ln v between: all six rows.
    nice -n 10 python3 -B nwt33_add_low.py -> nwt33_add_low.out     Needs the lane's caches. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os, numpy as np
import nwt33_emu as E, nwt33_lib as L
OUT = []; P = lambda s: (print(s, flush=True), OUT.append(s)); SH = E.Shear(); J = json.load(open(os.path.join(L.HERE, "nwt33_curve.json")))
for f in L.FEET:
    F = E.Fast(f, True, SH); G = lambda b, x0, n: (lambda M, k: b + (1 - b) / (1 + np.exp(np.clip(n * (x0 - np.log(L.vesc(np.asarray(M, float), k))), -80, 80))))
    for b in (0.0, 0.03, 0.05, 0.08, 0.12, 0.16, 0.19):
        best = (9e9,); met = 0
        for n in (1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 12, 16, 32, 100):
            for x0 in np.linspace(math.log(1500), math.log(9000), 61):
                s = G(b, x0, n); y = max(0, abs(float(np.log10(F.xo / (F.xb + s(F.XM, "cluster") * F.xl[1.0])).mean())) / .05 - 1); z = max(0, max(map(abs, SH.Z(f, lambda M: s(M, "cluster_shear"), 1.0))) / 2 - 1); gm, ge, go = F.groups(s(F.GMs, "group"), 1.0, True); e = max(y, z, 0 if go else max(1e-3, (abs(gm) - max(.1, 2 * ge)) / .1)); met += e == 0
                if e < best[0]: best = (e, math.exp(x0), n)
        P(f"[{f}] one step, floor b {b:.2f}: least largest excess {best[0]:.2f} at v0 {best[1]:.0f} km/s, n {best[2]:g}; {met} of 793 settings meet all three cluster rows")
    rec = J[f + "|law|v"]["b"]["0"]["rec"]; hi = G(rec[2], rec[3], rec[4])
    for lo in (0.0, 0.05, 0.08, 0.19):
        s = lambda M, k: lo + (hi(M, k) - lo) * np.clip(np.log(L.vesc(np.asarray(M, float), k) / 1000) / math.log(1.7), 0, 1); o = F(s, 1.0); v = o["v"]
        P(f"[{f}] two steps, galaxies {lo:.2f}: G10a {v[0]:.4f} | G11a {v[1]:.1f} | X-COP {v[2]:+.3f} | groups {v[3]:+.3f} | G13a {v[4]:+.2f}, {v[5]:+.2f} | failed {[q for q, z in zip(E.ROWS, o['fail']) if z]}; share of the 20 groups' lumps {np.round(np.percentile(s(F.GMs, 'group'), [0, 50, 100]), 2)}")
open(os.path.join(L.HERE, "nwt33_add_low.out"), "w").write("\n".join(OUT) + "\n")
