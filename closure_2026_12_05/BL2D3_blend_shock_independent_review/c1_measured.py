#!/usr/bin/env python3
"""BL2D3 C1 graded route after D2: the measured theta_y = pi symbol of BL2D1's own operator.
BL2D1's Sim.acc is imported read-only (its NTH table is overridden in memory only). For the radial checkerboard
modes cos(t_x (I - i*) + ph) (-1)^j e_r, the radial response at the node i* nearest a = 1.25, alpha = pi/2, gives
m(t_x) = r(ph = 0) - i r(ph = pi/2) (times (-1)^j*); growth = max over t_x of Re sqrt(m). Stabiliser (BL2D2's
frozen text): sigma^2 - nu L sigma - m = 0, L = -4. kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import sys, os, json, importlib.util
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
import eos
spec = importlib.util.spec_from_file_location("bl2d1_ro", os.path.join(
    ROOT, "closure_2026_12_04", "BL2D1_blend_nonspherical_switch_crossing", "bl2d1.py"))
B = importlib.util.module_from_spec(spec); spec.loader.exec_module(B)


def hprime_of(row):
    kind, b = B.ROWS[row]
    return (lambda P: 5 * P ** 4) if kind == "m6" else (lambda P: float(eos.fpp(P / b)))


def measure(row, N, Nth, bg):
    B.NTH[N] = Nth
    S = B.Sim(row, "sph", N, B.DOM_D)
    if bg == "G2":
        am = S.am; dr = S.da
        P = np.interp(am, [0, 1.25 - dr, 1.25 + dr, 9], [0.25, 0.25, 0.5, 0.5])
        S.m = P[:, None] * S.vol0
    X0 = S.X.copy(); a0 = S.acc(X0)
    Ni, Nj = X0.shape[1], X0.shape[2]; jm = Nj // 2
    al = S.al; er = np.stack([np.sin(al), np.cos(al)])
    istar = int(np.argmin(np.abs(S.an - 1.25)))
    I = np.arange(Ni)[:, None]; Jj = np.arange(Nj)[None, :]; sg = (-1.0) ** Jj
    acc_bg = float(np.hypot(a0[0, istar, jm], a0[1, istar, jm]))
    hp = hprime_of(row)
    Pc = [S.m[i, jm] / S.vol0[i, jm] for i in (istar - 1, istar)]
    c2 = float(np.mean([p * hp(p) for p in Pc]))
    res = []
    for k in range(1, 17):
        tx = k * np.pi / 16
        r = []
        for ph in (0.0, np.pi / 2):
            f = np.cos(tx * (I - istar) + ph) * sg
            e = 1e-6; dX = e * f[None] * er[:, None, :]; dX[0, :, 0] = dX[0, :, -1] = 0.0
            d = (S.acc(X0 + dX) - S.acc(X0 - dX)) / (2 * e)
            r.append(float((d[0, istar, jm] * er[0, jm] + d[1, istar, jm] * er[1, jm]) * sg[0, jm]))
        res.append((tx, r[0] - 1j * r[1]))
    dr = S.da
    nu = min(16.0 * np.sqrt(acc_bg / dr), 6.0 / dr)
    g, gs, krest = [], [], []
    for tx, m in res:
        g.append(float(np.sqrt(m + 0j).real))
        s = 0.5 * (-4 * nu + np.sqrt(16 * nu ** 2 + 4 * m + 0j)); s2 = 0.5 * (-4 * nu - np.sqrt(16 * nu ** 2 + 4 * m + 0j))
        gs.append(float(max(s.real, s2.real)))
        krest.append(-m.real)
    return dict(row=row, N=N, Nth=Nth, bg=bg, growth=max(g), growth_stab=max(gs), tx_at_max=float(res[int(np.argmax(g))][0]),
                k_rest_max=float(max(krest)), c2_over_dr2=c2 / dr ** 2, G_over_dr=acc_bg / dr, c2=c2, acc=acc_bg,
                m=[[tx, m.real, m.imag] for tx, m in res])


LAD = {"L-co": [(800, 32), (1600, 64), (3200, 128), (6400, 256)],
       "L-alpha": [(1600, 32), (1600, 64), (1600, 128), (1600, 256)],
       "L-r": [(800, 64), (1600, 64), (3200, 64), (6400, 64)]}

if __name__ == "__main__":
    out = {}
    for row in ("m6", "form_b0.8"):
        for bg in ("G1", "G2"):
            for lname, rungs in LAD.items():
                L = [measure(row, N, Nth, bg) for N, Nth in rungs]
                g = [x["growth"] for x in L]; gs = [x["growth_stab"] for x in L]
                inv_dal = [Nth / np.pi for _, Nth in rungs]; inv_dr = [N / 3.0 for N, _ in rungs]
                sa = float(np.polyfit(np.log(inv_dal), np.log(g), 1)[0]) if len(set(inv_dal)) > 1 else None
                sr = float(np.polyfit(np.log(inv_dr), np.log(g), 1)[0]) if len(set(inv_dr)) > 1 else None
                rest = max(x["k_rest_max"] / x["c2_over_dr2"] for x in L)
                key = f"{row}|{bg}|{lname}"
                out[key] = dict(rungs=L, growth=g, growth_stab=gs, slope_inv_dalpha=sa, slope_inv_dr=sr,
                                restoring_over_c2dr2_max=rest)
                print(f"{key}: growth {[f'{x:.4g}' for x in g]} | stabilised {[f'{x:.3g}' for x in gs]} | "
                      f"slope vs 1/dalpha {None if sa is None else round(sa, 3)}, vs 1/dr {None if sr is None else round(sr, 3)} | "
                      f"k_rest {[f'{x['k_rest_max']:.3g}' for x in L]}, max k_rest/(c2/dr2) {rest:.2e} | "
                      f"G/dr {[f'{x['G_over_dr']:.3g}' for x in L]}", flush=True)
    # words input
    grows = all(min(v["growth"]) > 0 for v in out.values())
    rest_ok = all(v["restoring_over_c2dr2_max"] <= 0.01 for v in out.values())
    stab10 = all(s <= gg / 10 for v in out.values() for gg, s in zip(v["growth"], v["growth_stab"]))
    sl_alpha = {k: v["slope_inv_dalpha"] for k, v in out.items() if k.endswith("L-alpha")}
    sl_co = {k: v["slope_inv_dalpha"] for k, v in out.items() if k.endswith("L-co")}
    sl_r = {k: v["slope_inv_dr"] for k, v in out.items() if k.endswith("L-r")}
    w = dict(grows=bool(grows), restoring_below_1pct=bool(rest_ok), stab_falls_10x=bool(stab10),
             slope_L_alpha=sl_alpha, slope_L_co=sl_co, slope_L_r=sl_r)
    out["words_input"] = w
    print("words input:", json.dumps(w))
    json.dump(out, open(os.path.join(HERE, "c1_measured.json"), "w"), indent=1)
