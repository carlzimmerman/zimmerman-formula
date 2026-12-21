"""SHO4 post hoc (declared in DEPARTURES.md): what drives the low-X preference of the smooth end at the grid edge?
Uses the functions of sho4.py unchanged.  Run: OMP_NUM_THREADS=1 python3 sho4_posthoc.py > sho4_posthoc.out"""
import os
import sys
import numpy as np
sys.argv = ["sho4_posthoc.py"]
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "sho4.py")).read().split("# ================================================================ controls on the law")[0]
__file__ = os.path.join(HERE, "sho4.py")
exec(src)
GAL, _ = load()
cuts = lambda g: g["Q"] <= 2 and g["inc"] >= 30 and len(g["r"]) >= 5
CC = np.zeros(4)
XL = [2., 3., 4., 6., 8., 12., 20., 28., 54.]
for foot, a0 in A0.items():
    use = [g for g in GAL if cuts(g) and max((g["V"] ** 2 * 1e6 / g["r"]).max(), (g["gas"] + .5 * g["disk"] + .7 * g["bul"]).max()) > 5 * a0]
    for lab, wid in [("priors as planned", 1.), ("mass-to-light priors doubled", 2.)]:
        tab, sh, bul = [], [], []
        for g in use:
            sd = sds(g) * np.array([wid, wid, wid, 1])
            err = np.hypot(g["eV"], 5.)
            ci, ti = fit(g, a0, np.inf, "smooth", g["V"][None], err, CC[None], sd, [o[None] for o in OFF])
            err = err * max(1, np.sqrt(ci[0] / len(err)))
            row = []
            for X in [np.inf] + XL:
                c, t = fit(g, a0, X, "smooth", g["V"][None], err, CC[None], sd, [ti] + [o[None] for o in OFF])
                row.append(c[0])
                if X == 8.:
                    sh.append(t[0] - ti[0])
            tab.append(np.array(row[1:]) - row[0])
            bul.append(bool((g["bul"] > 0).any()))
        tab, sh, bul = np.array(tab), np.array(sh), np.array(bul)
        i8 = XL.index(8.)
        print(f"{foot}, {lab}: Delta chi2 by X", {f"{X:.0f}": round(float(v), 1) for X, v in zip(XL, tab.sum(0))})
        o = np.argsort(tab[:, i8])
        print("   at X = 8, largest:", [(use[i]["name"], round(float(tab[i, i8]), 1)) for i in o[:6]], " without the top three:", round(float(tab[o[3:], i8].sum()), 1))
        print(f"   bulge galaxies {tab[bul, i8].sum():.1f} ({bul.sum()}), no bulge {tab[~bul, i8].sum():.1f} ({(~bul).sum()}); prefer 8: {(tab[:, i8] < 0).sum()} of {len(use)}")
        print(f"   median shift in ln mass-to-light when X goes from infinity to 8: disc {np.median(sh[:, 0]):+.3f}, bulge {np.median(sh[bul, 1]):+.3f}")
