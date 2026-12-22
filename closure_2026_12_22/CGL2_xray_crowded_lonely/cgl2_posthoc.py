#!/usr/bin/env python3
"""CGL2 post hoc rows, written after both frozen tests had been read; no word is set here. How much gas the light allows if the gas has the temperature its colour shows, and if galaxies in more crowded places hold more of it. -> cgl2_posthoc.out, cgl2_posthoc.json"""
import sys; sys.argv = ["x"]; import os; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); _s = open(os.path.join(HERE, "cgl2_colour.py")).read(); exec(compile(_s[_s.index("import os;"):_s.index("if CC:")].replace("import os; HERE", "CC = False; HERE", 1), "c", "exec"), globals())
G0 = Group("crowded"); R = {}; q20 = np.full(len(HMA), -1.)
for a in np.arange(.1, .5, .05): k = HMA & (Q["z"] >= a) & (Q["z"] < a + .05); r = np.sort(F["lam"][k & redA]); q20[k] = np.minimum(np.floor(20 * np.searchsorted(r, F["lam"][k]) / len(r)), 19)
q20 = q20[u]; wm = matched(GRP["crowded"][0] & red, GRP["crowded"][0] & ~red)[0]
class Sub(Group):
    """a slice of the crowded quarter with the quarter's own mass weights"""
    def __init__(s, m, bright=False):
        x, b, ok = excess(bright=bright); ok = ok & GRP["crowded"][0] & red & (wm > 0) & m; s.fc = .89; s.k = np.flatnonzero(ok); s.w = wm[s.k]; s.x, s.b, s.e, s.om, s.p = x[s.k], b[s.k], E[s.k, 0], om[s.k, 0], patch[s.k]; s.n = len(s.k); s.c = s.x + s.b; s.br = None
        if not bright: s.br = Sub(m, True); s.phi = s.br.w.sum() / (s.br.w.sum() + s.w.sum())
P("A. all light given to gas of one temperature (0.3 solar, edge 250 kpc), crowded quarter")
for foot in A0:
    n, lo, hi = NEED["crowded", foot]
    for T in (.5, .7, 1., 1.2, 1.4, 1.6, 2.5):
        a = fgas(G0, foot, Tfix=T); e = fgas(G0, foot, Tfix=T, edge=700.); c = fgas(G0, foot, Tfix=T, beta=0.0001); R[f"{foot} {T}"] = [a["f"], a["lo"], a["hi"], e["hi"], c["hi"]]; P(f"   [{foot}] {T} keV: {t3(a)} (rest {a['rest']:.2f}); upper end with the edge at 700 kpc {e['hi']:.2f}, spread evenly {c['hi']:.2f}; needed {n} [{lo}, {hi}]")
P("B. the crowded quarter in fifths of crowding: excess per galaxy and 135 s, temperature, gas (law's temperature / 1.4 keV)")
S5 = [Sub(q20 == 15 + i) for i in range(5)]; tw = np.array([s.w.sum() + s.br.w.sum() for s in S5]); tw /= tw.sum()
for foot in A0:
    fl, ft = [fgas(s, foot) for s in S5], [fgas(s, foot, Tfix=1.4) for s in S5]
    for i, s in enumerate(S5):
        x, e = jk(s.per(s.w * s.x), s.per(s.w * s.e / 135)); t = Col(s).temp() if foot == "canonical" else None; P(f"   [{foot}] fifth {i + 1} (n {s.n + s.br.n:,}, set apart {s.br.n}): {x:.3f} +- {e:.3f}" + (f"; {t[0]:.2f} [{t[1]:.2f}, {t[2]:.2f}] keV, p {t[3]:.3f}" if t else "") + f"; gas {t3(fl[i])} / {t3(ft[i])}")
    for nm, f in (("law's temperature", fl), ("1.4 keV", ft)):
        w = fgas(G0, foot, Tfix=None if nm[0] == "l" else 1.4); m = float(np.dot(tw, [a["f"] for a in f])); up = m + np.sqrt(np.sum((tw * np.array([a["hi"] - a["f"] for a in f])) ** 2)); R[f"{foot} mean of fifths {nm}"] = [m, up]; P(f"   [{foot}] {nm}: mean gas over the fifths {m:.2f} (2-sigma upper end {up:.2f}); one fit to all {w['f']:.2f}")
P("C. is the scatter estimate of cgl2_colour.py good enough? jackknife error of the mean square, crowded, bright places apart")
s = G0; m = want(table("canonical", .89), mid[s.k], z[s.k], s.w * s.e)[0][list(FN[1:]).index(6)] * s.e; n, t = eC[s.k][:, :, 0], eE[s.k][:, :, 0]; q = np.where(t > 5, t * (n.sum(1) / np.maximum(t.sum(1), 1))[:, None], 1e9); ok = (poisson.sf(n - 1, q) > 1e-6) & (t > 5); r = s.e[:, None] / np.maximum(t, 1); e2 = (n * (n - 1) * r ** 2 * ok).sum(1) / np.maximum(ok.sum(1), 1); y = s.c * (s.c - 1) - e2 - 2 * s.b * s.x; a, e = jk(s.per(s.w * y), s.per(s.w * m * m)); P(f"   mean square {a:.2f} +- {e:.2f} against the square of the mean {(np.sum(s.w * s.x) / np.sum(s.w * m)) ** 2:.2f}"); R["mean square"] = [a, e]
P("D. depth of the well: gas with the measured density slope at 1.41 [1.23, 1.61] keV needs a circular speed of " + ", ".join(f"{np.sqrt(3 * .37 * T * 1.602177e-16 / (.6 * 1.6726e-27)) / 1e3:.0f}" for T in (1.41, 1.23, 1.61)) + " km/s; the law with stars, companions and the needed gas gives at 250 kpc " + ", ".join(f"{fo} {np.sqrt(250 * 3.0857e19 * (gN + np.sqrt(gN ** 2 + 4 * A0[fo] * gN)) / 2) / 1e3:.0f}" for fo in A0 for gN in [6.674e-11 * 10 ** 11.1 * 1.98847e30 * (1.89 + NEED["crowded", fo][0]) / (250 * 3.0857e19) ** 2]) + " km/s")
json.dump(R, open(os.path.join(HERE, "cgl2_posthoc.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "cgl2_posthoc.out"), "w").write("\n".join(L) + "\nPost hoc; sets no word. Adopts nothing. kappa = 1/2 FITTED. Footings never pooled.\n")
