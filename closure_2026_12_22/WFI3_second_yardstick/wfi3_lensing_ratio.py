"""WFI3, post hoc, information only: halo mass of blue over red centrals at equal star mass in the simulations, with the light-halo link that gives the sky's ratio of company, against published lensing (Mandelbaum et al. 2016, arXiv 1509.06762, Table 3, log mean M200m; ratios and their errors worked out here). kappa = 1/2, 5.41 and L* are FITTED."""
import os, numpy as np
import wfi3 as W
L, A, SM = W.L, W.A, W.SM
RED = [(12.14, .13), (12.50, .045), (12.89, .04), (13.25, .03)]; BLU = [(11.73, .15), (12.15, .09), (12.61, .105), (12.69, .22)]; BIN = [(10.4, 10.7), (10.7, 11.0), (11.0, 11.2), (11.2, 11.4)]
if __name__ == "__main__":
    os.chdir(W.HERE); np.seterr(all="ignore"); out = []; say = lambda t: (print(t), out.append(t)); U, S = L.cached("w3um", W.um), W.nolight(L.cached("w3simba", W.simba)); T = L.cached("data", L.data); w = L.cached("a4w", A.weights)["w"]; r = np.array([b[0] - a[0] for a, b in zip(RED, BLU)]); e = np.array([np.hypot(a[1], b[1]) for a, b in zip(RED, BLU)]); say("lensing, log blue / red: " + " ".join(f"{x:+.2f} +- {y:.2f}" for x, y in zip(r, e)) + f"; joined {(r / e ** 2).sum() / (1 / e ** 2).sum():+.3f} +- {(1 / e ** 2).sum() ** -.5:.3f}")
    for s in SM:
        K = A.prep(T, s, {}, None, w); sh = np.array([K["blue"][K["ir"] == i].mean() for i in range(L.NR)]); qs = A.meas([K], [K["blue"]], [np.ones(K["N"])])[1]
        for nm, C in (("UniverseMachine", U), ("Simba", S)):
            P = [A.prep(x, s, {}, C[1], np.full(len(x["I"]), L.MEAS), x["rk"]) for x in C[0]]; g = np.arange(0, .9, .1); best = []
            def ratio(lab):
                v = []
                for lo, hi in BIN:
                    m = [[], []]
                    for x, p, b in zip(C[0], P, lab): lm = L.remap(x["lms"], C[1][s])[p["host"]]; k = (lm >= lo) & (lm < hi) & p["cen"]; M = x["Mv"][p["host"]]; m[0].append(M[k & ~b]); m[1].append(M[k & b])
                    v.append(np.log10(np.concatenate(m[1]).mean() / np.concatenate(m[0]).mean()))
                return np.array(v)
            own = ratio([W.top(p["ss"], p, sh) for p in P]); f = lambda z: " ".join(f"{x:+.2f}" for x in z) + f", weighted as lensing {(z / e ** 2).sum() / (1 / e ** 2).sum():+.3f}"
            if nm == "Simba": say(f"{s} Simba: own colours: " + f(own)); continue
            q = [np.mean([A.meas(P, [A.colours(p, m, 0., 0., 10 * d + i, sh) for i, p in enumerate(P)], [np.ones(p["N"]) for p in P])[1] for d in range(2)], 0) for m in g]; i = int(np.argmin([((x - qs) ** 2).sum() for x in q])); v = np.mean([ratio([A.colours(p, g[i], 0., 0., 10 * d + k, sh) for k, p in enumerate(P)]) for d in range(4)], 0)
            say(f"{s} {nm}: link {g[i]:.1f} that gives the sky's company: " + f(v) + " | own colours: " + f(own))
    open("wfi3_lensing_ratio.out", "w").write("\n".join(out) + "\n")
