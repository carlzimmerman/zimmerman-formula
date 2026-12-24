"""CIG1, for check (c): WFI7's own fit of one star-mass number per colour (wfi7_rival.py, as run by WFI21) repeated on the old masses with a0 held, to get its error ranges, which were never stored (chi-square up by 1, the other colour free; its errors hold 0.05 per class and 0.04 common).
python3 -W ignore -B cig1_stored.py -> cig1_stored.out, cig1_stored.json"""
import json; from cig1_lib import *
sim = G.Sim(); RU = {q: G.Run(sky(q), sim) for q in SKIES}; GN = np.exp(np.linspace(np.log(.4), np.log(8), 50)); NC = 3; OUT = ["WFI7's own fit repeated: old star masses, no gas, a0 held; the number the star masses must be multiplied by, with its error range"]; J = {}
def six(q):
    a, e, L = [], [], {ft: [] for ft in W.FT}
    for col in ("red", "blue"):
        for i in range(NC):
            x = RU[q].c[i, col]; v, s = G.spread(x["A"]); a.append(v); e.append(s)
            for ft in W.FT: L[ft].append([(x["w"] * x["T"] * sim.law(i, sky(q).lm[x["k"]], x["W"], x["sv"], ft, N)).sum() / (x["w"] * x["T"] ** 2).sum() for N in GN])
    return np.array(a), np.array(e), {ft: np.array(L[ft]) for ft in W.FT}
S = {q: six(q) for q in SKIES}; w = [1 / S[q][1] ** 2 for q in SKIES]; S["joined"] = sum(S[q][0] * v for q, v in zip(SKIES, w)) / sum(w), sum(w) ** -.5, {ft: sum(S[q][2][ft] * v[:, None] for q, v in zip(SKIES, w)) / sum(w)[:, None] for ft in W.FT}; cl = np.tile(np.arange(NC), 2)
for q, (a, e, L) in S.items():
    Ci = np.linalg.inv(np.diag(e ** 2) + .05 ** 2 * (cl[:, None] == cl) + .04 ** 2)
    for ft in W.FT:
        X = np.array([[(lambda d: d @ Ci @ d)(a - np.r_[L[ft][:3, m], L[ft][3:, n]]) for n in range(50)] for m in range(50)]); o = {}
        for c, ax in (("red", 1), ("blue", 0)): p = X.min(ax); g = np.linspace(np.log(.4), np.log(8), 3000); k = np.interp(g, np.log(GN), p) <= p.min() + 1; o[c] = [float(GN[p.argmin()]), *map(float, np.exp(g[k][[0, -1]]))]
        J[f"{q} {ft}"] = o; OUT.append(f"[{ft}] {q}: " + ", ".join(f"{c} {v[0]:.2f} [{v[1]:.2f}, {v[2]:.2f}]" for c, v in o.items()) + f"; chi-square {X.min():.1f} for 4"); print(OUT[-1], flush=True)
json.dump(J, open(os.path.join(HERE, "cig1_stored.json"), "w"), indent=1); open(os.path.join(HERE, "cig1_stored.out"), "w").write("\n".join(OUT) + "\n")
