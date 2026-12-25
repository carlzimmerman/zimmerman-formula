"""WBM17: the judging step on made-up skies with a planted answer (Newton, the law, and Newton with errors 1.6 times the stated ones). No real speed."""
from wbm17_read import *
D, o = setup("main"); n = len(np.load(OUT / "table.npz")["s"])
for nm, tr, kw in (("Newton", 0, {}), ("the law", 1, {}), ("Newton, errors of all motions 1.6 times larger", 0, dict(eall=1.6))):
    for sd in (1, 2, 3):
        R = {}
        for ft in ("can", "alt"): M = np.full((n, 2), np.nan); M[D["row"]] = made(D, shape(D, o, 40 + sd), 4 * 10 ** 8 + sd, lawof(ft, tr), **kw); R[ft] = judge("main", M)[ft]
        print("%-48s %d | %s | " % (nm, sd, word(R)) + " | ".join("%s beta %.2f zN %.1f zL %.1f second %.1f G2 %.2f G3 %.2f G4 %.1f" % (f, q["beta"], q["zN"], q["zL"], q["zg"], q["likelier"], q["pdir"], q["g4"]) for f, q in R.items()))
