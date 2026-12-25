"""Before the real pairs: both readings after the taught speed is taken off, on made-up skies.  python3 -B testD.py -> testD.out"""
from learn import *
def load(row, f, w, ls=WIDE): z = {l: np.load(os.path.join(TMP, "D_%s_%s_%s.npz" % (row.replace(" ", ""), f, l))) for l in ls}; return {l: {r + h: z[l][r + h + w] for r in "fm" for h in "NB"} for l in ls}
if __name__ == "__main__":
    G = {}
    for f in FOOTS:
        for w in "01":
            t = load("main", f, w); half = {l: {q: v[32:] for q, v in x.items()} for l, x in t.items()}; c = RD.combine(t, f); o = {h: np.array([(lambda c: (c["f"], c["m"]))(RD.combine(half, f, {l: (t[l]["f" + h][i], t[l]["m" + h][i]) for l in WIDE})) for i in range(32)]).mean(0) for h in "NB"}; G[f, w] = c
            print("%-9s %s  Newton skies: fit %+.2f matched %+.2f; law skies: fit %+.2f matched %+.2f; errors fit %.2f matched %.2f registered %.2f gap %.3f; weights %s" % (f, ("before", "after ")[int(w)], *o["N"], *o["B"], c["stf"], c["stm"], c["sys"], c["gaperr"], {l: round(float(v), 2) for l, v in c["w"].items()}))
    g = np.random.default_rng(3)
    for w in "01":
        e = [G[f, w]["gaperr"] for f in FOOTS]; r = np.corrcoef(G["canonical", w]["gs"]["N"], G["alt", w]["gs"]["N"])[0, 1]; z = g.multivariate_normal([0, 0], [[1, r], [r, 1]], 20000) * e
        for t, s in (("no gap", (0, 0)), ("gap 0.4 / 0.36", (.4, .36))): W = [RD.word_gap(s + x, e) for x in z]; print("  %s, %-15s " % (("before", "after")[int(w)], t), {v: round(float(np.mean([q == v for q in W])), 2) for v in ("IT IS THERE", "CANNOT TELL", "IT IS NOT THERE")})
