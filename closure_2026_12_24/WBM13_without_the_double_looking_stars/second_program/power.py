"""Second program, before the real pairs: what the readings do on made-up skies. python3 -B power.py -> power.out"""
from readings import *
def T(c, k, f, ls=WIDE): z = {l: np.load(os.path.join(TMP, "T_%s_%s_%s.npz" % (c, l, k))) for l in ls}; return {l: {q: z[l][f + "|" + q] for q in ("fN", "fB", "mN", "mB")} for l in ls}
SETS = (("old lists", ("U", "R")), ("never-used list", ("N",)), ("all three", WIDE))
if __name__ == "__main__":
    print("1. half of the main skies read as if real, with the other half as the skies: share by the fit | matched (should be 0 and 1)")
    for k in ("all", "main"):
        for f in FOOTS:
            t = T("main", k, f); half = {l: {q: v[32:] for q, v in x.items()} for l, x in t.items()}; o = {h: np.array([(lambda c: (c["f"], c["m"]))(combine(half, f, {l: (t[l]["f" + h][i], t[l]["m" + h][i]) for l in WIDE})) for i in range(32)]) for h in "NB"}; print("   pairs: %-5s %-9s Newton skies %+.2f +- %.2f | %+.2f +- %.2f     law skies %+.2f +- %.2f | %+.2f +- %.2f" % ((k, f) + tuple(z for h in "NB" for i in (0, 1) for z in (o[h][:, i].mean(), o[h][:, i].std(ddof=1)))))
    print("\n2. hidden stars placed as the colours allow, read with skies that do not know it (blind): share by the fit, matched, gap = matched minus fit (mean; +- of one sky; +- of the mean)")
    for k in ("all", "main", "post"):
        for nm, ls in SETS:
            for f in FOOTS:
                b, t = T("blind", k, f, ls), T("main", k, f, ls); m = min(len(t[ls[0]]["fN"]), 64); r = {h: np.array([(lambda c: (c["f"], c["m"], c["gap"]))(combine(b, f, {l: (t[l]["f" + h][i], t[l]["m" + h][i]) for l in ls})) for i in range(m)]) for h in "NB"}; e = combine(b, f)
                g = np.r_[r["N"][:, 2], r["B"][:, 2]]; print("   pairs: %-5s %-16s %-9s Newton: fit %+.2f matched %+.2f gap %+.3f   law: fit %+.2f matched %+.2f gap %+.3f   gap of both %+.3f +- %.3f (one sky %.2f)" % ((k, nm, f) + tuple(r["N"].mean(0)) + tuple(r["B"].mean(0)) + (g.mean(), g.std(ddof=1) / len(g) ** .5, e["gaperr"])))
    print("\n3. expected errors (statistics of the fit, of the matched, registered systematic, of the gap) and weights of the lists")
    for k in ("all", "main"):
        for nm, ls in SETS:
            for f in FOOTS: c = combine(T("main", k, f, ls), f); print("   pairs: %-5s %-16s %-9s %.2f %.2f %.2f gap %.3f " % (k, nm, f, c["stf"], c["stm"], c["sys"], c["gaperr"]), {l: round(float(v), 2) for l, v in c["w"].items()})
