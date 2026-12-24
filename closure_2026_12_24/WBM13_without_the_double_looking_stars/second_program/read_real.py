"""Second program, parts B, C, D: the real pairs, read once.   python3 -B read_real.py -> read_real.out"""
from readings import *
from power import T
from stats import keeps
import json
V = {l: real(l) for l in WIDE}; LL = {l: List(l) for l in WIDE}; K = {l: keeps(LL[l])[0] for l in WIDE}; C = {}


def real_(k, f):
    if (k, f) not in C: C[k, f] = {l: (float(fitted(V[l], LL[l], f, K[l][k], seeds=5)[0]), float(matched(V[l], LL[l].match(f, K[l][k]))[0])) for l in WIDE}
    return C[k, f]


def row(name, c, k, ls):
    o = {f: combine(T(c, k, f, ls), f, {l: real_(k, f)[l] for l in ls}) for f in FOOTS}; g, e = [o[f]["gap"] for f in FOOTS], [o[f]["gaperr"] for f in FOOTS]; w = word_gap(g, e)
    print("%-46s fit %+.2f / %+.2f  matched %+.2f / %+.2f   gap %+.2f +- %.2f / %+.2f +- %.2f  %s" % ((name,) + tuple(o[f]["f"] for f in FOOTS) + tuple(o[f]["m"] for f in FOOTS) + (g[0], e[0], g[1], e[1], w)), flush=True); return o, w


n = {l: (len(V[l]), {k: round(1 - float(K[l][k].mean()), 3) for k in K[l]}) for l in WIDE}; print("share of pairs left out by each cut:", n); print("weak pairs kept / all, canonical:", {l: (int((LL[l].y["canonical"] < 1)[K[l]["main"]].sum()), int((LL[l].y["canonical"] < 1).sum())) for l in WIDE})
print("\nB. never-used pairs, all of them (canonical / alt)"); B = row("B: never used, skies main", "main", "all", ("N",)); row("beside it: blind skies", "blind", "all", ("N",)); row("beside it: old pairs, skies main", "main", "all", ("U", "R")); row("beside it: old pairs, blind skies", "blind", "all", ("U", "R")); row("all three lists, all pairs, skies main", "main", "all", WIDE)
print("\nC. all three lists without the double-looking pairs"); O, wc = row("C: main", "main", "main", WIDE); R = {}
for nm, c, k, ls in (("chance limit 0.5", "main", "p5", WIDE), ("no star more than 0.05 too red", "main", "red05", WIDE), ("both RUWE below 1.05 as well", "main", "ruwe", WIDE), ("both stars beyond MG 4 as well", "main", "mg4", WIDE), ("skies more", "more", "main", WIDE), ("skies fewer", "fewer", "main", WIDE), ("skies blind", "blind", "main", WIDE), ("rule's wording from my skies' weights (0.2)", "main", "post", WIDE), ("old lists alone", "main", "main", ("U", "R")), ("never-used list alone", "main", "main", ("N",)), ("never-used alone, rule's wording", "main", "post", ("N",)), ("old alone, rule's wording", "main", "post", ("U", "R"))): R[nm] = row(nm, c, k, ls)
print("C word:", wc, "FRAGILE" if any(w != wc for _, w in R.values()) else "(no row changes it)")
print("\nBeside C: how much does the gap move when the double-looking pairs go (same skies, so with its own error); left alone in this heap:")
for nm, ls in (("all three", WIDE), ("old lists", ("U", "R")), ("never used", ("N",))):
    for cut in ("main", "post"):
        z = []
        for f in FOOTS:
            a, b = (combine(T("main", k, f, ls), f, {l: real_(k, f)[l] for l in ls}) for k in ("all", cut)); m = min(len(a["gs"]["N"]), len(b["gs"]["N"])); z += [b["gap"] - a["gap"], max((b["gs"][h][:m] - a["gs"][h][:m]).std(ddof=1) for h in "NB")]
        print("   %-11s %-5s %+.2f +- %.2f / %+.2f +- %.2f" % ((nm, cut) + tuple(z)))
print("\nD. the weak pairs without the double-looking ones"); first = list(R)[:8]; words = {}
for r, nm in (("f", "fit"), ("m", "matched")):
    a, e, h = [], [], []
    for f in FOOTS: q = [O[f][r]] + [R[x][0][f][r] for x in first]; h.append((max(q) - min(q)) / 2); a.append(O[f][r]); e.append(float(np.sqrt(O[f]["er" + r] ** 2 + h[-1] ** 2)))
    words[r] = word_share(a, e); print("%-8s" % nm, "  ".join("%s %.2f +- %.2f (statistics %.2f, registered %.2f, half the spread of the rows %.2f; %.1f from Newton, %.1f from the law)" % (f, a[i], e[i], O[f]["st" + r], O[f]["sys"], h[i], a[i] / e[i], (1 - a[i]) / e[i]) for i, f in enumerate(FOOTS)), " WORD:", words[r])
side = lambda w: "N" if "NEWTON" in w else "B" if "BOOST" in w else ""
print("the lane's word:", words["f"] if side(words["f"]) and side(words["f"]) == side(words["m"]) and wc != "IT IS THERE" else "CANNOT TELL")
print("\nlist by list (fit, matched, error of the gap), main:", {f: {l: tuple(round(x, 2) for x in v) for l, v in O[f]["each"].items()} for f in FOOTS})
