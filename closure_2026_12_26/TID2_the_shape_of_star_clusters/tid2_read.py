"""TID2: the reading, by the lines of FROZEN_CRITERIA.md.
python3 -B -W ignore tid2_read.py fake <tide | law | flat | half, each also with -edge> <number> -> made-up skies at the real places with the real numbers of stars, through the same reading; no real shape is opened
python3 -B -W ignore tid2_read.py real -> THE READING (asks for the word yes as a third argument; opens the places of the stars once)"""
import json; from tid2_lib import *; import pandas as pd
VAR = ["lighter", "heavier", "smaller", "larger", "calm", "hot", "small", "wide", "dirt", "table", "shallow", "again"]; NAME = dict(lighter="masses 30 per cent lower", heavier="masses 40 per cent higher", smaller="sizes 10 per cent smaller", larger="sizes 10 per cent larger", calm="born at rest", hot="born too fast", small="born small", wide="born wide", dirt="one listed star in ten a stranger", table="sizes of the older table, no weights", shallow="no stars beyond 2 tidal radii in depth", again="another draw of made-up clusters")
def two(Q, c, N, L, k, seed=1):
    v = noise(N, c.n.values); a = Fit(Q[k], N[k, 0], L[k, 0], v[k], k=False).read(seed=seed); b = Fit(Q[k], N[k, 0], L[k, 0], v[k]).read(seed=seed); return a[0][0], a[1][0], b[0][0], b[1][0], b[0][1], b[1][1]
def wordA(F, e, Fk, ek, z=5, pattern=True): return "THE LAW" if .5 - F >= z * e else "CANNOT TELL" if F - .5 < z * e else "NEWTON'S TIDE" if not pattern or (Fk >= z * ek and Fk > .5) else "DRAWN OUT, NOT BY THE TIDE" if .5 - Fk >= 3 * ek else "CANNOT TELL"
def contrast(O, c, k, A, B): n = c.n.values.astype(float); return [float(x[0]) for x in mean((O[:, 6] - O[:, 4])[k], 2.5 / n[k], also=((A[:, 6] - A[:, 4])[k], (B[:, 6] - B[:, 4])[k]))]
def choose(O, c, k, N, NE, L, LE):
    """do the lists lose stars where they are far out, or where the cluster is thin? The contrast between outer and inner ring decides which pair of asked tables is used"""
    a, e, x, _ = contrast(O, c, k, N, L); y = contrast(O, c, k, NE, LE)[2]; return (NE, LE, "thin edge", x, y) if abs(a - y) < abs(a - x) else (N, L, "far out", x, y)
def read(O, c, k, N, NE, L, LE, say=print, more=None):
    """O: real or made-up shapes; k: which clusters vote; N, L: asked by Newton and by the law; NE, LE: the same if the lists lose the thin edge. more: dict of asked tables for the changes"""
    Q = O[:, 0]; r = {}; N0 = N; N, L, r["lose"], x, y = choose(O, c, k, N, NE, L, LE); say("the lists seem to lose stars: %s (outer less inner ring asked %.3f if far out, %.3f if at the thin edge)" % (r["lose"], x, y)); more = {a: N + b - N0 for a, b in (more or {}).items()}; v = noise(N, c.n.values); r["F"] = two(Q, c, N, L, k); r["A"] = wordA(*r["F"][:4]); say("all together: F %.3f +- %.3f with nothing free; F %.3f +- %.3f and a constant %+.3f +- %.3f with one more flattening free" % r["F"]); g = lambda y, X=None, w=v, also=(): mean(y[k], w[k], None if X is None else X[k], also=[a[k] for a in also])
    m = g(Q, also=(N[:, 0], L[:, 0])); r["Q"] = [float(x[0]) for x in m]; say("mean Q %.4f +- %.4f; asked by Newton %.4f, by the law %.4f" % tuple(r["Q"])); t = g(O[:, 1]); r["T"] = [float(t[0][0]), float(t[1][0])]; say("tilt T %+.4f +- %.4f (should be 0)" % tuple(r["T"]))
    n = c.n.values.astype(float); m = g(O[:, 6] - O[:, 4], w=2.5 / n, also=(N[:, 6] - N[:, 4], L[:, 6] - L[:, 4])); r["ring"] = [float(x[0]) for x in m]; near = lambda a, e, N_, L_, z: bool(a >= z * e and a > .5 * (N_ + L_)); one = near(*r["ring"], 4); say("outer ring less inner ring %.3f +- %.3f; asked %.3f, by the law %.3f" % tuple(r["ring"]))
    X = np.stack([np.ones(len(c)), np.cos(2 * c.f.values), np.sin(2 * c.f.values)], 1); m = g(Q, X, also=(N[:, 0], L[:, 0])); r["direction"] = [float(x[1]) for x in m]; r["slant"] = [float(x[2]) for x in m]; two_ = near(*r["direction"], 3); say("change with direction %.4f +- %.4f (along the line to the centre against along the turning); asked %.4f, by the law %.4f; the slanted part %+.4f +- %.4f, asked %+.4f, %+.4f" % (*r["direction"], *r["slant"]))
    three = r["F"][2] >= 5 * r["F"][3] and r["F"][2] > .5; r["marks"] = [bool(one), bool(two_), bool(three)]; r["C"] = {3: "THE TIDE'S PATTERN", 0: "NOT THE TIDE'S PATTERN"}.get(sum(r["marks"]), "PART OF THE TIDE'S PATTERN"); say("marks: outward %s, direction %s, squeeze and size %s" % tuple("yes" if a else "no" for a in r["marks"]))
    if abs(r["T"][0]) > 4 * r["T"][1]: r["A"] = r["C"] = "CANNOT TELL (tilted)"
    if more:
        r["more"] = {a: two(Q, c, b, L, k) for a, b in {**more, "the other way of losing stars": NE if r["lose"] == "far out" else N0}.items()}; F = [r["F"][:2]] + [b[:2] for b in r["more"].values()]; r["range"] = [float(min(a - 2 * e for a, e in F)), float(max(a + 2 * e for a, e in F))]; r["B"] = "AS MUCH AS ASKED" if r["range"][0] <= 1 <= r["range"][1] else "LESS THAN ASKED" if r["range"][1] < 1 else "MORE THAN ASKED"; r["Amore"] = {a: wordA(*b[:4]) for a, b in r["more"].items()}
        for a, b in r["more"].items(): say("   %-44s F %.3f +- %.3f; with a constant %.3f +- %.3f -> %s" % (NAME.get(a, a), *b[:4], r["Amore"][a]))
        say("F over all these changes, with twice the errors: %.2f to %.2f" % tuple(r["range"]))
    say("WORDS: " + r["A"] + "; " + r.get("B", "-") + "; " + r["C"]); return r
def fake(c, H, kind, seed, edge=False):
    """one whole made-up sky: at every real cluster's place one made-up cluster like it, with as many stars as are listed, at the listed distances from the middle. half: a pull twice Newton's; flat: the galaxies' law inside clusters born flat (all heights times 0.82); edge: the list loses the thin edge"""
    from tid2_ask import library
    g = np.random.default_rng([99, seed]); lab = "newton" if kind in ("tide", "half") else "canonical"; T, S = library(lab, .0342), library(lab, .1); O = np.full((len(c), 9), np.nan); lam = 2. if kind == "half" else 1.; sc = lam ** (1 / 3)
    for i, r in enumerate(c.itertuples()):
        L = S if g.random() < np.clip(np.log(r.sq) / np.log(3.14), 0, 1) else T; age = 10 ** (r.age - 6); rho = H[r.id]; J, w = L.match(np.median(rho) / sc, r.M * lam, age, r.faint, need=10, g=g); V = side(r.l, r.b, r.distance_50)
        for j in J[:12]:
            p, q = pool(L, [j], V, r.faint, age, sc)
            if len(p) >= min(r.n, 25): break
        if len(p) < 15: continue
        q = q * (g.choice([-1, 1])) * (.82 if kind == "flat" else 1.); x = np.hypot(p, q)
        if edge: h = x > .4; e = np.clip((p[h].var() / q[h].var()) ** .25, .7, 1.6) if h.sum() > 9 else 1.; x = np.hypot(p / e, q * e)
        o = np.argsort(x); s = np.clip(np.searchsorted(x[o], rho) + g.integers(-2, 2, len(rho)), 0, len(o) - 1); O[i] = shape(p[o[s]], q[o[s]])        # for every listed star one made-up star at about the same distance
    return O
if __name__ == "__main__":
    c, m = clusters(); H = radii(m); tab = lambda q=None: [askedof(a, c, H, sq=q) for a in ("base", "edge", "law", "lawedge", "lawalt")]; N, NE, L, LE, La = tab(); new = ~c.seen664.values; ok = np.isfinite(N[:, 0]) & np.isfinite(L[:, 0]); k = new & ok
    if sys.argv[1] == "fake":
        kind, s = sys.argv[2], int(sys.argv[3]); N, NE, L, LE, La = tab(np.clip(c.sq.values, 1, 3.14)); O = fake(c, H, kind.split("-")[0], s, edge=kind.endswith("-edge")); print("made-up sky", kind, s, "clusters", k.sum()); r = read(O, c, k, N, NE, L, LE); json.dump(r, open(os.path.join(BIG2, "fake_%s_%d.json" % (kind, s)), "w"), default=float)
    elif sys.argv[1] == "real" and sys.argv[2:3] == ["yes"]:
        f = os.path.join(BIG2, "real_shapes.npz"); more = {a: askedof(a, c, H) for a in VAR}; out = {}
        if not os.path.exists(f): np.savez(f, id=c.id.values, all=places(c, m), sure=places(c, m, (m.probability >= .5).values), bright=places(c, m, (m.phot_g_mean_mag <= m.groupby("id").phot_g_mean_mag.transform("median")).values))
        z = np.load(f); O = z["all"]; assert (z["id"] == c.id.values).all(); print("clusters that vote:", k.sum(), "of", new.sum(), "; stars", int(c.n[k].sum())); out["canonical"] = read(O, c, k, N, NE, L, LE, more=more); print("\nALT FOOTING"); out["alt"] = read(O, c, k, N, NE, La, La + LE - L)
        print("\nTHE 664 SEEN BEFORE (no vote)"); out["seen664"] = read(O, c, ~new & ok, N, NE, L, LE); edge = out["canonical"]["lose"] == "thin edge"; N1, L1, La1 = (NE, LE, La + LE - L) if edge else (N, L, La)
        print("\nIS THE WORD FRAGILE?"); med = lambda a: a > np.median(np.asarray(a)[k]); S = {"nearer half": ~med(c.distance_50), "farther half": med(c.distance_50), "low over the disc": ~med(abs(c.b)), "high over the disc": med(abs(c.b)), "younger half": ~med(c.age), "older half": med(c.age), "clear sky": ~med(c.AV), "dusty sky": med(c.AV), "few stars": ~med(c.n), "many stars": med(c.n)}; W = {}; put = lambda a, *q, z=5, pattern=True: W.__setitem__(a, (lambda t: (*t, wordA(*t[:4], z=z, pattern=pattern)))(two(*q)))
        for a, q in S.items(): put(a, O[:, 0], c, N1, L1, k & np.asarray(q), z=3)
        for a in ("sure", "bright"): put("only stars listed as " + a, z[a][:, 0], c, N1, L1, k)
        put("only the ring from 0.25 to 0.5", O[:, 5], c.assign(n=np.maximum(c.n * .3, 3)), np.c_[N1[:, [5] * 7], np.ones(len(N))], L1[:, [5]], k, z=3, pattern=False); put("log ratio of the spreads", O[:, 3], c, N1[:, [3, 3, 3, 3, 3, 3, 3, 7]] * [1, 1, 1, 1, 1, 1, 1, 6], L1[:, [3]], k); full = np.full(len(c), 3.14); put("TID1's older made-up clusters (thick disc only)", O[:, 0], c, N1 + askedof("old", c, H, sq=full) - askedof("base", c, H, sq=full), L1, k & (c.sq.values > 1.8)); put("the other footing", O[:, 0], c, N1, La1, k)
        for a, t in W.items(): print("   %-48s F %.3f +- %.3f; with a constant %.3f +- %.3f (constant %+.3f) -> %s" % (a, *t[:5], t[-1]))
        out["splits"] = W; A = out["canonical"]["A"]; bad = [a for a, t in W.items() if t[-1] != A] + [a for a, t in out["canonical"]["Amore"].items() if t != A]; print("the word changes in:", bad or "none", "->", "FRAGILE" if bad else "not fragile in the first program"); out["fragile"] = bad
        print("\nHOW STRONG IS THE PULL?"); la = np.array([.7, 1, 1.4, 2, 4, 8]); T = [N1 + askedof(a, c, H) - N for a in ("lighter", "base", "heavier", "L2", "L4", "L8")]; v = noise(N, c.n.values)
        for lab, q in (("all that vote", k), ("the 664 seen before", ~new & ok)):
            r = mean(O[q, 0], v[q], also=[a[q, 0] for a in T]); y, e, x = r[0][0], r[1][0], np.array([a[0] for a in r[2:]]); s = [np.exp(np.interp(-u, -x, np.log(la))) for u in (y, y + 2 * e, y - 2 * e)]; print("   %-22s mean Q %.4f +- %.4f; asked at %s times Newton's pull: %s; equal at %.2f (two errors: %.2f to %.2f)" % (lab, y, e, la.tolist(), x.round(3).tolist(), *s)); out["pull " + lab] = [*map(float, s)]
        print("\nTHIRDS BY SQUEEZE, SIZE, AGE AND MASS: mean Q seen, asked by Newton, by the law; then the three rings the same way"); n = c.n.values.astype(float)
        for lab, x in (("squeeze", c.sq.values), ("size over tidal radius", np.array([np.median(H[i]) for i in c.id])), ("age", c.age.values), ("mass", c.M.values)):
            e = np.quantile(x[k], [0, 1 / 3, 2 / 3, 1])
            for a, b in zip(e[:-1], e[1:]): q = k & (x >= a) & (x <= b); r = mean(O[q, 0], v[q], also=(N1[q, 0], L1[q, 0])); g = [mean(O[q, j], 2.5 / n[q], n=60, also=(N1[q, j], L1[q, j])) for j in (4, 5, 6)]; print("   %-24s %7.2f to %7.2f: %.3f +- %.3f, %.3f, %.3f | %s" % (lab, a, b, *[x[0] for x in r], " ; ".join("%.3f+-%.3f %.3f %.3f" % tuple(x[0] for x in h) for h in g)))
        json.dump(out, open(os.path.join(HERE, "tid2_read.json"), "w"), default=lambda a: a.tolist() if hasattr(a, "tolist") else str(a), indent=1)
