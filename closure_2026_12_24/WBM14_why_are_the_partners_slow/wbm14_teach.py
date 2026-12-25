#!/usr/bin/env python3
"""WBM14 parts C and D: what do the OTHER pairs (middle and close; never the strong ones, never the weak ones) teach about speed and kind of star?
r = ln speed minus ln of that pair's middle speed over the Newton skies. Middle-line fit of r on the features below, one level for each pool of each zone; features in spreads of the strong pairs, clipped at 4. Taught on one sky it is applied to the same sky.
Part C: what the taught line says about partners minus all strong pairs, group by group.  Part D: the taught line is taken off the weak and the strong pairs and both readings are made again.
python3 -B wbm14_teach.py skies FOOT CUT       made-up skies through all steps -> _external_data/wbm14/teach_FOOT_CUT.npz
python3 -B wbm14_teach.py plant FOOT CUT       planted kinds: do they come back?      python3 -B wbm14_teach.py real FOOT CUT    the reading"""
from wbm14_kind import *
from wbm14_who import extra, excess_error
GROUP = {"brightness and colour": ("MGb", "MGf", "xb", "xf", "MGb2", "MGf2", "xb2", "xf2", "MGbxb", "MGfxf"), "distance": ("dist", "dist2"), "error and image quality": ("lnerr", "lnerr2", "ruwe", "ruwe>1.1", "over", "over>.18", "ipd"), "place in the sky": ("ecl", "gal"), "angle apart": ("ln angle",), "mass ratio": ("massratio",), "motion across the sky": ("ln vt", "vt>80"), "distances of the two stars clash": ("clash",)}
NAMES = [n for g in GROUP.values() for n in g]


def features(P, F):
    E = {}
    for z in P:
        import wbm14_who as Q; Q.FILES[z] = F[z]; E[z] = extra(z, P[z])
    X = excess_error(E); o = {}
    for z in P:
        p, e = P[z], E[z]; over = np.clip(X[z].max(0), -.6, 1); v = {k: np.asarray(p[k], float) for k in ("MGb", "MGf", "xb", "xf", "dist", "lnerr", "ruwe")}; v.update({"over": over, "ipd": e["misshapen image, worse (ln 1+%)"], "ecl": e["sky: |ecliptic latitude|"], "gal": e["sky: |galactic latitude|"], "ln angle": e["angle apart (ln arcsec)"], "massratio": e["mass ratio"], "ln vt": e["motion across the sky of the pair (ln km/s)"], "clash": e["parallax clash, errors"]}); v["ruwe>1.1"] = (p["rw"] > 1.1).astype(float); v["over>.18"] = (over > .18).astype(float); v["vt>80"] = e["old population (over 80 km/s)"]; o[z] = v
    return o


def spreads(V, P, f, cu):
    """middle and spread of every feature among the strong pairs kept, zone by zone"""
    m = {}
    for z in ZA: k = kept(P[z], cu) & (P[z]["gN"] > 4 * A0[f]); m[z] = {n: (x[k].mean(), max(x[k].std(), 1e-6)) for n, x in V[z].items()}
    return m


def design(v, m, k):
    q = {n: np.clip((v[n][k] - m[n][0]) / m[n][1], -4, 4) if n[-1] not in "018" else (v[n][k] - m[n][0]) / m[n][1] for n in v}
    for n in ("MGb", "MGf", "xb", "xf", "dist", "lnerr"): q[n + "2"] = q[n] ** 2 - 1
    q["MGbxb"], q["MGfxf"] = q["MGb"] * q["xb"], q["MGf"] * q["xf"]; return np.stack([q[n] for n in NAMES], 1)


def med(X, y, b=None, n=25, ridge=1e-3):
    R = ridge * len(y) * np.eye(X.shape[1]); R[len(NAMES):] = 0; b = np.linalg.solve(X.T @ X + R, X.T @ y) if b is None else b
    for _ in range(n):
        w = 1 / np.maximum(abs(y - X @ b), .03); c = np.linalg.solve((X.T * w) @ X + R, (X.T * w) @ y); d = np.max(abs(c - b)); b = c
        if d < 2e-4: break
    return b


class Teach:
    def __init__(s, f, cu, th=THMIN, train=("middle", "close")):
        s.f, s.cu = f, cu; s.P, s.F = load(); V = features(s.P, s.F); m = spreads(V, s.P, f, cu); s.K, s.T, X, lev = {}, {}, [], 0
        for z in ZA:
            y = s.P[z]["gN"] / A0[f]; k = kept(s.P[z], cu); s.K[z] = dict(strong=np.flatnonzero(k & (y > 4)), weak=np.flatnonzero(k & (y < 1)), middle=np.flatnonzero(k & (y >= 1) & (y <= 4)), close=np.flatnonzero(kept(s.P["c" + z], cu) & (s.P["c" + z]["th"] >= th)), all=np.flatnonzero(k)); s.T[z] = {g: design(V["c" + z] if g == "close" else V[z], m[z], i) for g, i in s.K[z].items()}
        if os.environ.get("DROP"):                                      # afterwards: leave a group out of the teaching
            j = [NAMES.index(n) for n in GROUP[os.environ["DROP"]]]
            for z in ZA:
                for g in s.T[z]: s.T[z][g][:, j] = 0.
        s.order = [(z, g) for z in ZA for g in train]; n = len(s.order); s.X = np.concatenate([np.column_stack([s.T[z][g], np.eye(n)[[i] * len(s.K[z][g])]]) for i, (z, g) in enumerate(s.order)]); s.info = {z: pools(s.P, z, f, cu, th)[0]["strong"] for z in ZA}
        s.dx = {z: s.T[z]["strong"].T @ (s.info[z]["near"] - s.info[z]["mix"]) for z in ZA}                     # partners minus all strong, in features

    def learn(s, R, b=None): return med(s.X, np.concatenate([R[("c" if g == "close" else "") + z][s.K[z][g]] for z, g in s.order]), b)

    def says(s, b, r):
        """group by group: how much of partners minus all strong pairs goes when the taught line of that group is taken off the strong pairs of r (middles, not means: a few pairs far off count little). One number per zone"""
        o = {}; i = 0; X0 = {z: r[z][s.K[z]["strong"]] for z in ZA}; C = lambda x, z: float(wmeds(x[None], s.info[z]["near"])[0] - wmeds(x[None], s.info[z]["mix"])[0]); c0 = {z: C(X0[z], z) for z in ZA}
        for g, ns in list(GROUP.items()) + [("everything", NAMES)]:
            j = slice(i, i + len(ns)) if g != "everything" else slice(0, len(NAMES)); o[g] = np.array([c0[z] - C(X0[z] - s.T[z]["strong"][:, j] @ b[j], z) for z in ZA]); i += len(ns)
        return o

    def off(s, b, z, g="all"): return s.T[z][g] @ b[:len(NAMES)]


def skies_r(s, law=False, n=NS):
    """rows of r of all six lists; the weak and middle wide pairs under the law if asked for. The reference is always Newton's middle"""
    R, M = {}, {}
    for l in ZA + ZC: x = np.log(np.maximum(sky14(l, "main", n), 1e-4)); M[l] = np.median(x, 0); R[l] = (np.log(np.maximum(sky("main", l, "B_" + s.f, n), 1e-4)) if law and l in ZA else x) - M[l]
    return R, M


def through(s, r, M, b, dofit=True):
    """one sky (r of all lists) with the taught line taken off: both readings of each wide list; b None: nothing taken off"""
    o = {}
    for z in ZA:
        k = s.K[z]["all"]; p = cut(s.P[z], k); x = r[z][k] + M[z][k] - (0 if b is None else s.off(b, z)); o[z] = {a: float(q[0]) for a, q in values(p, s.sets[z], np.exp(x)[None], s.f, dofit, 1).items()}
    return o


def strongdiff(s, r, z, b=None): x = r[z][s.K[z]["strong"]] - (0 if b is None else s.off(b, z, "strong")); w = s.info[z]; return float(wmeds(x[None], w["near"])[0] - wmeds(x[None], w["mix"])[0])


if __name__ == "__main__":
    what, f, cu = sys.argv[1:4]; TR = os.environ.get("TRAIN", "both"); s = Teach(f, cu, train=("middle", "close") if TR == "both" else (TR,)); s.sets = {z: sets(cut(s.P[z], s.K[z]["all"]), z, f) for z in ZA}; tag = (cu if TR == "both" else cu + TR) + ("no" + os.environ["DROP"].split()[0] if os.environ.get("DROP") else ""); fn = os.path.join(O14, "teach_%s_%s" % (f, tag)); GS = list(GROUP) + ["everything"]
    if what == "skies":                                                  # part I of J: skies split among processes
        i0, i1 = int(sys.argv[4]), int(sys.argv[5]); D = {}
        for h in ("N", "B"):
            R, M = skies_r(s, h == "B"); b0 = None
            for i in range(i0, i1):
                r = {l: x[i] for l, x in R.items()}; b = s.learn(r, b0); b0 = b; y = s.says(b, r); a, q = through(s, r, M, b), through(s, r, M, None)
                for g in GS: D.setdefault("%s|says|%s" % (h, g), []).append(y[g])
                D.setdefault(h + "|T", []).append([strongdiff(s, r, z) for z in ZA]); D.setdefault(h + "|Toff", []).append([strongdiff(s, r, z, b) for z in ZA])
                for t, v in (("off", a), ("on", q)):
                    for k in STEPS: D.setdefault("%s|%s|%s" % (h, t, k), []).append([v[z][k] for z in ZA])
        np.savez("%s_%02d.npz" % (fn, i0), **{k: np.array(v) for k, v in D.items()}); print(f, cu, i0, i1, "done, %d pairs teach" % len(s.X))
    elif what == "plant":
        R, M = skies_r(s, n=16); base = [s.learn({l: x[i] for l, x in R.items()}) for i in range(16)]; ONE = [("brightness and colour", "MGf", .03), ("brightness and colour", "xf2", .02), ("distance", "dist", .03), ("error and image quality", "lnerr", .04), ("error and image quality", "ruwe>1.1", .05), ("error and image quality", "over>.18", .05), ("motion across the sky", "vt>80", .03), ("mass ratio", "massratio", .03)]
        V = features(s.P, s.F); m = spreads(V, s.P, f, cu); full = {l: design(V[l], m[l[-1]], np.arange(len(V[l]["MGb"]))) for l in V}
        for g, n, a in ONE:
            q = NAMES.index(n); A = {l: a * full[l][:, q] for l in full}; o, tr, wo = [], [], []
            for i in range(16):
                r = {l: x[i] + A[l] for l, x in R.items()}; b = s.learn(r, base[i]); r0 = {l: x[i] for l, x in R.items()}; y1, y0 = s.says(b, r), s.says(base[i], r0); o.append(y1["everything"] - y0["everything"]); wo.append(y1[g] - y0[g]); tr.append([strongdiff(s, r, z) - strongdiff(s, {l: x[i] for l, x in R.items()}, z) for z in ZA])
            print(f, cu, "planted in all lists: %s (%s) x %+.2f: partners - all true" % (g, n, a), np.mean(tr, 0).round(4), " taught, everything", np.mean(o, 0).round(4), " its own group", np.mean(wo, 0).round(4))
    else:
        R, M = skies_r(s); r = {l: np.log(speed(s.F, l)) - M[l] for l in R}; b = s.learn(r); y = s.says(b, r); g = np.random.default_rng(9); n = len(s.X); Y = np.concatenate([r[("c" if q == "close" else "") + z][s.K[z][q]] for z, q in s.order]); B = [s.says(med(s.X[i], Y[i], b, 8), r) for i in (g.integers(0, n, n) for _ in range(60))]
        json.dump(dict(says={k: v.tolist() for k, v in y.items()}, boot={k: np.std([q[k] for q in B], axis=0, ddof=1).tolist() for k in y}, T=[strongdiff(s, r, z) for z in ZA], Toff=[strongdiff(s, r, z, b) for z in ZA], bootall={k: np.array([q[k] for q in B]).tolist() for k in y}, on=through(s, r, M, None), off=through(s, r, M, b), slopes=dict(zip(NAMES, b[:len(NAMES)].tolist())), levels=b[len(NAMES):].tolist(), order=[" ".join(q) for q in s.order]), open(os.path.join(HERE, "wbm14_teach_%s_%s.json" % (f, tag)), "w"), indent=1); print("read", f, cu)
