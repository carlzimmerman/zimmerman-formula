#!/usr/bin/env python3
"""CGL1 post hoc 3: does the empty sky depend on how far from the galaxy it is taken? Fresh places, equal numbers at 0.5-1, 1-1.5 and 1.5-2 degrees (30 per crowded, 12 per lonely red lens). `stage` -> _external_data/cgl1/dist.npz (outside git); then -> cgl1_dist.out. Sets no word."""
import os, sys; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); GO = "stage" in sys.argv; q_ = open(os.path.join(HERE, "cgl1_deep.py")).read(); sys.argv = ["x"]; _m = __name__; __name__ = "lib"; exec(compile(q_, "d", "exec"), globals()); __name__ = _m
def job3(a):
    i, n, seed = a; g = np.random.default_rng(seed); mm = [openmap(k) for k in MAPS]; o = np.full((len(i), 3, 2, NB), np.nan)
    for q, j in enumerate(i):
        for h in range(3):
            A = np.zeros((2, NB)); c = t = 0
            while c < n and t < 8 * n:
                t += 1; s, p = .5 + .5 * h + .5 * g.random(), g.uniform(0, 2 * np.pi); x, y = (ra[j] + s * np.cos(p) / np.cos(np.radians(de[j]))) % 360, de[j] + s * np.sin(p); v = [rings(m, x, y, da[j]) for m in mm]
                if min(v[0][1], v[1][1]) > BLANK: A += [v[0][0], v[1][0]]; c += 1
            if c: o[q, h] = A / c
    return o
if __name__ == "__main__" and GO:
    out = {}
    with ProcessPoolExecutor(4) as ex:
        for b, ((i, _), n) in enumerate(zip(LIST, (10, 4))): c = np.array_split(i, 64); out[f"i{b}"] = i; out[f"e{b}"] = np.concatenate(list(ex.map(job3, [(x, n, [777, b, k]) for k, x in enumerate(c)])))
    np.savez(os.path.join(W_, "dist.npz"), **out); sys.exit(0)
if __name__ == "__main__":
    X = np.load(os.path.join(W_, "dist.npz")); Y = np.load(os.path.join(W_, "deep.npz")); aw = np.array([.75, 1.25, 1.75]); aw /= aw.sum()
    def wm(v, w): 
        ok = np.isfinite(v).all(1) & (w > 0); a = np.array([np.bincount(patch[ok], (w[:, None] * v)[ok, i], NP) for i in range(NB)]).T; b = np.bincount(patch[ok], w[ok], NP); j = ((a.sum(0) - a) / (b.sum() - b)[:, None])[b > 0]; return a.sum(0) / b.sum(), np.sqrt((len(j) - 1) * j.var(0))
    f = lambda v, w: "{} +- {}".format(*[np.round(x * 1e8, 1) for x in wm(v, w)]); full = lambda b, a: (lambda o: (o.__setitem__(X[f"i{b}"], a), o)[1])(np.full((len(u), NB), np.nan))
    for b, g in enumerate(GRP):
        w = matched(GRP[g][0] & red, GRP[g][0] & ~red)[0] * (GRP[g][0] & red)
        for c, k in enumerate(MAPS):
            e = X[f"e{b}"][:, :, c]; d0 = Y[f"e{b}"][:, :, c].mean(1); P(f"{g}, {k}: lens {f(S['y_' + k], w)}"); [P(f"   empty at {.5 + .5 * h:.1f} to {1 + .5 * h:.1f} deg {f(full(b, e[:, h]), w)}") for h in range(3)]; P(f"   near less far {f(full(b, e[:, 0] - e[:, 2]), w)}"); ar = (e * aw[None, :, None]).sum(1); P(f"   even in distance {f(full(b, e.mean(1)), w)}; even in area {f(full(b, ar), w)}; the deep run {f(full(b, d0), w)}"); P(f"   lens less empty, both runs averaged {f(S['y_' + k] - full(b, (e.mean(1) + d0) / 2), w)}; even in area {f(S['y_' + k] - full(b, ar), w)}")
    open(os.path.join(HERE, "cgl1_dist.out"), "w").write("\n".join(L) + "\nPost hoc: sets no word.\n")
