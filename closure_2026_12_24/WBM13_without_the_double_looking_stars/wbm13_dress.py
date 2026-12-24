#!/usr/bin/env python3
"""WBM13: made-up skies whose hidden stars sit where the pairs' own colours put them. Start: skies without hidden stars (WBM5's for the old lists, wbm13_newsky.py's for the new one). Pair by pair: draw what the colours of the two stars allow (wbm13_model.py), give the hidden star an orbit that passes Gaia's checks, add its false motion and its mass, add noise, and let the pair pass the finder's cut again.
The same hidden stars and noise go into the skies of Newton and of the law.
python3 -B wbm13_dress.py CASE LIST FIRST LAST     -> _external_data/wbm13/part_CASE_LIST_FIRST.npz
CASES: main (colours, population C); more, fewer (HI, LO: how many hidden stars do NOT show); blind (WBM11's way: colours not asked); bare (none hidden); seed2 (model of another seed); strict (odd colours never hide anything)"""
import sys
from wbm13_model import *
CASE = dict(main=("C", "1"), more=("HI", "HI1"), fewer=("LO", "LO1"), blind=("C", None), bare=(None, None), seed2=("C", "2")); GRAV = ("N", "B_canonical", "B_alt")


def config(q, c, M, G, d, sep, core, g, pop, sl):
    """one hidden-star state per star that agrees with its colour class c (0: nothing that shows by class, 1..: mass ratio class, -1: not told) and passes. Returns false motion (mas/yr), mass"""
    n = len(M); k, m, on = np.zeros((n, 2)), SL.mass(M), np.zeros(n, bool); todo = np.flatnonzero(c != 0); F = getattr(q, "A", None)
    for _ in range(200):
        if not len(todo): break
        i = todo; C = RC1.draw_companions(SL.mass(M[i]), sep[i], g, pop); cl = c[i]; w = cl > 0
        if w.any(): C["q"] = np.where(w, QE[np.maximum(cl, 1) - 1] + g.random(len(i)) * (QE[1:] - QE[:-1])[np.maximum(cl, 1) - 1], C["q"]); C["a"] = (C["Pyr"] ** 2 * SL.mass(M[i]) * (1 + C["q"])) ** (1 / 3); C["has"] = np.where(w, C["a"] < RC1.STAB * sep[i], C["has"])
        X = star_from(C, M[i], G[i], d[i], core[i], g, sl); ok = ~X["caught"] & (~w | X["has"]); j = i[ok]; k[j], m[j], on[j] = X["k"][ok], X["m"][ok], X["has"][ok]; todo = i[~ok]
    return k, m, on, len(todo)


def star_from(C, MG, G, d, core, g, sl):
    """WBM11's star() for companions already drawn"""
    old = RC1.draw_companions; RC1.draw_companions = lambda *a: C
    try: return SL.star(MG, G, d, None, core, g, None, sl)
    finally: RC1.draw_companions = old


def dress(case, l, i, V, o, q, sl, k):
    p = o["p"]; n = len(p["M"]); g = np.random.default_rng([13, i, ("U", "R", "N", "cU", "cR", "cN").index(l)]); popn, _ = CASE[case]; pop = RC1.pop_of(popn or "C"); c = np.concatenate([p["st"]["ruwe" + a] for a in "12"]); cores = np.minimum(c[np.isfinite(c)], 1.05); out = {h: np.full(n, np.nan) for h in V}; sep = p["sep"] * 1e3; left = {h: np.arange(n) for h in V}; onany = np.zeros(n, bool); shows = np.zeros(n)
    for r in range(25):
        idx = np.arange(n) if r == 0 else np.unique(np.concatenate(list(left.values())))
        if not len(idx): break
        m = len(idx); tw = g.random(m) * 2 * np.pi; e1, e2 = g.normal(size=m), g.normal(size=m)
        if popn is None: K = [np.zeros((m, 2))] * 2; Ms = [p["w1"][idx], p["w2"][idx]]; H = [np.zeros(m, bool)] * 2
        else:
            cls = np.full((m, 2), -1) if q is None else q.draw(o, idx, g)[1]; R = [config(q, cls[:, j], o["M"][idx, j], o["G"][idx, j], p["d"][idx], sep[idx], g.choice(cores, m), g, pop, sl) for j in (0, 1)]; K = [x[0] for x in R]; Ms = [x[1] for x in R]; H = [x[2] for x in R]
        up = np.sqrt((Ms[0] + Ms[1]) / p["M"][idx]); ax = p["axis"][idx]; f = (K[1] - K[0]) * p["u"][idx][:, None]; at = np.full(n, -1); at[idx] = np.arange(m)
        if r == 0: onany = H[0] | H[1]
        for h in V:
            t = left[h]
            if not len(t): continue
            a = at[t]; v = V[h][t]; x = v * up[a] * np.cos(tw[a]) + e1[a] * k * p["long"][t] + f[a, 0] * np.cos(ax[a]) + f[a, 1] * np.sin(ax[a]); y = v * up[a] * np.sin(tw[a]) + e2[a] * k * p["short"][t] - f[a, 0] * np.sin(ax[a]) + f[a, 1] * np.cos(ax[a]); s = np.hypot(x, y); al = np.sqrt((x * p["long"][t]) ** 2 + (y * p["short"][t]) ** 2) / np.maximum(s, 1e-9); ok = s < p["lim"][t] + 2 * al; out[h][t[ok]] = s[ok]; left[h] = t[~ok]
    for h in V: t = left[h]; out[h][t] = V[h][t]
    return out, onany, {h: len(t) for h, t in left.items()}


def base(l, h, a, b):
    if l == "N": return np.load(os.path.join(O13, "new_nohidden_%s.npy" % h), mmap_mode="r")[a:b].astype(float)
    return np.load(os.path.join(EXT, "wbm5/sky_nohidden.npz"))["%s|%s" % (l, h)][a:b].astype(float)


if __name__ == "__main__":
    case, l, a, b = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); tr = track(); S = np.load(os.path.join(EXT, "wbm11/stars.npz")); o = stars(l, S, tr); sl = SL.track(); GR_ = GRAV if l[0] != "c" else ("N",); V = {h: base(l, h, a, b) for h in GR_}; m = CASE[case][1]; q = Model(os.path.join(HERE, "wbm13_model_%s.npz" % m)) if m else None; k = .17 ** .5 if l[-1] != "N" else 0.; D = {h: [] for h in GR_}; on = []; lf = []
    for i in range(a, b): r, h1, left = dress(case, l, i, {h: V[h][i - a] for h in GR_}, o, q, sl, k); [D[h].append(r[h].astype(np.float32)) for h in GR_]; on.append(h1.mean()); lf.append(max(left.values()))
    np.savez(os.path.join(O13, "part_%s_%s_%03d.npz" % (case, l, a)), **{h: np.array(v) for h, v in D.items()}); print(case, l, a, b, "pairs hiding a star %.3f, never passed at most %d of %d, middle %s" % (np.mean(on), max(lf), len(o["M"]), {h: round(float(np.median(v)), 4) for h, v in D.items()}))
