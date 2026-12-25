#!/usr/bin/env python3
"""WBM14 part B: made-up skies whose hidden stars ask not only the colours (WBM13) but also each star's own RUWE. A star with a clean image quality can hide only what leaves it clean; a disturbed one probably hides something.
Per star: draw what hides (class by the colours, orbit by the record's population), work out the RUWE it would give, keep it with the chance that the star's real RUWE asks for:
   RUWE^2 = core^2 + wobble^2;  core: the spread of undisturbed stars at that brightness, from the low side of the real ones, mirrored;  a share ODD of the stars has a RUWE that says nothing.
The same hidden stars and noise go into the skies of Newton and of the law.
python3 -B wbm14_ruwe.py core                              the cores, and how a made-up list compares with the real RUWEs
python3 -B wbm14_ruwe.py dress LIST FIRST LAST             -> _external_data/wbm14/ruwe_LIST_FIRST.npz (N, B_canonical, B_alt; close lists N only)"""
import sys, time
import wbm14_lib as L
from wbm13_dress import *
from wbm14_dress import base14
O14 = L.O14; ODD = .01; NTRY = 250; NG_ = np.array([5., 11, 12, 13, 14, 15, 16, 17, 18, 19.2])


class Core:
    """ln RUWE of undisturbed stars: middle and width by brightness"""
    def __init__(s, G, r):
        x = np.log(r); s.g, s.m, s.w = [], [], []; o = np.argsort(G); n = max(1, len(o) // 30)
        for b in np.array_split(o, n):
            v = np.sort(x[b]); h = max(10, int(.5 * len(v))); i = np.argmin(v[h:] - v[:-h]); mode = v[i:i + h].mean(); mode = min(mode, np.median(v)); low = mode - v[v < mode]; s.g.append(np.median(G[b])); s.m.append(mode); s.w.append(1.4826 * np.median(low))
        s.g = np.array(s.g); k = np.ones(9) / 9; f = lambda a: np.convolve(np.pad(np.array(a), 4, mode="edge"), k, "valid"); s.m, s.w = f(s.m), np.maximum(f(s.w), .004)

    def at(s, G): return np.interp(G, s.g, s.m), np.interp(G, s.g, s.w)


def cores():
    G = np.concatenate([L.STARS["%s|phot_g_mean_mag%s" % (l, n)] for l in L.ZA for n in "12"]); r = np.concatenate([L.STARS["%s|ruwe%s" % (l, n)] for l in L.ZA for n in "12"]); k = np.isfinite(r) & (r > 0); g = np.random.default_rng(1); k = np.flatnonzero(k); return Core(G[k], r[k])


def classes(q, o, idx, j, t, g):
    """what is hidden in star j given the pair's shared redness t: as Model.draw does"""
    H = hat(o["M"][idx, j]); s = q.sig(H, o["BP"][idx, j]); h, r = q.hid(H), q.red(H); u = o["x"][idx, j] - H @ q.m - (H @ q.g) * t; e = H @ q.eps; w = np.c_[(1 - e)[:, None] * .39894 * h / s[:, None] * np.exp(-.5 * np.minimum(((u[:, None] - r) / s[:, None]) ** 2, 60)), e * ODD_()]; w = np.nan_to_num(w); c = np.cumsum(w, 1); return c, h.shape[1]


def ODD_():
    import wbm13_model as Q; return Q.ODD


def hidden(q, o, idx, j, t, d, sep, CO, g, pop, sl):
    """one hidden-star state per star, agreeing with its colours and its RUWE. Returns false motion, mass, whether any, tries left"""
    M, G, R = o["M"][idx, j], o["G"][idx, j], o["R"][idx, j]; n = len(M); k, m, on = np.zeros((n, 2)), SL.mass(M), np.zeros(n, bool); cm, cw = CO.at(G); cu, nh = classes(q, o, idx, j, t, g); todo = np.arange(n); nogo = 0; say = np.isfinite(R) & (g.random(n) > ODD); lr = np.log(np.where(say, R, 1.)); far = say & (lr > cm + 5 * cw)          # far above the core: something must hide there, so the empty class is not even drawn
    for it in range(NTRY):
        i = todo; lo = np.where(far[i], cu[i, 0], 0)[:, None]; c = (cu[i] < lo + g.random((len(i), 1)) * (cu[i, -1:] - lo)).sum(1); c = np.where(c >= nh, -1, c); w = c > 0; ok = np.zeros(len(i), bool); kk, mm, hh, wob = np.zeros((len(i), 2)), SL.mass(M[i]), np.zeros(len(i), bool), np.zeros(len(i)); caught = np.zeros(len(i), bool); f = np.flatnonzero(c != 0)
        if len(f):
            I = i[f]; C = RC1.draw_companions(SL.mass(M[I]), sep[I], g, pop); cl = c[f]; ww = cl > 0
            if ww.any(): C["q"] = np.where(ww, QE[np.maximum(cl, 1) - 1] + g.random(len(I)) * (QE[1:] - QE[:-1])[np.maximum(cl, 1) - 1], C["q"]); C["a"] = (C["Pyr"] ** 2 * SL.mass(M[I]) * (1 + C["q"])) ** (1 / 3); C["has"] = np.where(ww, C["a"] < RC1.STAB * sep[I], C["has"])
            X = star_from(C, M[I], G[I], d[I], np.ones(len(I)), g, sl); kk[f], mm[f], hh[f] = X["k"], X["m"], X["has"]; wob[f] = np.maximum(X["ruwe"] ** 2 - 1, 0); caught[f] = X["caught"] | (ww & ~X["has"])
        rest = np.exp(2 * lr[i]) - wob; lk = np.where(rest > .25, np.exp(-.5 * ((.5 * np.log(np.maximum(rest, 1e-9)) - cm[i]) / cw[i]) ** 2) * np.exp(2 * lr[i]) / np.maximum(rest, .25), 0)
        top = np.maximum(1., np.exp(2 * lr[i]) / np.exp(2 * cm[i])) * 1.05; good = ~caught & ((g.random(len(i)) * top < lk) | ~say[i]); last = it == NTRY - 1; nogo += (last & ~good).sum(); good |= last & ~caught; j_ = i[good]; k[j_], m[j_], on[j_] = kk[good], mm[good], hh[good]; todo = i[~good]
        if not len(todo): break
    return k, m, on, nogo


def dress14(l, i, V, o, q, sl, k, CO):
    """WBM13's dress(), with hidden() in place of its config()"""
    p = o["p"]; n = len(p["M"]); g = np.random.default_rng([14, i, ("U", "R", "N", "cU", "cR", "cN").index(l)]); pop = RC1.pop_of("C"); out = {h: np.full(n, np.nan) for h in V}; sep = p["sep"] * 1e3; left = {h: np.arange(n) for h in V}; onany, lost = np.zeros(n, bool), 0
    for r in range(25):
        idx = np.arange(n) if r == 0 else np.unique(np.concatenate(list(left.values())))
        if not len(idx): break
        m = len(idx); tw = g.random(m) * 2 * np.pi; e1, e2 = g.normal(size=m), g.normal(size=m); P = np.cumsum(q.post(o, idx), 1); t = TG[np.minimum((P < g.random((m, 1))).sum(1), len(TG) - 1)] + (g.random(m) - .5) * .01; Q = [hidden(q, o, idx, j, t, p["d"][idx], sep[idx], CO, g, pop, sl) for j in (0, 1)]; K = [x[0] for x in Q]; Ms = [x[1] for x in Q]
        up = np.sqrt((Ms[0] + Ms[1]) / p["M"][idx]); ax = p["axis"][idx]; f = (K[1] - K[0]) * p["u"][idx][:, None]; at = np.full(n, -1); at[idx] = np.arange(m)
        if r == 0: onany = Q[0][2] | Q[1][2]; lost = Q[0][3] + Q[1][3]
        for h in V:
            t = left[h]
            if not len(t): continue
            a = at[t]; v = V[h][t]; x = v * up[a] * np.cos(tw[a]) + e1[a] * k * p["long"][t] + f[a, 0] * np.cos(ax[a]) + f[a, 1] * np.sin(ax[a]); y = v * up[a] * np.sin(tw[a]) + e2[a] * k * p["short"][t] - f[a, 0] * np.sin(ax[a]) + f[a, 1] * np.cos(ax[a]); s = np.hypot(x, y); al = np.sqrt((x * p["long"][t]) ** 2 + (y * p["short"][t]) ** 2) / np.maximum(s, 1e-9); ok = s < p["lim"][t] + 2 * al; out[h][t[ok]] = s[ok]; left[h] = t[~ok]
    for h in V: t = left[h]; out[h][t] = V[h][t]
    return out, onany, lost


if __name__ == "__main__":
    CO = cores()
    if sys.argv[1] == "core":
        print("undisturbed stars, by G: middle RUWE, width of ln RUWE"); [print("   G %4.1f  %.3f  %.3f" % (g, np.exp(CO.at(g)[0]), CO.at(g)[1])) for g in np.arange(11, 19, 1.)]
        for l in L.ZA: r = np.stack([L.STARS["%s|ruwe%s" % (l, n)] for n in "12"]); G = np.stack([L.STARS["%s|phot_g_mean_mag%s" % (l, n)] for n in "12"]); m, w = CO.at(G); z = (np.log(r) - m) / w; print(l, "share of stars more than 3 widths above, below the middle: %.3f, %.4f; RUWE over 1.1: %.3f, 1.05: %.3f" % ((z > 3).mean(), (z < -3).mean(), (r > 1.1).mean(), (r > 1.05).mean()))
    else:
        t0 = time.time(); _, _, l, a, b = sys.argv; a, b = int(a), int(b); tr = track(); o = stars(l, L.STARS, tr); o["R"] = np.stack([o["p"]["st"]["ruwe" + n] for n in "12"], 1); sl = SL.track(); q = Model(os.path.join(L.W13, "wbm13_model_1.npz")); k = .17 ** .5 if l[-1] != "N" else 0.; H = GRAV if l[0] != "c" else ("N",); V = {h: (base if l[0] != "c" else base14)(l, h, a, b) for h in H}; D = {h: [] for h in H}; on, lo = np.zeros(len(o["M"])), []
        for i in range(a, b):
            r, h1, lost = dress14(l, i, {h: V[h][i - a] for h in H}, o, q, sl, k, CO); [D[h].append(r[h].astype(np.float32)) for h in H]; on += h1; lo.append(lost)
        np.savez(os.path.join(O14, "ruwe_%s_%03d.npz" % (l, a)), on=on / (b - a), **{h: np.array(v) for h, v in D.items()}); w = o["R"].max(1); print(l, a, b, "pairs hiding a star %.3f (worse RUWE below 1.02: %.3f, 1.05 to 1.1: %.3f, over 1.1: %.3f), stars out of tries %.1f of %d, middle %s, %.0f s" % (on.mean() / (b - a), *[(on[m] / (b - a)).mean() for m in (w < 1.02, (w > 1.05) & (w < 1.1), w > 1.1)], np.mean(lo), 2 * len(w), {h: round(float(np.median(v)), 4) for h, v in D.items()}, time.time() - t0))
