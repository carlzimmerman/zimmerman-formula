#!/usr/bin/env python3
"""WBM13, before the rules, no speed: does the colour model give back what is planted, and does it look like the sky?   python3 -B wbm13_check_model.py plant FACTOR SEED | shape | sign"""
import sys
from wbm13_model import *
q0 = Model(os.path.join(HERE, "wbm13_model_1.npz"))


def fake(o, q, g):
    """made-up colours for the real brightnesses; c = mass-ratio class hidden (0 none)"""
    n = len(o["M"]); t = g.choice(TG, n, p=q.pt / q.pt.sum()) + (g.random(n) - .5) * .01; x = np.empty((n, 2)); c = np.empty((n, 2), int)
    for j in (0, 1): H = hat(o["M"][:, j]); h = q.hid(H); w = np.cumsum(h, 1); c[:, j] = np.minimum((w < g.random((n, 1)) * w[:, -1:]).sum(1), h.shape[1] - 1); odd = g.random(n) < H @ q.eps; x[:, j] = np.where(odd, g.uniform(-.5, 1.17, n), H @ q.m + (H @ q.g) * t + q.red(H)[np.arange(n), c[:, j]] + g.normal(size=n) * q.sig(H, o["BP"][:, j]))
    return x, c


def own(z, x):
    m, G = np.interp(z["M"], NODE, q0.m), np.interp(z["M"], NODE, q0.g); return np.stack([(x[:, j] - m[:, j]) - (x[:, 1 - j] - m[:, 1 - j]) * G[:, j] / G[:, 1 - j] for j in (0, 1)], 1)


if __name__ == "__main__":
    tr = track(); S = np.load(os.path.join(EXT, "wbm11/stars.npz")); O = {l: stars(l, S, tr) for l in ("U", "R", "N")}; g = np.random.default_rng(int(sys.argv[3]) if len(sys.argv) > 3 else 1); cat = lambda a: np.concatenate([o[a] for o in O.values()])
    if sys.argv[1] == "plant":
        f = float(sys.argv[2]); q0.A[:, 1:] *= f; F = {}
        for l, o in O.items(): F[l] = dict(o); F[l]["x"], F[l]["c"] = fake(o, q0, g)
        q = fit(F, q0.H, q0.R, n=36, seed=int(sys.argv[3]) + 50, verbose=False); z = {a: np.concatenate([o[a] for o in F.values()]) for a in ("x", "M", "BP", "c")}; k = g.choice(len(z["x"]), 9000, replace=False); p = q.showing(z, k)[2]; sh = lambda q: (q.H * q.A[:, GR])[:, GR > 0].sum(1); H = [hat(z["M"][k, j]) for j in (0, 1)]; r = np.stack([q0.red(H[j])[np.arange(len(k)), z["c"][k, j]] for j in (0, 1)], 1); has = (r > .03).any(1)
        print("planted: record's fitted numbers times %.1f\n   share showing (q > 0.45) at MG 5..10: planted %s, back %s" % (f, sh(q0)[3:9].round(3), sh(q)[3:9].round(3))); print("   left out at p > 0.5: %.3f of pairs, true among them %.2f; pairs with a hidden star that reddens by > 0.03: all %.3f, kept %.3f" % ((p > .5).mean(), has[p > .5].mean() if (p > .5).any() else 0, has.mean(), has[p <= .5].mean())); print("   at p > 0.2: %.3f left out, kept with one %.3f;  at p > 0.8: %.3f, %.3f" % ((p > .2).mean(), has[p <= .2].mean(), (p > .8).mean(), has[p <= .8].mean()))
    elif sys.argv[1] == "shape":
        z = {a: cat(a) for a in ("x", "M", "BP")}; e = np.r_[-1, -.1, -.03, -.01, .01, np.arange(.03, .4, .03), 1]; x = [fake(z, q0, g)[0] for _ in range(4)]; print("excess of a star over what its partner says (both MG 4.5 to 10, partner within 0.12 of the line); steps from", e[:-1].round(2)); tot = 0
        for u, w in ((4.5, 5.5), (5.5, 6.5), (6.5, 7.5), (7.5, 8.5), (8.5, 9.5)):
            h = lambda x: sum(np.histogram(own(z, x)[k, j], e)[0] for j in (0, 1) for k in [(z["M"][:, j] > u) & (z["M"][:, j] < w) & (z["M"][:, 1 - j] > 4.5) & (z["M"][:, 1 - j] < 10) & (abs(x[:, 1 - j]) < .12)]); a, b = h(z["x"]), np.mean([h(y) for y in x], 0); print("MG %.1f-%.1f real  " % (u, w), a); print("           model ", b.astype(int))
    else:
        P = {l: q0.showing(o, np.arange(len(o["M"]))) for l, o in O.items()}; np.savez(os.path.join(O13, "showing.npz"), **{l + n: v for l, p in P.items() for n, v in zip(("1", "2", "any"), p)}); r = lambda o: np.fmax(o["x"][:, 0], o["x"][:, 1])
        for l, o in O.items():
            p = P[l][2]; wk = o["p"]["gN"] < L11.A0C; st = o["p"]["strong"]; j = (o["M"] > 4).all(1); print("%-15s p above 0.9 %.3f, 0.5-0.9 %.3f, 0.2-0.5 %.3f, 0.1-0.2 %.3f, below %.3f | mean %.3f | p > 0.5: weak %.3f, strong %.3f; p > 0.2: weak %.3f, strong %.3f | both stars beyond MG 4: %.2f, there p 0.1 to 0.9: %.3f | of pairs with a star > 0.1 too red p > 0.5: %.2f" % (L11.NAME[l], (p > .9).mean(), ((p > .5) & (p <= .9)).mean(), ((p > .2) & (p <= .5)).mean(), ((p > .1) & (p <= .2)).mean(), (p <= .1).mean(), p.mean(), (p > .5)[wk].mean(), (p > .5)[st].mean(), (p > .2)[wk].mean(), (p > .2)[st].mean(), j.mean(), ((p > .1) & (p < .9))[j].mean(), (p > .5)[r(o) > .1].mean()))
