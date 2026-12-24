#!/usr/bin/env python3
"""WBM13: what the two colours of a pair say about hidden stars. No speed is used.
excess of star j over the middle line = m(MG) + g(MG) t + own noise + b(MG) x reddening by a hidden star of mass ratio q.   t: one number for the pair (metals, dust, distance: both stars share them).
Hidden stars: the record's population as let through (WBM11's wbm11_slip) gives how many of each mass ratio to expect at each brightness; colours say how many there are: factor A(MG, group of q), fitted for q above 0.45. Below that a hidden star does not show and the record's number stays.
python3 -B wbm13_model.py fit SEED     -> wbm13_model_SEED.npz, .out"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "WBM12_are_light_stars_weighed_too_light"))
from wbm12_lib import *
HERE = os.path.dirname(os.path.abspath(__file__))  # again: the import above brings the older lane's folder with it
import wbm11_slip as SL
RC1 = SL.RC1; O13 = os.path.join(EXT, "wbm13"); NODE = np.array([1., 3., 4., 5., 6., 7., 8., 9., 10., 11.1]); TG = np.arange(-.5, .5001, .01); QE = np.r_[np.arange(.1, .9, .05), np.arange(.9, 1.001, .025)]; QE[-1] = 1.0; QC = (QE[1:] + QE[:-1]) / 2; GR = np.digitize(QC, (.45, .65, .8, .9)); NG = 5; ODD = 1 / 1.67  # odd colours: flat from -0.5 to 1.17


def hat(M):
    """straight lines between the nodes"""
    M = np.clip(M, NODE[0], NODE[-1]); i = np.clip(np.searchsorted(NODE, M, "right") - 1, 0, len(NODE) - 2); u = (M - NODE[i]) / (NODE[i + 1] - NODE[i]); H = np.zeros((len(M), len(NODE))); a = np.arange(len(M)); H[a, i] = 1 - u; H[a, i + 1] = u; return H


def stars(l, S, tr):
    p = pairs(tr, l, S); st = p["st"]; o = dict(p=p); o["M"] = np.stack([p["MG" + n] for n in "12"], 1); o["x"] = np.stack([st["bp_rp" + n] - tr(p["MG" + n]) for n in "12"], 1); o["G"] = np.stack([st["phot_g_mean_mag" + n] for n in "12"], 1)
    c = np.stack([st["bp_rp" + n] for n in "12"], 1); o["BP"] = o["G"] + c - grp(np.where(np.isfinite(c), c, 1.)); return o


def redof(M, q, sl):
    """reddening of a star of brightness M (both together) by an unresolved companion of mass ratio q"""
    m1 = SL.primary(M, q); m2 = RC1.mg_of_mass_ext(q * SL.mass(m1)); m2 = np.where(np.isfinite(m2), m2, 16.); return blend(m1, sl(m1), m2, sl(m2)) - sl(M)


def table(O, sl, pop="C", n=6, seed=1):
    """share of the stars of each brightness that hide a star of each mass-ratio class and pass Gaia's checks"""
    g = np.random.default_rng(seed); T = np.zeros((len(NODE), len(QC))); N = np.zeros(len(NODE)); ps = RC1.pop_of(pop); KEEP = {}; old = RC1.draw_companions

    def spy(*a): KEEP["C"] = old(*a); return KEEP["C"]
    RC1.draw_companions = spy
    for o in O.values():
        p = o["p"]; c = np.concatenate([p["st"]["ruwe" + a] for a in "12"]); cores = np.minimum(c[np.isfinite(c)], 1.05)
        for _ in range(n):
            for j in (0, 1): X = SL.star(o["M"][:, j], o["G"][:, j], p["d"], p["sep"] * 1e3, g.choice(cores, len(p["d"])), g, ps, sl); k = ~X["caught"]; H = hat(o["M"][:, j]); N += H[k].sum(0); h = k & X["has"]; np.add.at(T, (slice(None), np.clip(np.digitize(KEEP["C"]["q"][h], QE) - 1, 0, len(QC) - 1)), H[h].T)
    RC1.draw_companions = old; return T / N[:, None]


class Model:
    F_ = ("m", "g", "a", "c", "eps", "A", "b", "pt", "H", "R")

    def __init__(self, f=None):
        if f: z = np.load(f); [setattr(self, k, z[k]) for k in z.files]

    def save(self, f): np.savez(f, **{k: getattr(self, k) for k in self.F_})

    def sig(self, H, BP): return np.sqrt((H @ self.a) ** 2 + (self.c * 10 ** (.3 * (BP - 19))) ** 2)

    def hid(self, H): r = H @ (self.H * self.A[:, GR]); return np.c_[np.maximum(1 - r.sum(1), .02), r]            # column 0: nothing hidden

    def red(self, H): return np.c_[np.zeros(len(H)), (H @ self.R) * (H @ self.b)[:, None]]

    def like(self, x, M, BP):
        """density of one star's excess for every t on the grid"""
        H = hat(M); s = self.sig(H, BP)[:, None]; u = (x - H @ self.m)[:, None] - (H @ self.g)[:, None] * TG; q, r = self.hid(H), self.red(H); L = np.zeros(u.shape, np.float32)
        for k in range(q.shape[1]): L += (q[:, k:k + 1] / s * np.exp(-.5 * np.minimum(((u - r[:, k:k + 1]) / s) ** 2, 60))).astype(np.float32)
        e = (H @ self.eps)[:, None]; return (1 - e) * L * .39894 + e * ODD, H, s, q, r, e

    def lnp(self, o, k): return np.log(self.pt)[None] + sum(np.log(self.like(o["x"][k, j], o["M"][k, j], o["BP"][k, j])[0]) for j in (0, 1))

    def post(self, o, k): P = self.lnp(o, k); P -= P.max(1, keepdims=True); P = np.exp(P); return P / P.sum(1, keepdims=True)

    def draw(self, o, k, g):
        """for the pairs k: t and for each star what is hidden: 0 nothing, 1.. mass-ratio class, -1 odd colour, says nothing"""
        P = np.cumsum(self.post(o, k), 1); i = np.minimum((P < g.random((len(k), 1))).sum(1), len(TG) - 1); t = TG[i] + (g.random(len(k)) - .5) * .01; C = []
        for j in (0, 1):
            H = hat(o["M"][k, j]); s = self.sig(H, o["BP"][k, j]); q, r = self.hid(H), self.red(H); u = o["x"][k, j] - H @ self.m - (H @ self.g) * t; e = H @ self.eps; w = np.c_[(1 - e)[:, None] * .39894 * q / s[:, None] * np.exp(-.5 * np.minimum(((u[:, None] - r) / s[:, None]) ** 2, 60)), e * ODD]; c = np.cumsum(w, 1); i = (c < g.random((len(k), 1)) * c[:, -1:]).sum(1); C.append(np.where(i == q.shape[1], -1, i))
        return t, np.stack(C, 1)

    def lnl(self, o, k): P = self.lnp(o, k); m = P.max(1); return m + np.log(np.exp(P - m[:, None]).sum(1))

    def showing(self, o, k, lim=.03):
        """probability that a hidden star reddens star 1, star 2, any of the two by more than lim. An odd colour says nothing: there the population's share stands"""
        P = self.post(o, k); D = []
        for j in (0, 1):
            L, H, s, hq, r, e = self.like(o["x"][k, j], o["M"][k, j], o["BP"][k, j]); u = (o["x"][k, j] - H @ self.m)[:, None] - (H @ self.g)[:, None] * TG; no = r <= lim; c = np.zeros(u.shape)
            for n in range(hq.shape[1]): c += np.where(no[:, n:n + 1], hq[:, n:n + 1] / s * np.exp(-.5 * np.minimum(((u - r[:, n:n + 1]) / s) ** 2, 60)), 0)
            D.append(((1 - e) * .39894 * c + e * ODD * (hq * no).sum(1, keepdims=True)) / L)
        return 1 - (P * D[0]).sum(1), 1 - (P * D[1]).sum(1), 1 - (P * D[0] * D[1]).sum(1)


def fit(O, H, R, n=60, npair=12000, seed=3, verbose=True, known=8.):
    """draw what is hidden, fit what is seen, again and again; the second half of the rounds is averaged. known: weight (in stars) of the record's number in each cell of A"""
    g = np.random.default_rng(seed); z = {a: np.concatenate([o[a] for o in O.values()]) for a in ("x", "M", "BP")}; ok = np.flatnonzero(np.isfinite(z["x"]).all(1)); q = Model(); q.H, q.R = H, R; nn = len(NODE)
    q.m, q.g, q.a, q.c, q.eps, q.A, q.b, q.pt = np.zeros(nn), np.interp(NODE, (4, 6, 9, 11), (.9, 1, 2.2, 2.8)), np.full(nn, .02), .03, np.full(nn, .02), np.ones((nn, NG)), np.ones(nn), np.exp(-.5 * (TG / .05) ** 2) + 1e-4; q.pt /= q.pt.sum(); keep = []; FT = ("m", "g", "a", "c", "eps", "A", "b", "pt")
    for it in range(n):
        k = g.choice(ok, min(npair, len(ok)), replace=False); t, C = q.draw(z, k, g); M, x, BP = z["M"][k].ravel(), z["x"][k].ravel(), z["BP"][k].ravel(); tt = np.repeat(t, 2); c = C.ravel(); good = c >= 0; h = hat(M); s = q.sig(h, BP); r0 = np.c_[np.zeros(len(h)), h @ q.R][np.arange(len(c)), np.maximum(c, 0)]; y = x - r0 * (h @ q.b)
        X = np.c_[h, h * tt[:, None]][good]; w = 1 / s[good]; b = np.linalg.lstsq(np.r_[X * w[:, None], 1e-3 * np.eye(2 * nn)], np.r_[y[good] * w, np.zeros(2 * nn)], rcond=None)[0]; q.m, q.g = b[:nn], b[nn:]; e2 = (y[good] - X @ b) ** 2
        big = good & (r0 > .1); Y = h[big] * r0[big][:, None]; u = (x - h @ q.m - (h @ q.g) * tt)[big]; w = 1 / s[big]; pw = 30.; q.b = np.linalg.lstsq(np.r_[Y * w[:, None], pw * np.eye(nn)], np.r_[u * w, np.full(nn, pw)], rcond=None)[0]                           # stretch of the reddening, held near 1
        ph = 10 ** (.6 * (BP[good] - 19)); Y = np.c_[h[good], ph]; w = 1 / (2 * s[good] ** 4); v = np.linalg.lstsq(Y * w[:, None] ** .5, e2 * w ** .5, rcond=None)[0]; q.a = np.sqrt(np.maximum(v[:nn], .005 ** 2)); q.c = np.sqrt(max(v[nn], 1e-6)); q.eps = np.clip((h * ~good[:, None]).sum(0) / h.sum(0), 1e-3, .5)
        seen = np.zeros((nn, NG)); np.add.at(seen, (slice(None), GR[np.maximum(c - 1, 0)][c > 0]), h[c > 0].T); W = h[good].T @ h[good]; E = np.stack([np.diag(W) @ np.diag(q.H[:, GR == i].sum(1)) if False else (h[good].sum(0) * q.H[:, GR == i].sum(1)) for i in range(NG)], 1); q.A = (seen + known) / (E + known); q.A[:, 0] = 1.; q.A[:2] = q.A[3]
        f = np.interp(6, NODE, q.g); q.g = q.g / f; t = t * f; md = np.median(t); q.m = q.m + q.g * md; t = t - md; u = np.histogram(t, np.r_[TG - .005, TG[-1] + .005])[0].astype(float); u = np.convolve(np.pad(u, 2, mode="edge"), [.1, .2, .4, .2, .1], "valid") + .02; q.pt = u / u.sum()
        if it >= n // 2: keep.append([np.array(getattr(q, a)) for a in FT])
    for i, a in enumerate(FT): setattr(q, a, np.mean([v[i] for v in keep], 0))
    q.scatter = {a: np.std([v[i] for v in keep], axis=0) for i, a in enumerate(FT)}
    if verbose: show(q)
    return q


def show(q):
    print("MG nodes      ", NODE); print("line m        ", q.m.round(3)); print("shared slope g", q.g.round(2)); print("own noise     ", q.a.round(4), " photon noise at BP 19: %.3f" % q.c); print("odd colours   ", q.eps.round(3)); print("stretch b     ", q.b.round(2)); print("hidden stars seen over expected, by mass ratio 0.45-0.65, 0.65-0.8, 0.8-0.9, 0.9-1:")
    for i, n in enumerate(NODE): print("   MG %4.1f " % n, q.A[i, 1:].round(2), " share of stars hiding any star: record %.3f, now %.3f; showing (q > 0.45): %.3f, %.3f" % (q.H[i].sum(), (q.H[i] * q.A[i, GR]).sum(), q.H[i, GR > 0].sum(), (q.H[i] * q.A[i, GR])[GR > 0].sum()))
    c = np.cumsum(q.pt); print("shared excess t: 2.5, 16, 50, 84, 97.5 per cent", np.interp([.025, .16, .5, .84, .975], c, TG).round(3))


if __name__ == "__main__":
    sd = int(sys.argv[2]); tr = track(); S = np.load(os.path.join(EXT, "wbm11/stars.npz")); sl = SL.track(); O = {l: stars(l, S, tr) for l in ("U", "R", "N")}; pop = sys.argv[3] if len(sys.argv) > 3 else "C"; H = table(O, sl, pop); R = np.array([redof(np.full(len(QC), m), QC, sl) for m in NODE]); q = fit(O, H, R, seed=sd); q.save(os.path.join(HERE, "wbm13_model_%s%d.npz" % ("" if pop == "C" else pop, sd)))
