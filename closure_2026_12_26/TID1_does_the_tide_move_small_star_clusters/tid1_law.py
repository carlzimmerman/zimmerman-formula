"""TID1: the same made-up clusters if the galaxies' law held inside them (no outside pull), in the same tide. Each star feels the smooth round pull of all others by the law, plus the tide. No real data.
python3 -B tid1_law.py <part> <parts> -> _external_data/tid1/liblaw_*.npz, same shape as the Newton library"""
import os, sys, numpy as np
from tid1_nbody import *
A0PC = 9.360e-11 / (1e6 / 3.0857e16)        # canonical a0 in (km/s)^2 per pc
def pull(r, m):
    o = np.argsort(r); M = np.empty(len(r)); c = np.cumsum(m[o]); M[o] = c - .5 * m[o]; gN = G * M / (r * r + .05 ** 2); return .5 * (gN + np.sqrt(gN * gN + 4 * A0PC * gN))
def birthlaw(n, fr, q, g):
    """Plummer ball, half its mass inside fr times NEWTON's tidal radius; speeds in balance with the law's pull at every depth, times q; no spin"""
    m = imf(n, g); M = m.sum(); b = fr * (G * M / TX) ** (1 / 3) / 1.305; r = np.minimum(b / np.sqrt(g.random(n) ** (-2 / 3) - 1), 10 * b); u = lambda: (lambda d: d / np.linalg.norm(d, axis=1)[:, None])(g.normal(size=(n, 3))); R = np.geomspace(1e-3 * b, 100 * b, 3000); rho = (1 + (R / b) ** 2) ** -2.5; gN = G * M * R / (R * R + b * b) ** 1.5; a = .5 * (gN + np.sqrt(gN * gN + 4 * A0PC * gN)); f = rho * a; I = np.r_[np.cumsum((.5 * (f[1:] + f[:-1]) * np.diff(R))[::-1])[::-1], 0]; s = np.sqrt(np.interp(r, R, I / rho)); x = r[:, None] * u(); v = q * s[:, None] * g.normal(size=(n, 3)); x -= x.mean(0); v -= v.mean(0); v[:, 0] += OM * x[:, 1]; v[:, 1] -= OM * x[:, 0]; return x, v, m
def runlaw(x, v, m, dt, ns, every):
    x, v = x.copy(), v.copy(); o = []; n2 = nu2(); th = OM * dt; c, s = (1 - th * th) / (1 + th * th), 2 * th / (1 + th * th)
    def acc(x): d = x - np.median(x, 0); r = np.sqrt((d ** 2).sum(1)) + 1e-9; a = -d * (pull(r, m) / r)[:, None]; a[:, 0] += TX * x[:, 0]; a[:, 2] -= n2 * x[:, 2]; return a
    a = acc(x)
    for i in range(1, ns + 1):
        v += .5 * dt * a; vx, vy = v[:, 0].copy(), v[:, 1].copy(); x[:, 2] += dt * v[:, 2]
        # half turn, step, half turn (exact turning by the frame)
        c2, s2 = np.cos(th), np.sin(th); ux, uy = c2 * vx + s2 * vy, -s2 * vx + c2 * vy; x[:, 0] += dt * ux; x[:, 1] += dt * uy; v[:, 0], v[:, 1] = c2 * ux + s2 * uy, -s2 * ux + c2 * uy; a = acc(x); v += .5 * dt * a
        if i % every == 0: o.append(np.c_[x, v])
    return np.array(o)
LG = [(n, fr, q, s) for n in (150, 300, 600, 1200) for fr in (.15, .25, .35, .45, .6) for q in (1., 1.2) for s in range(2)]
if __name__ == "__main__":
    w, W = int(sys.argv[1]), int(sys.argv[2])
    for i in range(w, len(LG), W):
        n, fr, q, s = LG[i]; f = os.path.join(BIG, "liblaw_%03d.npz" % i)
        if os.path.exists(f): continue
        g = np.random.default_rng(5000 + i); x, v, m = birthlaw(n, fr, q, g); o = runlaw(x, v, m, .04, 15000, 500); np.savez(f, o=o.astype("f4"), m=m, birth=np.array([n, fr, q, s]), t=(np.arange(len(o)) + 1) * 20 * MYR); print(i, n, fr, q, s, flush=True)
