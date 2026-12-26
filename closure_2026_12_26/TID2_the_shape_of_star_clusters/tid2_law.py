"""TID2: made-up star clusters if the galaxies' law held inside them (no outside pull), in the same tide, light and heavy, where the disc is thick with stars and where it is thin; both footings of a0. Each star feels the smooth round pull of all others by the law, plus the tide: TID1's tid1_law.py with a0, mass and disc as free choices. "newton": the same smooth program with Newton's pull, to see what the smoothing does. No real data.
python3 -B tid2_law.py <canonical | alt | newton> <part> <parts> -> _external_data/tid2/law_*.npz"""
import os, sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "TID1_does_the_tide_move_small_star_clusters")); BIG2 = os.path.join(HERE, "..", "..", "_external_data", "tid2")
from tid1_nbody import imf, G, OM, TX, nu2, MYR
UN = 1e6 / 3.0857e16; A0S = dict(canonical=9.3603e-11 / UN, alt=1.1312e-10 / UN, newton=0.); THIN, SUN = .0342, .1        # a0 in (km/s)^2 per pc
law = lambda gN, a0: .5 * (gN + np.sqrt(gN * gN + 4 * a0 * gN))
def birth(n, fr, q, g, a0):
    """Plummer ball, half its mass inside fr times Newton's tidal radius; speeds in balance with the pull at every depth, times q; no spin"""
    m = imf(n, g); M = m.sum(); b = fr * (G * M / TX) ** (1 / 3) / 1.305; r = np.minimum(b / np.sqrt(g.random(n) ** (-2 / 3) - 1), 10 * b); u = lambda: (lambda d: d / np.linalg.norm(d, axis=1)[:, None])(g.normal(size=(n, 3))); R = np.geomspace(1e-3 * b, 100 * b, 3000); rho = (1 + (R / b) ** 2) ** -2.5; f = rho * law(G * M * R ** 3 / (R * R + b * b) ** 1.5 / R ** 2, a0); I = np.r_[np.cumsum((.5 * (f[1:] + f[:-1]) * np.diff(R))[::-1])[::-1], 0]; s = np.sqrt(np.interp(r, R, I / rho)); x = r[:, None] * u(); v = q * s[:, None] * g.normal(size=(n, 3)); x -= x.mean(0); v -= v.mean(0); v[:, 0] += OM * x[:, 1]; v[:, 1] -= OM * x[:, 0]; return x, v, m
def run(x, v, m, a0, n2, dt=.04, ns=15000, every=500):
    x, v = x.copy(), v.copy(); o = []; h = .5 * dt; c2, s2 = np.cos(OM * dt), np.sin(OM * dt)
    def acc(x):
        d = x - np.median(x, 0); r = np.sqrt((d ** 2).sum(1)) + 1e-9; i = np.argsort(r); M = np.empty(len(r)); M[i] = np.cumsum(m[i]) - .5 * m[i]; a = -d * (law(G * M / (r * r + .0025), a0) / r)[:, None]; a[:, 0] += TX * x[:, 0]; a[:, 2] -= n2 * x[:, 2]; return a
    a = acc(x)
    for i in range(1, ns + 1):
        v += h * a; vx, vy = v[:, 0].copy(), v[:, 1].copy(); ux, uy = c2 * vx + s2 * vy, -s2 * vx + c2 * vy; x[:, 0] += dt * ux; x[:, 1] += dt * uy; x[:, 2] += dt * v[:, 2]; v[:, 0], v[:, 1] = c2 * ux + s2 * uy, -s2 * ux + c2 * uy; a = acc(x); v += h * a
        if i % every == 0: o.append(np.c_[x, v])
    return np.array(o)
GRID = [(n, fr, q, s, d) for n, S in ((5000, 1), (1200, 2), (300, 4)) for s in range(S) for fr in (.15, .3, .45, .6) for q in (1., 1.2) for d in (SUN, THIN)]
if __name__ == "__main__":
    tag, w, W = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); a0 = A0S[tag]
    for i, (n, fr, q, s, d) in list(enumerate(GRID))[w::W]:
        f = os.path.join(BIG2, "law_%s_%03d.npz" % (tag, i))
        if os.path.exists(f) or (tag == "newton" and n == 5000): continue
        x, v, m = birth(n, fr, q, np.random.default_rng([21, n, int(100 * fr), int(100 * q), s]), a0); o = run(x, v, m, a0, nu2(d)); np.savez(f, o=o.astype("f4"), m=m, birth=np.array([n, fr, q, s]), dens=d, t=(np.arange(len(o)) + 1) * 20 * MYR)
    print(tag, w, "done", flush=True)
