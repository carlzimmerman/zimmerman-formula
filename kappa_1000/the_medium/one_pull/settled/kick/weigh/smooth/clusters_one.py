"""Program one for Z1, Z2, Z3, P of LINE_SMOOTH.md: a galaxy inside a cluster, law on inside its closed surface. Grid and solver of ../../zones (fall.py, rest_one.py), galaxies from runs_smooth.py's lone runs.
python3 clusters_one.py run <canonical|alt> <gal_ folder> <row> <log mass> | test <gal_ folder>
Surface: flood fill on the grid; highest level at which the galaxy's own piece does not touch the box. Push: from the edge's formula, places within a thin layer of level under the neck's."""
import math, os, pathlib, sys, time
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ.setdefault(v, '1')
import numpy as np
from scipy import ndimage
H = pathlib.Path(__file__).resolve().parent; K = H.parents[1]; sys.path[:0] = [str(K / 'zones'), str(K / 'zones' / 'travel')]; mine = sys.argv[1:]; sys.argv = ['x', 'none']
import rest_one as O
G, A0 = O.G, O.A0; W = H.parents[6] / '_external_data' / 'one_pull_settled_weigh'; DS = np.arange(2000., 999., -125.); LO, HI = 12.32, 12.72; ROWS = {'main': {}, '14': dict(cl=14.), '14.5': dict(cl=14.5), 'whole_pull': dict(free=False)}
AT = [(s * a, 0.) for a in (.25, .5, .75, .9, 1., 1.1, 1.25, 1.5, 2., 2.5) for s in (1, -1)] + [(0., a) for a in (0., .25, .4, .55, .7, 1., 1.5, 2.5)] + [(s * a * .7071, a * .7071) for a in (.4, .6, .8, 1.2, 2.) for s in (1, -1)]      # places for P, in ways to the neck
_t = O.T; _t = _t[_t.index('class Sky:'):_t.index('def _bil(')]
def _R(a, b):
    global _t
    assert _t.count(a) == 1, (_t.count(a), a); _t = _t.replace(a, b)
_R("P = lambda x, p: gal.pot(np.hypot(x, p)) + (cl.pot(np.hypot(D - x, p)) if cl is not None else 0);", "P = lambda x, p: gal.pot(np.hypot(x, p)) + (cl.pot(np.hypot(D - x, p)) if cl is not None else 0) + sum(s.even) * x;")
_R("mx, mr = n1 / (lx + n1), n2 / (lr + n2)", "mx, mr = 1 - lx / (s.a0 + n1), 1 - lr / (s.a0 + n2)"); _R("o.append(v)", "o.append([v[0] - s.even[k], v[1]])"); _n = dict(vars(O)); exec(compile(_t, 'sky with an even pull taken off', 'exec'), _n); Sky = _n['Sky']; Sky.even = (0., 0.)
def step(lM): y = np.clip((lM - LO) / (HI - LO), 0, 1); return 1 - y * y * (3 - 2 * y)
def dens(b, d):
    if not hasattr(b, 'rho'): r = np.geomspace(.2, 15000, 3000); m = sum(b.g(r, k) for k in (0, 1)) * r * r / G; b.rho = np.log(r), np.maximum(np.gradient(m, r), 0) / (4 * math.pi * r * r)
    return np.interp(np.log(np.maximum(d, .2)), *b.rho)
def edge_price(At, An, hb, gn, kn, kt, a0):
    """price of moving a sharp edge: the pull jumps there. Along the edge it does not (At), and Q = An (1 - h a0/(a0 + A)) + h kn - gn does not either. So the price is the mean over h from 0 to 1 of A.k - a0 A + a0^2 ln(1 + A/a0), A as it is at that h. At, An, h on both sides of the edge (last axis); gn, kn all and cold pull across, kt cold pull along"""
    A = np.hypot(At, An); Q = (An * (1 - hb * a0 / (a0 + A)) + hb * kn - gn).mean(-1); At = At.mean(-1); gn, kn, kt = gn.mean(-1), kn.mean(-1), kt.mean(-1); u, w = np.polynomial.legendre.leggauss(6); o = 0
    for h, v in zip((u + 1) / 2, w / 2):
        z = Q + gn - h * kn; An = z.copy()
        for _ in range(200): An = .5 * An + .5 * z / (1 - h * a0 / (a0 + np.hypot(An, At)))
        A = np.hypot(An, At); o = o + v * (An * kn + At * kt - a0 * A + a0**2 * np.log1p(A / a0))
    return o
def heat(c, D): r = np.geomspace(D, 6000, 400); m = c.g(r, 0) * r**2 / G; rho = np.maximum(np.gradient(m, r) / r**2, 1e-9); return float(np.trapz(rho * (c.g(r, 0) + c.g(r, 1)), r) / rho[0])
def surface(s, b, c, D):
    """cells inside the closed surface, mean pulls on what is in them (ordinary, cold), level and place of the neck"""
    s.even = (0., 0.); p = s.pulls(s.X, s.P, b, c, D); gx = p[0][0], p[1][0]; s.gp = p[0][1] + p[1][1]; Phi = b.pot(np.hypot(s.X, s.P)) + c.pot(np.hypot(D - s.X, s.P)); dm = (dens(b, np.hypot(s.X, s.P)) + dens(c, np.hypot(D - s.X, s.P))) * s.V * 2 * math.pi; i0 = np.argmin(np.abs(s.x)); F = [float(c.g(np.array(D), k)) for k in (0, 1)]
    def piece(N, lv):
        q = ndimage.label(N < lv)[0]; q = q == q[i0, 0] if q[i0, 0] else np.zeros_like(q, bool); return q, bool(q[0].any() or q[-1].any() or q[:, -1].any())
    for it in range(60):
        N = Phi + sum(F) * s.X; lo, hi = N[i0, 0] + 1e-6 * abs(N[i0, 0]), N.max()
        for _ in range(34): m = (lo + hi) / 2; lo, hi = (lo, m) if piece(N, m)[1] else (m, hi)
        q = piece(N, lo)[0]; new = [float((dm * q * g).sum() / (dm * q).sum()) for g in gx]; done = abs(sum(new) - sum(F)) < 1e-4 * sum(F); F = [.5 * u + .5 * v for u, v in zip(F, new)]
        if done: break
    lit = np.where(q[:, 0])[0]; ends = {}
    for side, k in ((1, lit[-1]), (-1, lit[0])): j = np.arange(k, k + side * 12, side); j = j[(j >= 0) & (j < s.nx)]; m = j[np.argmax(N[j, 0])]; ends[side] = N[m, 0], s.x[m]
    neck = min(ends.values()); return q, F, lo, neck[1], N, dm, sum(gx)
def push(s, b, c, D, S):
    """potential of the push at the places AT, each smoothed over a tenth of the way to the neck"""
    q, F, lv, neck, N, dm, gx = S; R = abs(neck); soft = R / 10; mid = N[np.argmin(np.abs(s.x - .5 * neck)), 0]; d = .03 * (lv - mid); k = q & (N > lv - d); vol = s.V * 2 * math.pi; xe, ye = s.X[k], s.P[k]; nx, ny = -(gx - sum(F))[k], -(s.gp)[k]; n = np.hypot(nx, ny); far = np.minimum((lv - N[k]) / n, .2 * R); nx, ny = nx / n, ny / n; r = np.hypot(xe, ye); z = far[:, None] + np.array([-.06, .06]) * r[:, None]; px, py = xe[:, None] + z * nx[:, None], np.abs(ye[:, None] + z * ny[:, None]); f = lambda y: O._bil(s.x, s.R, y, px, py); Ax, Ay = f(s.Ax), f(s.Ar); (bx, by), (kx, ky) = s.pulls(px, py, b, c, D); X_, Y_ = nx[:, None], ny[:, None]; dot = lambda u, v: (u * X_ + v * Y_, -u * Y_ + v * X_)
    An, At = dot(Ax, Ay); kn, kt = dot(kx, ky); gn = dot(bx + kx, by + ky)[0]; e = edge_price(At, An, np.array([1., 0.]), gn, kn, kt, s.a0); w = e * vol[k] / d / (4 * math.pi * G); M = (dm * q).sum(); v = (dm * (gx - sum(F)))[k] / d / M; Q = q & (dm > 1e-9 * M); xi, yi, mi, gi = s.X[Q], s.P[Q], dm[Q], gx[Q]; vi = vol[Q]; o = []; ph = (np.arange(12) + .5) / 12 * math.pi
    for a, h in AT:
        x, y = a * R, h * R; r2 = lambda X, Y: ((x - X[:, None])**2 + (y - Y[:, None] * np.cos(ph))**2 + (Y[:, None] * np.sin(ph))**2 + soft**2); fe = -G * (r2(xe, ye)**-.5).mean(1); fn = -G / math.sqrt((x - neck)**2 + y * y + soft**2); z = r2(xi, yi); gl = G * (x - xi) * (z**-1.5).mean(1); rl = 3 * soft**2 / (4 * math.pi) * (z**-2.5).mean(1) * vi
        dF = ((mi * gl).sum() + (rl * gi).sum() - sum(F) * rl.sum()) / M; dF = (dF + (v * (fn - fe)).sum()) / (1 - (v * (neck - xe)).sum()); o.append(float((w * (fn - fe + dF * (neck - xe))).sum()))
    return np.array(o), float(w.sum()), lambda r: G * (w[np.hypot(xe, ye) < r].sum() * -1 + (w.sum() if R < r else 0)) / r**2
def still(f, x, D, cl=14.25, free=True, nx=600):
    a0 = A0[f]; g = O.Galaxy(f, x, 'none'); b = O.Round(g.r, g.mb, g.on); c = O.cluster(f, cl); big = Sky(.55 * D, a0, 240, 120); neck = surface(big, b, c, D)[3]; s = Sky(min(2.6 * abs(neck), .8 * D), a0, nx, nx // 2); S = surface(s, b, c, D); q, F, lv, neck, N, dm, gx = S; lM = math.log10((dm * q).sum()); assert lM < LO, 'the step is reached inside'
    w = np.array([-1 / 3, 0, 1 / 3]); xs = (s.x[:, None] + w * np.diff(s.xf)[:, None])[:, None, :, None]; rs = (s.R[:, None] + w * np.diff(s.rf)[:, None])[None, :, None, :]; n = b.pot(np.hypot(xs, rs)) + c.pot(np.hypot(D - xs, rs)) + sum(F) * xs; h = ((n < lv) & ndimage.binary_dilation(q, np.ones((3, 3)))[:, :, None, None]).mean((2, 3)); s.even = tuple(F) if free else (0., 0.); s.solve((h, np.maximum(a0 * h, 1e-7 * a0)), b, c, D, 300, 1e-5); got = np.array([s.inward(r) for r in O.RAD(x)])
    hot = heat(c, D); psi, Mn, more = push(s, b, c, D, S); side = float(s.R[q[np.argmin(np.abs(s.x))]].max()); vol = s.V * 2 * math.pi
    return dict(got=got, more=np.array([more(r) for r in O.RAD(x)]), share=float((vol * q).sum() / (4 / 3 * math.pi * g.edge**3)), psi=psi / hot, Mneck=Mn, neck=neck, side=side, left=s.left, lM=lM, F=sum(F), hot=hot)
def alone(f, x): g = O.Galaxy(f, x, 'none'); s = Sky(2 * g.edge, A0[f], 400, 200); h = (np.hypot(s.X, s.P) < g.edge) * 1.; s.solve((h, np.maximum(h, 1e-7) * A0[f]), O.Round(g.r, g.mb, g.on), None, 0, 300, 1e-6); return np.array([s.inward(r) for r in O.RAD(x)]), g
def run(f, x, still=still, alone=alone, **k):
    ref = alone(f, x)[0]; o = [still(f, x, D, **k) for D in DS]; got, more = (np.array([y[z] for y in o]) for z in ('got', 'more')); lg = lambda y: np.log10(np.maximum(y / ref, .01)); P = np.array([y['psi'] for y in o]); return dict(n=[max(y['share'] for y in o), *lg(got).mean(0)], pushed=lg(got + more).mean(0), each=lg(got), psi=P, depth=np.abs(P).max(1), **{z: [y[z] for y in o] for z in ('Mneck', 'neck', 'side', 'left', 'lM', 'F', 'hot')})
def tell(p, f, w, x, o, sec=0): i = [0, 4, 8]; print(f'== program {p}, {f}, {w}, 10^{x:g} Msun [{sec:.0f} s]: neck at 2000, 1500, 1000 kpc ' + ' '.join(f'{o["neck"][j]:+.0f}' for j in i) + ', edge at the side ' + ' '.join(f'{o["side"][j]:.0f}' for j in i) + f'; share of its lone zone lit {o["n"][0]:.4f}; pull at the half-light radius, 10, 20, 30 kpc, dex ' + ' '.join(f'{y:+.3f}' for y in o['n'][1:]) + ', with the push ' + ' '.join(f'{y:+.3f}' for y in o['pushed']) + '; push over the heat, greatest rise and fall ' + ', '.join(f'{o["psi"][j].max():+.2f} {o["psi"][j].min():+.2f}' for j in i) + '; neck pulls like ' + ' '.join(f'{o["Mneck"][j]:+.1e}' for j in i) + f'; left {max(o["left"]):.0e}', flush=True)
if __name__ == '__main__' and mine[0] == 'run':
    f, n, r, x = mine[1:4] + [float(mine[4])]; O.OUT = W / n; t = time.time(); o = run(f, x, **ROWS[r]); np.savez(W / f'ns_one_{f}_{n}_{r}_{x:g}.npz', **o); tell('one', f, r, x, o, time.time() - t)
if __name__ == '__main__' and mine[0] == 'test':
    O.OUT = W / mine[1]; law = lambda g, a: g / 2 + np.sqrt(g * g / 4 + a * g)
    for x in (10., 11.): r, g = alone('canonical', x); b = O.Round(g.r, g.mb, g.on); print(f'(a) alone, program one, 10^{x:g}: pull over the law\'s at ' + ' '.join(f'{v:g}' for v in O.RAD(x)) + ' kpc: ' + ' '.join(f'{y / law(b.g(np.array(v), 0), A0["canonical"]):.4f}' for y, v in zip(r, O.RAD(x))), flush=True)
