"""Program two for Z1, Z2, Z3, P of LINE_SMOOTH.md: the same rule on round shells with Legendre polynomials (../../zones/rest_two.py), galaxy and cluster of second_zones.py. The closed surface along rays, no grid, no flood fill. The push: a small lump is put at each place, surface and energy are worked out again, pull and price held.
python3 clusters_two.py run <canonical|alt> <gal_ folder> <row> <log mass> | test <gal_ folder> (one body for both programs)"""
import math, os, pathlib, sys, time
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ.setdefault(v, '1')
import numpy as np
H = pathlib.Path(__file__).resolve().parent; mine = sys.argv[1:]; sys.argv = ['x', 'none']
import clusters_one as C
import rest_two as T, second_zones as Z
G, A0 = Z.G, Z.A0; _s = {}
class Shells(T.Shells):
    def mixed(s, gN, gc, h, a0, tol=1e-5, turns=700, deep=6):
        """pull A of the mixed action: A - h a0 A/(a0 + A) = ordinary pull + (1 - h) cold pull + a part without divergence"""
        B = np.zeros((2,) + gN[0].shape); F, X = [], []
        for n in range(turns):
            A = gN[0] + B[0], gN[1] + B[1]; m = h * a0 / (a0 + np.hypot(*A)); N = np.array(s.free(m * A[0] - h * gc[0], m * A[1] - h * gc[1])); f = N - B; s.left = np.abs(f).max() / a0
            if s.left < tol: return N
            F.append(f.ravel()); X.append(B.ravel()); F, X = F[-deep:], X[-deep:]
            if len(F) > 1: dF = np.array([F[-1] - y for y in F[:-1]]); dX = np.array([X[-1] - y for y in X[:-1]]); M = dF @ dF.T; g = np.linalg.solve(M + 1e-10 * np.trace(M) * np.eye(len(M)), dF @ F[-1]); B = (X[-1] + F[-1] - g @ (dX + dF)).reshape(B.shape)
            else: B = N
        return N
def shells(L, ns, nm, lmax):
    k = round(L, 3), ns, nm, lmax
    if k not in _s: _s.clear(); _s[k] = Shells(1., L, ns, nm, lmax)
    return _s[k]
class Pair:
    """potential, pulls, density along rays; g and c give (ordinary, cold) mass inside r"""
    def __init__(s, mg, mc, D):
        s.D = D; r = np.geomspace(.02, 20000, 8000); s.l = np.log(r); s.t = []
        for m in (mg, mc): a, b = m(r); f = G * (a + b) / r; p = np.concatenate([[0], np.cumsum((f[1:] + f[:-1]) / 2 * np.diff(s.l))]); s.t.append((p - p[-1], a, b, np.maximum(np.gradient(a + b, s.l), 0) / (4 * math.pi * r**3)))
    def __call__(s, X, Y):
        o = 0
        for t, x in zip(s.t, (X, X - s.D)): R = np.maximum(np.hypot(x, Y), .03); p, a, b, rho = (np.interp(np.log(R), s.l, q) for q in t); o = o + np.array([p, -G * a * x / R**3, -G * a * Y / R**3, -G * b * x / R**3, -G * b * Y / R**3, rho])
        return o
PH = (np.arange(8) + .5) / 8 * math.pi
def lump(X, Y, x, y, b): z = np.stack([(X - x)**2 + (Y - y * np.cos(p))**2 + (y * np.sin(p))**2 + b * b for p in (PH if y else PH[:1])]); return np.array([-G * (z**-.5).mean(0), -G * (X - x) * (z**-1.5).mean(0), 3 * b * b / (4 * math.pi) * (z**-2.5).mean(0)])      # potential, pull along x, density of one Msun, spread round the axis
class Rays:
    def __init__(s, P, top, nr=900, nm=240): s.P = P; s.r = np.geomspace(.3, top, nr); s.u, s.w = np.polynomial.legendre.leggauss(nm); s.dl = math.log(s.r[1] / s.r[0]); s.X, s.Y = s.r[:, None] * s.u, s.r[:, None] * np.sqrt(1 - s.u**2); s.q = P(s.X, s.Y); s.dV = 2 * math.pi * s.r[:, None]**3 * s.dl * s.w; s.ax = np.geomspace(.02, 1, 3000) * top; s.on = [P(k * s.ax, 0 * s.ax)[0] for k in (1, -1)]
    def upto(s, f, re):
        """sum of f dV out to re on each ray, trapezium, end piece by a straight line"""
        k = np.vstack([np.zeros(len(s.u)), np.cumsum((f[1:] * s.r[1:, None]**3 + f[:-1] * s.r[:-1, None]**3) / 2 * s.dl, 0)]); i = np.clip((np.log(re / s.r[0]) / s.dl).astype(int), 0, len(s.r) - 2); v = np.log(re / s.r[i]) / s.dl; j = range(len(s.u)); g = f * s.r[:, None]**3; return float((2 * math.pi * s.w * (k[i, j] + s.dl * v * (g[i, j] * (1 - v / 2) + g[i + 1, j] * v / 2))).sum())
    def surface(s, F, add=None, m=0.):
        """edge on each ray, mean pull, neck; add = (potential, pull, density) of a lump of one Msun on the rays and its potential on the axis"""
        N0, gx, rho = s.q[0], s.q[1] + s.q[3], s.q[5]; on = s.on
        if m: N0, gx, rho = N0 + m * add[0], gx + m * add[1], rho + m * add[2]; on = [a + m * b for a, b in zip(on, add[3])]
        def top(y): i = int(np.argmax(y)); i = min(max(i, 1), len(y) - 2); q = np.polyfit(np.log(s.ax[i - 1:i + 2] / s.ax[i]), y[i - 1:i + 2], 2); z = -q[1] / 2 / q[0]; return float(np.polyval(q, z)), s.ax[i] * math.exp(z)
        for it in range(80):
            a, b = top(on[0] + F * s.ax), top(on[1] - F * s.ax); Nc, neck = (a[0], a[1]) if a[0] < b[0] else (b[0], -b[1]); N = N0 + F * s.X - Nc; k = np.argmax(N >= 0, 0); k = np.where((N >= 0).any(0), k, len(s.r) - 1).clip(1); j = range(len(s.u)); y0, y1 = N[k - 1, j], N[k, j]; re = s.r[k - 1] * np.exp(s.dl * np.clip(-y0 / (y1 - y0), 0, 1)); new = s.upto(rho * gx, re) / s.upto(rho, re); d = abs(new - F) / abs(F); F = new if d < 1e-3 else .5 * (F + new)
            if d < 1e-10: break
        return F, neck, re, Nc
def heat(mc, D): r = np.geomspace(D, 6000, 500); m = mc(r); rho = np.gradient(m[0], r) / r**2; return float(np.trapz(rho * G * (m[0] + m[1]) / r**2, r) / rho[0])
def still(f, x, D, cl=14.25, free=True, bodies=None, ns=360, nm=64, lmax=40, edge=None, places=True):
    a0 = A0[f]; g = Z.Light(f, x, 1); c = Z.Heavy(cl); mg, mc = bodies or (lambda r: g.m(r, None), lambda r: c.m(np.maximum(r, 1.))); P = Pair(mg, mc, D); F0 = G * float(sum(mc(np.array([D])))[0]) / D**2; S = Rays(P, .6 * D); neck = S.surface(F0)[1]; S = Rays(P, 1.25 * abs(neck)); F, neck, re, Nc = S.surface(F0); M = S.upto(S.q[5], re); assert math.log10(M) < C.LO, 'the step is reached inside'; Fk = [S.upto(S.q[5] * S.q[k], re) / M for k in (1, 3)]
    sh = shells(min(2.6 * abs(neck), .8 * D), ns, nm, lmax); th = np.arccos(S.u)[::-1]; lit = np.hypot(sh.sx, sh.sy) < np.interp(np.arccos(np.clip(sh.sx / np.hypot(sh.sx, sh.sy), -1, 1)), th, re[::-1]); h = lit.mean((2, 3)); q = P(sh.X, sh.Y); E = Fk if free else [0., 0.]; nb, nc = (q[1] - E[0], q[2]), (q[3] - E[1], q[4]); gc = T.polar(sh, nc); gN = [a + b for a, b in zip(T.polar(sh, nb), gc)]; B = sh.mixed(gN, gc, h, a0)
    RR = np.array([Z.SIZE[x], 10., 20., 30.]); A = gN[0] + B[0]; got = np.interp(np.log(RR), np.log(sh.r), -(A * sh.w).sum(1) / 2); z = np.array([.94, 1.06]); si = np.sqrt(1 - S.u**2); px, py = (re * S.u)[:, None] * z, (re * si)[:, None] * z; v = P(px, py); bx, by = sh.at(B, px, py); v0 = P(re * S.u, re * si); nx, ny = -(v0[1] + v0[3] - F), -(v0[2] + v0[4]); n = np.maximum(np.hypot(nx, ny), 1e-9); nx, ny = (nx / n)[:, None], (ny / n)[:, None]; dot = lambda a, b: (a * nx + b * ny, -a * ny + b * nx)
    An, At = dot(v[1] + v[3] - sum(E) + bx, v[2] + v[4] + by); kn, kt = dot(v[3] - E[1], v[4]); gn = dot(v[1] + v[3] - sum(E), v[2] + v[4])[0]; e = np.ones((len(S.r), 1)) * C.edge_price(At, An, np.array([1., 0.]), gn, kn, kt, a0) / (4 * math.pi * G); R = abs(neck); hot = heat(mc, D); psi = []; cost = lambda re: S.upto(e, re)
    for a, y in C.AT: b = R / 10; add = [*lump(S.X, S.Y, a * R, y * R, b), [lump(k * S.ax, 0 * S.ax, a * R, y * R, b)[0] for k in (1, -1)]]; m = 2e-4 * M; psi.append((cost(S.surface(F, add, m)[2]) - cost(S.surface(F, add, -m)[2])) / 2 / m)
    sl = -((S.q[1] + S.q[3] - F) * S.X + (S.q[2] + S.q[4]) * S.Y) / S.r[:, None]; j = range(len(S.u)); i = np.searchsorted(S.r, re).clip(0, len(S.r) - 1); sl = sl[i, j]; wt = 2 * math.pi * re**2 * S.w * e[i, j] / np.maximum(sl, 1e-3 * np.median(sl)); more = np.array([G * (wt[re < r].sum() * -1 + (wt.sum() if R < r else 0)) / r**2 for r in RR]); zone = edge or g.edge
    return dict(got=got, more=more, share=S.upto(np.ones_like(e), re) / (4 / 3 * math.pi * zone**3), psi=np.array(psi) / hot, Mneck=float(wt.sum()), neck=neck, side=float(np.interp(0., S.u, re)), left=sh.left, lM=math.log10(M), F=F, hot=hot)
def alone(f, x): a0 = A0[f]; g = Z.Light(f, x, 1); RR = np.array([Z.SIZE[x], 10., 20., 30.]); y = G * g.m(RR, None)[0] / RR**2; return y / 2 + np.sqrt(y * y / 4 + a0 * y), g
if __name__ == '__main__' and mine[0] == 'run':
    f, n, r, x = mine[1:4] + [float(mine[4])]; Z.KZ = C.W / n; t = time.time(); o = C.run(f, x, still=still, alone=alone, **C.ROWS[r]); np.savez(C.W / f'ns_two_{f}_{n}_{r}_{x:g}.npz', **o); C.tell('two', f, r, x, o, time.time() - t)
if __name__ == '__main__' and mine[0] == 'test':
    Z.KZ = C.O.OUT = C.W / mine[1]; f = 'canonical'
    for x in (10., 11.):
        g = Z.Light(f, x, 1); sh = shells(2.1 * g.edge, 360, 64, 40); m = g.m(sh.r[:, None] * np.ones_like(sh.X), None); r = sh.r[:, None]; gc = (-G * m[1] / r**2, 0 * m[1]); gN = (-G * (m[0] + m[1]) / r**2, 0 * m[0]); h = (np.hypot(sh.sx, sh.sy) < g.edge).mean((2, 3)); B = sh.mixed(gN, gc, h, A0[f]); a = -((gN[0] + B[0]) * sh.w).sum(1) / 2; RR = (Z.SIZE[x], 10., 20., 30.); print(f'(a) alone, program two, 10^{x:g}: pull over the law\'s at ' + ' '.join(f'{v:g}' for v in RR) + ' kpc: ' + ' '.join(f'{np.interp(np.log(v), np.log(sh.r), a) / w:.4f}' for v, w in zip(RR, alone(f, x)[0])), flush=True)
    for x, D, free in ((10.5, 1000., True), (11., 1500., True), (11., 1500., False)):
        g = C.O.Galaxy(f, x, 'none'); b, c = C.O.Round(g.r, g.mb, g.on), C.O.cluster(f, 14.25); m = lambda B: (lambda r: [B.g(np.asarray(r, float), k) * np.asarray(r, float)**2 / G for k in (0, 1)]); t = time.time(); two = still(f, x, D, free=free, bodies=(m(b), m(c)), edge=g.edge); t2 = time.time(); one = C.still(f, x, D, free=free); d = np.abs(one['psi'] - two['psi']); top = np.abs(two['psi']).max()
        print(f'(b, c) the same bodies in both programs, 10^{x:g} at {D:.0f} kpc, {"free fall" if free else "whole pull"}: neck {one["neck"]:.1f} and {two["neck"]:.1f} kpc, side {one["side"]:.1f} and {two["side"]:.1f}, share {one["share"]:.5f} and {two["share"]:.5f}; pulls one over two ' + ' '.join(f'{u / v:.3f}' for u, v in zip(one['got'], two['got'])) + f'; push over the heat, greatest {np.abs(one["psi"]).max():.3f} and {top:.3f}, worst apart {d.max():.3f} = {100 * d.max() / top:.0f} per cent of it; neck mass {one["Mneck"]:+.2e} and {two["Mneck"]:+.2e} [{t2 - t:.0f} s]', flush=True)
        print('      place (ways to the neck): one, two: ' + '; '.join(f'({a:.2f},{y:.2f}) {u:+.3f} {v:+.3f}' for (a, y), u, v in zip(C.AT, one['psi'], two['psi'])))
