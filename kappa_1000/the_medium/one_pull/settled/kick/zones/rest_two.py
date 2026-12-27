"""Program two for LINE_SWITCH.md: places at rest, and the pull solved for on round shells about the galaxy with Legendre polynomials; no matrix, no grid that fall.py knows.
A = g_N + B, B = the part without curl of S = (1 - mu) A - c g_c, mu = A/(a + A). Each l has its own Green's function in r; repeated until A stands (Anderson's mixing). Cluster, galaxy and rule: second_zones.py's.
python3 rest_two.py test | dark <mass> <row> | run <canonical|alt> <row> [<log mass> ...]"""
import os, pathlib, sys, time
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ.setdefault(v, '1')
import numpy as np
from numpy.polynomial.legendre import leggauss
import second_zones as Z
from second_zones import G, KM, A0, h0, MARK, SIZE, SP
RUNS = {'at once': dict(tau=0.), 'tau20': dict(tau=.02), 'tau2': dict(tau=.002), 'tau02': dict(tau=.0002)}
RUNS.update({k: dict(tau=0., **v) for k, v in {'kick 200': dict(v=200.), 'kick 350': dict(v=350.), 'cluster 14': dict(cl=14.), 'cluster 14.5': dict(cl=14.5), 'slow': dict(pace=.7), 'fast': dict(pace=1.4), 'all back': dict(back=2), 'none back': dict(back=0), 'finer': dict(step=1., fine=2, ns=220, nm=72, lmax=48)}.items()}); RUNS['tau20 finer'] = dict(tau=.02, step=1., fine=2, ns=220, nm=72, lmax=48)
class Shells:
    def __init__(s, r0, r1, ns=140, nm=44, lmax=30):
        s.r = np.geomspace(r0, r1, ns); s.h = np.log(s.r[1] / s.r[0]); s.u, s.w = leggauss(nm); s.th = np.arccos(s.u); s.sn = np.sin(s.th); l = np.arange(lmax + 1); P = np.zeros((lmax + 1, nm)); dP = np.zeros_like(P); P[0] = 1; P[1] = s.u; dP[1] = 1
        for n in range(2, lmax + 1): P[n] = ((2 * n - 1) * s.u * P[n - 1] - (n - 1) * P[n - 2]) / n; dP[n] = dP[n - 2] + (2 * n - 1) * P[n - 1]
        s.P, s.Q, s.l = P, -s.sn * dP, l; s.sig = np.where(l > 0, np.sinc(l / (lmax + 1.)), 1.)      # soft end of the series, so that edges do not ring
        def wt(k):
            k = np.asarray(k, float); E = np.exp(-k * s.h); small = np.abs(k) < 1e-9; kk = np.where(small, 1, k); w0 = np.where(small, s.h / 2, (1 - E * (1 + kk * s.h)) / (kk**2 * s.h)); return E, w0, np.where(small, s.h / 2, (1 - E) / kk - w0)
        s.up, s.dn = wt(l + 2), wt(np.maximum(l - 1, 0)); i = np.arange(ns); far = i[:, None] - i[None]      # Green's functions as tables: K1 sums from the centre out to r, K2 from r outward; the source is a straight line between shells
        def tab(E, w0, w1, far): K = np.where(far >= 0, E[:, None, None]**np.maximum(far, 0), 0) * w1[:, None, None]; K[:, :, :] += np.where(far >= 1, E[:, None, None]**np.maximum(far - 1, 0), 0) * w0[:, None, None]; return K
        s.K1, s.K2 = tab(*s.up, far), tab(*s.dn, -far); s.K1[:, :, 0] = np.exp(-(l + 2)[:, None] * s.h * i) * (1 / (l + 2) + 0 * i[None].T).T + np.where(i >= 1, np.exp(-(l + 2)[:, None] * s.h * np.maximum(i - 1, 0)), 0) * s.up[1][:, None]; s.K2[:, :, -1] = np.where(i <= ns - 2, np.exp(-np.maximum(l - 1, 0)[:, None] * s.h * np.maximum(ns - 2 - i, 0)), 0) * s.dn[1][:, None]; s.K2[:, -1, -1] = 0; s.X, s.Y = s.r[:, None] * s.u, s.r[:, None] * s.sn
        t = np.append(np.append(np.pi, (s.th[1:] + s.th[:-1]) / 2), 0.); f = np.array([-1 / 3, 0, 1 / 3]); rr = s.r[:, None] * np.exp(f * s.h); tt = (t[:-1] + t[1:])[:, None] / 2 + f * (t[:-1] - t[1:])[:, None]; s.sx = rr[:, None, :, None] * np.cos(tt)[None, :, None, :]; s.sy = rr[:, None, :, None] * np.sin(tt)[None, :, None, :]
    def free(s, Sr, St):
        """the part of S without curl, as (radial, along theta)"""
        a, b = (Sr * s.w) @ s.P.T, (St * s.w) @ s.Q.T; f1, f2 = s.l * a + b, b - (s.l + 1) * a; J1, J2 = [np.matmul(K, f.T[:, :, None])[:, :, 0].T for K, f in ((s.K1, f1), (s.K2, f2))]
        return (((2 * s.l + 1) * a - (s.l + 1) * J1 + s.l * J2) / 2 * s.sig) @ s.P, ((J1 + J2) / 2 * s.sig) @ s.Q
    def solve(s, gN, gc, c, al, B, tol, turns=60, a0=1., deep=5):
        """B from the last answer on; c = share of the cold pull counted, al = strength of the law"""
        F, X = [], []; n = 0
        while True:
            A = gN[0] + B[0], gN[1] + B[1]; m = al / (al + np.hypot(*A) + 1e-30); N = np.array(s.free(m * A[0] - c * gc[0], m * A[1] - c * gc[1])); f = N - B; n += 1; e = np.abs(f).max() / a0
            if e < tol or n >= turns: s.turns, s.left = n, e; return N
            F.append(f.ravel()); X.append(B.ravel()); F, X = F[-deep:], X[-deep:]
            if len(F) > 1:
                dF = np.array([F[-1] - y for y in F[:-1]]); dX = np.array([X[-1] - y for y in X[:-1]]); M = dF @ dF.T; g = np.linalg.solve(M + 1e-10 * np.trace(M) * np.eye(len(M)), dF @ F[-1]); B = (X[-1] + F[-1] - g @ (dX + dF)).reshape(B.shape)
            else: B = N
    def at(s, B, x, y):
        """B at places (x, y) about the galaxy, as pull along x and away from the axis"""
        d = np.maximum(np.hypot(x, y), 1e-6); i = (np.log(np.clip(d, s.r[0], s.r[-1] * .999999)) - np.log(s.r[0])) / s.h; j = np.interp(np.arccos(np.clip(x / d, -1, 1)), s.th[::-1], np.arange(len(s.th))[::-1]); i0, j0 = np.minimum(i.astype(int), len(s.r) - 2), np.minimum(j.astype(int), len(s.th) - 2); u, v = i - i0, j - j0; f = lambda z: (1 - u) * ((1 - v) * z[i0, j0] + v * z[i0, j0 + 1]) + u * ((1 - v) * z[i0 + 1, j0] + v * z[i0 + 1, j0 + 1]); a, b = f(B[0]), f(B[1]); co, si = x / d, y / d; return a * co - b * si, a * si + b * co
class Rest:
    """places at rest: along the way every hx kpc, away from it in rows that widen outward"""
    def __init__(s, x, edge, reach, fine=1, long=4000.): s.hx = min(1.3, SIZE[x] / 4) / fine; s.p = np.arange(-reach - 5, long + reach + 5, s.hx); n = 80 * fine; e = reach * np.expm1(4.2 * np.arange(n + 1) / n) / np.expm1(4.2); s.y = (e[1:] + e[:-1]) / 2; s.ring = np.pi * np.diff(e**2); s.e = e; s.q = (np.hypot(s.p[:, None], s.y) < edge) * 1.
    def seen(s, sh, at, a0):
        """share counted and strength of the law at the shells' nodes, each the mean of nine spots in its cell"""
        i = np.clip(np.rint((sh.sx + at - s.p[0]) / s.hx).astype(int), 0, len(s.p) - 1); j = np.clip(np.searchsorted(s.e, sh.sy, 'right') - 1, 0, len(s.y) - 1); q = np.where(sh.sy < s.e[-1], s.q[i, j], 0); return np.clip(2 * q, 0, 1).mean((2, 3)), a0 * np.clip(2 * q - 1, 0, 1).mean((2, 3))
def pulls(g, c, since, x, y, D):
    """ordinary and cold pull at (x, y) about the galaxy, cluster at +D; each along x and away from the axis; tide"""
    r = np.maximum(np.hypot(x, y), 1e-3); X = D - x; R = np.maximum(np.hypot(X, y), 1.); m, M = g.m(r, since), (c.m(R) if c is not None else (0, 0)); return [(-G * m[i] * x / r**3 + G * M[i] * X / R**3, -G * m[i] * y / r**3 - G * M[i] * y / R**3) for i in (0, 1)], np.maximum(G * sum(m) / r**3, G * sum(M) / R**3)
def polar(sh, v): co, si = sh.u, sh.sn; return v[0] * co + v[1] * si, -v[0] * si + v[1] * co
def go(f, x, tau=0., v=300., cl=14.25, back=1, pace=1., step=2., fine=1, ns=140, nm=44, lmax=30, stop=1000., dark=False, start=5000.):
    t0 = time.time(); a0 = A0[f]; g, c = Z.Light(f, x, back), Z.Heavy(cl); reach = 2.1 * g.edge; sh = Shells(.6, reach, ns, nm, lmax); P = Rest(x, g.edge, reach, fine); eps = 1.5 * MARK * (v * KM)**2; D, V, t, gone, n, B, log = start, 0., 0., None, 0, np.zeros((2, ns, nm)), []; vz = 4 / 3 * np.pi * g.edge**3; RR = np.array([SIZE[x], 10., 20., 30.]); ref = []
    for r in RR: y, z = [G * m / r**2 for m in g.m(r, None)]; ref.append(y / 2 + np.sqrt(y * y / 4 + a0 * y))
    see = [4500., 4000., 3500., 3000., 2500.] + list(np.arange(2000., stop - 1, -50.)); used = 0; since = None if back != 2 else 0.; XC = start - P.p[:, None]; RC = np.maximum(np.hypot(XC, P.y), 1.); C3 = [G * M / RC**3 for M in c.m(RC)]; Tc, KX, KY = C3[0] + C3[1], C3[1] * XC, -C3[1] * P.y; BX, BY = C3[0] * XC, -C3[0] * P.y; del RC, C3      # the cluster stands still among the places: its pull there once and for all
    while D > stop:
        acc = lambda z: G * sum(c.m(z)) / z**2; dt = min(.015, step / max(pace * V, 1)); V += acc(D) * dt / 2; D -= pace * V * dt; V += acc(D) * dt / 2; t += dt; n += 1; at = start - D; w = slice(np.searchsorted(P.p, at - reach), np.searchsorted(P.p, at + reach)); X, Y = P.p[w][:, None] - at, P.y[None]
        if gone is not None: since = t - gone
        (nb, nc), _ = pulls(g, c, since, sh.X, sh.Y, D); gc = polar(sh, nc); gN = [a + b for a, b in zip(polar(sh, nb), gc)]; r3 = np.maximum(np.hypot(X, Y), 1e-3); m0, m1 = [G * z / r3**3 for z in g.m(r3, since)]; b, k = (BX[w] - m0 * X, BY[w] - m0 * Y), (KX[w] - m1 * X, KY[w] - m1 * Y); T = np.maximum(m0 + m1, Tc[w]); pay = eps * np.clip((T / MARK - .9) / .2, 0, 1); g2 = k[0]**2 + k[1]**2; q = P.q[w]; XX, YY = np.broadcast_to(X, q.shape), np.broadcast_to(Y, q.shape); kk = np.sqrt(g2); A0k = (b[0] + k[0]) * k[0] + (b[1] + k[1]) * k[1]; ir = np.minimum((np.log(np.clip(r3, sh.r[0], sh.r[-1] * .999999) / sh.r[0]) / sh.h).astype(int), ns - 2)      # places that cannot light whatever B's direction (its largest size on that shell and the next) are not looked at again
        for turn in range(2 if tau < .01 else 1):
            B = sh.solve(gN, gc, *P.seen(sh, at, a0), B, 2e-3 if n > 1 else 1e-4, 12 if n > 1 else 300, a0); used += sh.turns; Bm = np.hypot(*B).max(1); Bm = np.maximum(Bm, np.append(Bm[1:], Bm[-1])); low = A0k - Bm[ir] * kk; must = (q > 0) | (low <= pay + .5 * g2); bx, by = sh.at(B, XX[must], YY[must]); Ag = np.full(q.shape, 1e30); Ag[must] = A0k[must] + bx * k[0][must] + by * k[1][must]; co = np.clip(2 * q, 0, 1); go_ = q > .5
            if not dark: go_ = go_ | (pay > Ag - .5 * (1 - co) * g2)
            go_ &= (4 / SP**2 * co * Ag < .13 * h0**2) | (co == 0); q = go_ * 1. if tau == 0 else np.where(go_, 1 - (1 - q) * np.exp(-dt / tau * (1 if tau >= .01 else .5)), q * np.exp(-dt / tau * (1 if tau >= .01 else .5))); P.q[w] = q
        on = q > .5; d = np.hypot(X, Y); near = ((on & (d < g.edge)) * P.ring).sum() * P.hx / vz
        if gone is None and near < .5: gone = t
        if see and D <= see[0]:
            see.pop(0); m = -((gN[0] + B[0]) * sh.w).sum(1) / 2; got = np.exp(np.interp(np.log(RR), np.log(sh.r), np.log(np.maximum(m * sh.r, 1e-9)))) / RR; lit = [float((on * P.ring)[np.abs(d - R) < .15 * R].sum() / np.broadcast_to(P.ring, d.shape)[np.abs(d - R) < .15 * R].sum()) for R in RR]; log.append([D, t, V * pace / KM, near, ((on & (X > 0)) * P.ring).sum() * P.hx / vz, *np.log10(got / np.array(ref)), *lit, used / n, sh.left])
    log = np.array(log); z = start - P.p; m = (z > 1200) & (z < c.r2); per = ((P.q[m] > .5) * P.ring).sum() * P.hx / (c.r2 - 1200); two = log[log[:, 0] <= 2000.] if stop < 2000 else log; share = per * 6 * c.r2 / vz + two[:, 4].max(); return dict(log=log, share=share, n=[share, *two[:, 5:9].mean(0)], lit=two[:, 9:13].mean(0), sec=time.time() - t0, gone=gone, edge=g.edge)
def tell(f, w, x, o):
    print(f'== {f}, {w}, 10^{x:g} Msun [{o["sec"]:.0f} s]: volume on per galaxy after three crossings {o["share"]:.4f} of its zone; half the zone gone after {o["gone"] if o["gone"] is None else round(o["gone"], 2)} Gyr; pull at the half-light radius, 10, 20, 30 kpc ' + ' '.join(f'{y:+.3f}' for y in o['n'][1:]) + '; share lit there ' + ' '.join(f'{y:.2f}' for y in o['lit']))
    for l in o['log'][[0, 1, 2, 3, 4, 5, 10, 15, 20, 24]] if len(o['log']) > 24 else o['log']: print('   ' + f'{l[0]:5.0f} kpc {l[1]:5.2f} Gyr {l[2]:5.0f} km/s | zone lit {l[3]:.3f}, ahead {l[4]:.3f} | dex ' + ' '.join(f'{y:+.3f}' for y in l[5:9]) + ' | lit ' + ' '.join(f'{y:.2f}' for y in l[9:13]) + f' | turns {l[13]:.1f}, left {l[14]:.1e}')
    sys.stdout.flush()
if __name__ == '__main__' and sys.argv[1] == 'run':
    f, w = sys.argv[2:4]; OUT = Z.KZ
    for x in [float(y) for y in sys.argv[4:]] or list(SIZE): o = go(f, x, **RUNS[w]); tell(f, w, x, o); np.savez(OUT / f'rest2_{f}_{w.replace(" ", "_")}_{x:g}.npz', log=o['log'], n=o['n'], lit=o['lit'])
if __name__ == '__main__' and sys.argv[1] == 'dark':
    x, w = float(sys.argv[2]), sys.argv[3]; o = go('canonical', x, dark=True, stop=3000., **RUNS[w]); y = (5000 - o['log'][:, 0]) / 2 / o['edge']; print(f'(a) nothing may light, {w}, 10^{x:g}: zone still lit ' + ' '.join(f'{l[3]:.3f}' for l in o['log'][[0, 1, 3]]) + '; right ' + ' '.join(f'{1 - 1.5 * v + .5 * v**3 if v < 1 else 0:.3f}' for v in y[[0, 1, 3]]))
if __name__ == '__main__' and sys.argv[1] == 'test':
    a0 = A0['canonical']; law = lambda y: y / 2 + np.sqrt(y * y / 4 + a0 * y)
    for x in (10., 11.):
        g = Z.Light('canonical', x, 1); sh = Shells(.6, 2.1 * g.edge); P = Rest(x, g.edge, 2.1 * g.edge); (nb, nc), _ = pulls(g, None, None, sh.X, sh.Y, 0.); gc = polar(sh, nc); gN = [a + b for a, b in zip(polar(sh, nb), gc)]; B = sh.solve(gN, gc, *P.seen(sh, 0., a0), np.zeros((2, 140, 44)), 1e-5, 500, a0); m = -((gN[0] + B[0]) * sh.w).sum(1) / 2; R = np.array([SIZE[x], 10., 20., 30., 60., 100., .8 * g.edge, 1.3 * g.edge]); want = [law(G * g.m(r, None)[0] / r**2) if r < g.edge else G * sum(g.m(r, None)) / r**2 for r in R]; print(f'(b) alone, 10^{x:g}, {sh.turns} turns: pull over what it should be ' + ' '.join(f'{np.interp(np.log(r), np.log(sh.r), m) / y:.3f}' for r, y in zip(R, want)))
    print('(c) law off: B is zero, so the pull is ordinary gravity\'s by construction')
    for E, s_ in ((.1, .84), (.5, .84), (1., .5)):
        for ns, nm, lm in ((140, 44, 30), (220, 72, 48)):
            sh = Shells(.6, 500., ns, nm, lm); P = Rest(11., 150., 500., 2, long=10.); one = np.ones((ns, nm)); gc = polar(sh, (E * a0 * s_ * one, 0 * one)); gN = polar(sh, (E * a0 * one, 0 * one)); B = sh.solve(gN, gc, *P.seen(sh, 0., a0), np.zeros((2, ns, nm)), 1e-6, 800, a0); i = sh.r < 90; Ax = (gN[0] + B[0]) * sh.u - (gN[1] + B[1]) * sh.sn; lo, hi = 0., 10 * a0
            for _ in range(200): z = (lo + hi) / 2; m = z / (a0 + z); lo, hi = (z, hi) if z < (3 - s_) * E * a0 / (2 + m) else (lo, z)
            print(f'(d) lit ball in an even pull of {E:g} a0, cold share {s_:g}, {ns} shells, {sh.turns} turns: inside {Ax[i].mean() / a0:.4f} (spread {Ax[i].std() / a0:.4f}), exact {z / a0:.4f}: ratio {Ax[i].mean() / z:.4f}', flush=True)
