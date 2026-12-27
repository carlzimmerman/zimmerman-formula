"""Program one mended (LINE_SWITCH.md): the clock's places stand still on a grid fixed in the cluster, each with its own switch q; nothing is mixed. The pull comes from fall.py's solver, fed with exact cell averages.
python3 rest_one.py test | dark <mass> <row> | run <canonical|alt> <row> [<log mass> ...]          rows as 'at once', 'tau20', 'tau2', 'tau02', and at-once rows by name"""
import math, os, pathlib, sys, time
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ.setdefault(v, '1')
import numpy as np
H = pathlib.Path(__file__).resolve().parent; mine = sys.argv[1:]; __file__ = str(H / 'fall.py'); T = (H / 'fall.py').read_text(); T = T[:T.index("def fall(f, x,")]
def put(a, b):
    global T
    assert T.count(a) == 1, a; T = T.replace(a, b)
put("c = np.minimum(1, 2 * q); al = s.a0 * np.maximum(2 * q - 1, 1e-5);", "c, al = q if isinstance(q, tuple) else (np.minimum(1, 2 * q), s.a0 * np.maximum(2 * q - 1, 1e-5));")
a = T.index("            row = np.concatenate([i.ravel()"); b = T.index("; ch = np.abs(np.gradient(new - phi"); T = T[:a] + "            B = np.zeros((nr + 1, nx * nr)); B[0] = dia.ravel(); z = -wr.copy(); z[:, -1] = 0; B[1] = z.ravel(); B[nr, :-nr] = -wx[1:-1].ravel(); new = solveh_banded(B, y.ravel(), lower=True, overwrite_ab=True, check_finite=False).reshape(nx, nr)" + T[b:]      # the same equations, a faster solver for them
T = T.replace("from scipy.sparse.linalg import splu", "from scipy.sparse.linalg import splu\nfrom scipy.linalg import solveh_banded"); exec(compile(T, str(H / 'fall.py'), 'exec')); __file__ = str(H / 'rest_one.py')
RUNS = {'at once': dict(tau=0.), 'tau20': dict(tau=.02), 'tau2': dict(tau=.002), 'tau02': dict(tau=.0002)}
RUNS.update({k: dict(tau=0., **v) for k, v in {'kick 200': dict(vk=200.), 'kick 350': dict(vk=350.), 'cluster 14': dict(cl=14.), 'cluster 14.5': dict(cl=14.5), 'slow': dict(speed=.7), 'fast': dict(speed=1.4), 'all back': dict(back='all'), 'none back': dict(back='none'), 'finer': dict(step=1., fine=2, nx=200, nr=100)}.items()}); RUNS['tau20 finer'] = dict(tau=.02, step=1., fine=2, nx=200, nr=100)
class Places:
    """places at rest: position p along the way (the galaxy starts at 0 and moves to +4000), distance R from the way"""
    def __init__(s, sky, x, edge, fine=1, long=4000.):
        s.k = sky; s.L = sky.xf[-1]; s.h = min(1., RE[x] / 5) / fine; s.p = np.arange(-s.L - 10, long + s.L + 10, s.h) + s.h / 2; s.q = ((s.p[:, None]**2 + sky.R[None]**2) < edge**2).astype(float); s.pf = np.append(s.p - s.h / 2, s.p[-1] + s.h / 2)
    def window(s, at): return slice(np.searchsorted(s.p, at - s.L), np.searchsorted(s.p, at + s.L))
    def cells(s, at):
        """share of the cold pull counted and strength of the law, averaged over the solver's cells"""
        w = s.window(at); lo, hi = max(w.start - 3, 0), min(w.stop + 3, len(s.p)); q = s.q[lo:hi]; f = s.k.xf + at; o = []; j = np.clip(np.searchsorted(s.pf[lo:hi + 1], f, 'right') - 1, 0, hi - lo - 1); u = ((f - s.pf[lo:hi][j]) / s.h)[:, None]
        for y in (np.minimum(1, 2 * q), np.maximum(2 * q - 1, 0)): S = np.concatenate([np.zeros((1, y.shape[1])), np.cumsum(y, 0)]) * s.h; I = (1 - u) * S[j] + u * S[j + 1]; o.append(np.diff(I, axis=0) / np.diff(f)[:, None])
        return o[0], s.k.a0 * np.maximum(o[1], 1e-5)
def lit(on, d, rs, R): m = np.abs(d - R) < .15 * R; h = np.broadcast_to(rs, d.shape)[m]; return float((on[m] * h).sum() / max(h.sum(), 1e-9))
def go(f, x, tau=0., vk=300., cl=14.25, speed=1., back='path', step=2., fine=1, nx=136, nr=68, start=5000., stop=1000., dark=False):
    """dark: no new place may light (known answer a)"""
    t0 = time.time(); g, s, q0, ref = lone(f, x, back, nx, nr); c = cluster(f, cl); eps = 1.5 * MARK * (vk / KMS)**2; P = Places(s, x, g.edge, fine); vz = 4 / 3 * math.pi * g.edge**3; body = g.at(None) if back != 'all' else g.at(0.); s.phi = None; s.__dict__.pop('m', None); s.solve(P.cells(0.), body, c, start, 60, 1e-4)
    D, V, t, gone, n, log, rs = start, 0., 0., None, 0, [], s.R[None]; far = np.hypot(start - P.p[:, None], rs); hc = [c.g(far, m) / far for m in (0, 1)]; Tc = hc[0] + hc[1]; kx, kr = hc[1] * (start - P.p[:, None]), -hc[1] * rs; del far, hc      # the cluster stands still among the places: its pull there once and for all
    area = math.pi * np.diff(s.rf**2); see = list(np.concatenate([np.arange(start - 500, 2000, -500.), np.arange(2000., stop - 1, -50.)]))
    while D > stop:
        dt = min(.02, step / max(speed * V, 1)); V += dt * float(c.g(np.array(D), 0) + c.g(np.array(D), 1)); D -= speed * V * dt; t += dt; n += 1; at = start - D; w = P.window(at); X = (P.p[w] - at)[:, None]; q = P.q[w]
        if gone is not None and n % max(int(30 / step), 1) == 0: body = g.at(t - gone)
        d = np.hypot(X, rs); g0, g1 = body.g(d, 0) / d, body.g(d, 1) / d; k = kx[w] - g1 * X, kr[w] - g1 * rs; T_ = np.maximum(g0 + g1, Tc[w]); pay = eps * np.clip((T_ / MARK - .9) / .2, 0, 1); g2 = k[0]**2 + k[1]**2; i = np.clip(np.searchsorted(s.x, X[:, 0]) - 1, 0, s.nx - 2); u = np.clip((X[:, 0] - s.x[i]) / (s.x[i + 1] - s.x[i]), 0, 1)[:, None]
        for turn in range(2 if tau < .01 else 1):      # a quick switch answers within the step: solve, light, solve, light
            Ax, Ar = s.solve(P.cells(at), body, c, D, 1); Ag = ((1 - u) * Ax[i] + u * Ax[i + 1]) * k[0] + ((1 - u) * Ar[i] + u * Ar[i + 1]) * k[1]; co = np.minimum(1, 2 * q); up = q > .5
            if not dark: up = up | (pay > Ag - .5 * (1 - co) * g2)
            up = up & (4 / C**2 * co * Ag < 1.3 * MU2); q = up.astype(float) if tau == 0 else q + (up - q) * (1 - math.exp(-dt / tau * (1 if tau >= .01 else .5)))
        P.q[w] = q; on = q > .5; near = ((on & (d < g.edge)) * area).sum() * P.h / vz
        if gone is None and near < .5: gone = t
        if see and D <= see[0]:
            see.pop(0); r1 = lambda m: float(d[m & on].max()) if (m & on).any() else 0.; log.append([D, t, V * speed * KMS, near, ((on & (X > 0)) * area).sum() * P.h / vz, r1(X > .7 * d), r1(rs * np.ones_like(X) > .7 * d), *[math.log10(max(s.inward(R), 1e-9) / z) for R, z in zip(RAD(x), ref)], *[lit(on, d, rs, R) for R in RAD(x)], t - gone if gone is not None else -1, s.left])
    log = np.array(log); z = start - P.p; m = (z > 1200) & (z < 2400); per = ((P.q[m] > .5) * area).sum() * P.h / 1200; two = log[log[:, 0] <= 2000.]; share = per * 3 * 2 * EDGE / vz + two[:, 4].max(); return dict(log=log, share=share, n=[share, *two[:, 7:11].mean(0)], lit=two[:, 11:15].mean(0), sec=time.time() - t0, ref=ref, gone=gone)
def tell(f, w, x, o):
    print(f'== {f}, {w}, 10^{x:g} Msun [{o["sec"]:.0f} s]: volume on per galaxy after three crossings {o["share"]:.4f} of its zone; half the zone gone after {o["gone"] if o["gone"] is None else round(o["gone"], 2)} Gyr; pull at the half-light radius, 10, 20, 30 kpc ' + ' '.join(f'{y:+.3f}' for y in o['n'][1:]) + '; share lit there ' + ' '.join(f'{y:.2f}' for y in o['lit']))
    for l in o['log'][[0, 1, 2, 3, 4, 5, 6, 11, 16, 21, 25]] if len(o['log']) > 25 else o['log'][::3]: print('   ' + f'{l[0]:5.0f} kpc {l[1]:5.2f} Gyr {l[2]:5.0f} km/s | zone lit {l[3]:.3f}, ahead {l[4]:.3f} | lit out to in front {l[5]:4.0f}, at the side {l[6]:4.0f} | dex ' + ' '.join(f'{y:+.3f}' for y in l[7:11]) + ' | lit ' + ' '.join(f'{y:.2f}' for y in l[11:15]) + f' | left {l[-1]:.1e}')
    sys.stdout.flush()
if __name__ == '__main__' and mine and mine[0] == 'run':
    f, w = mine[1:3]
    for x in [float(y) for y in mine[3:]] or list(RE): o = go(f, x, **RUNS[w]); tell(f, w, x, o); np.savez(OUT / f'rest1_{f}_{w.replace(" ", "_")}_{x:g}.npz', log=o['log'], n=o['n'], lit=o['lit'])
class Even:
    """an even pull towards +x: ordinary part and cold part (known answer d)"""
    def __init__(s, gb, gc): s.v = gb, gc
if __name__ == '__main__' and mine and mine[0] == 'dark':      # known answer a, one mass and switch at a time
    for x in [float(mine[1])]:
        for w in [mine[2]]: o = go('canonical', x, dark=True, **RUNS[w]); print(f'(a) nothing may light, {w}, 10^{x:g}: zone still lit at 4500, 4000, 3000, 2000 kpc ' + ' '.join(f'{o["log"][i][3]:.3f}' for i in (0, 1, 3, 5)) + '; right: ' + ' '.join(f'{max(1 - 1.5 * v + .5 * v**3, 0) if v < 1 else 0:.3f}' for v in [(5000 - o['log'][i][0]) / 2 / lone_edge for lone_edge in [Galaxy('canonical', x, 'path').edge] for i in (0, 1, 3, 5)]), flush=True)
if __name__ == '__main__' and mine and mine[0] == 'test':
    law = lambda g, a: g / 2 + np.sqrt(g * g / 4 + a * g); a = A0['canonical']
    for x in (10., 11.):
        g, s, q, ref = lone('canonical', x); b = g.at(None); P = Places(s, x, g.edge); s.phi = None; s.__dict__.pop('m', None); s.solve(P.cells(0.), b, None, 0, 80, 1e-5); R = np.array([*RAD(x), 60., 100., .8 * g.edge, 1.3 * g.edge]); want = [law(b.g(np.array(r), 0), a) if r < g.edge else b.g(np.array(r), 0) + b.g(np.array(r), 1) for r in R]; print(f'(b) alone, 10^{x:g}: pull over what it should be at ' + ' '.join(f'{r:.0f}' for r in R) + ' kpc: ' + ' '.join(f'{s.inward(r) / w:.3f}' for r, w in zip(R, want)))
        c = cluster('canonical', 14.25); s.phi = None; s.__dict__.pop('m', None); s.solve(q * 0, b, c, 2000., 40, 1e-5); (gb, gc) = s.pulls(s.X, s.P, b, c, 2000.); k = np.hypot(s.X, s.P) < .8 * s.xf[-1]; e = np.hypot(s.Ax - gb[0] - gc[0], s.Ar - gb[1] - gc[1]) / np.hypot(gb[0] + gc[0], gb[1] + gc[1]); print(f'(c) law off, cluster at 2 Mpc: pull against ordinary gravity\'s, middle and worst tenth of places: {np.median(e[k]):.4f}, {np.quantile(e[k], .9):.4f}')
    for E, sh, L, nx, rb in ((.1, .84, 500., 136, 150.), (.1, .84, 500., 272, 150.), (.1, .84, 1000., 272, 150.), (.1, .84, 500., 544, 150.), (.5, .84, 500., 136, 150.), (1., .5, 500., 136, 150.)):      # (d) no galaxy: the pulls and the edge values are even ones
        s = Sky(L, a, nx, nx // 2); gb, gc = E * a * (1 - sh), E * a * sh; one = lambda x, p: np.ones(np.broadcast(x, p).shape); s.pulls = lambda x, p, gal, cl, D: [[gb * one(x, p), 0 * one(x, p)], [gc * one(x, p), 0 * one(x, p)]]; even = lambda x, p: -(gb + gc) * x * one(x, p); P = Places(s, 11., rb, 2, long=10.); s.phi = even(s.X, s.P)
        code = T[T.index("    def solve(s, q, gal"):T.index("    def inward(s, R):")]; old = "P = lambda x, p: gal.pot(np.hypot(x, p)) + (cl.pot(np.hypot(D - x, p)) if cl is not None else 0);"; assert code.count(old) == 1; ns = dict(globals(), EVEN=even); exec(compile('class Q:\n' + code.replace(old, "P = EVEN;"), 'even', 'exec'), ns); ns['Q'].solve(s, P.cells(0.), None, None, 0, 200, 1e-7); mid = np.hypot(s.X, s.P) < .6 * rb; A = s.Ax[mid].mean(); lo, hi = 0., 10 * a
        for _ in range(200): z = (lo + hi) / 2; m = z / (a + z); lo, hi = (z, hi) if z < (3 * (gb + gc) - gc) / (2 + m) else (lo, z)
        print(f'(d) lit ball in an even pull of {E:g} a0, cold share {sh:g}, box {L / rb:.1f} balls, {nx} cells: pull inside {A / a:.4f} a0 (spread {s.Ax[mid].std() / a:.4f}, sideways {np.abs(s.Ar[mid]).max() / a:.4f}), exact {z / a:.4f}: ratio {A / z:.4f}', flush=True)
