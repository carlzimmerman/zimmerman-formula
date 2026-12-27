"""A galaxy with its settled zone falls into a cluster (LINE_ZONES.md, program one).
python3 fall.py test | run <canonical|alt> <row> [<log mass> ...] | sum
Galaxy at the origin, cluster centre at +D on the x axis. Clock elements stand still in the cluster, so they stream past the galaxy towards -x; each carries q. The pull A comes from one potential: div[mu(A/a) A] = div[g_b + (1 - c) g_c], mu = x/(1 + x), a = a0 max(2q - 1, 0.00001), c = min(1, 2q). Units kpc, Gyr, Msun."""
import math, os, pathlib, sys, time
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ.setdefault(v, '1')
import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu
H = pathlib.Path(__file__).resolve().parent; EXT = H.parents[5] / '_external_data'; OUT = EXT / 'kick_zones'
G, KMS, C = 4.49850e-6, .977792, 3.06601e5; ACC = 3.0857e19 / 3.15576e16**2; A0 = {'canonical': 9.3603e-11 / ACC, 'alt': 1.1312e-10 / ACC}
H0 = .674 * .1022712; MARK = 100 * .315 * H0**2; MU2 = .1 * H0**2; RE = {10.: 2.5, 10.5: 3.5, 11.: 6.5, 11.5: 12.5}; TAU = .02; EDGE = 2400.
ROWS = {'main': {}, 'kick200': dict(vk=200.), 'kick350': dict(vk=350.), 'cl14': dict(cl=14.), 'cl145': dict(cl=14.5), 'slow': dict(speed=.7), 'fast': dict(speed=1.4), 'hard': dict(hard=True), 'noback': dict(back='none'), 'allback': dict(back='all'), 'nostrain': dict(strain=False), 'carried': dict(carried=True), 'quick': dict(tau=.002), 'quicker': dict(tau=.0002, step=3.), 'finer': dict(step=3., nx=200, nr=100)}      # the last three were added after the first run and have no vote
class Round:
    """a round body: mass inside r, ordinary and cold; pull and potential"""
    def __init__(s, r, mb, mc): s.r = r; s.lr = np.log(r); s.m = [np.maximum(mb, 1e-30), np.maximum(mc, 1e-30)]
    def g(s, d, k): m = np.interp(np.log(np.maximum(d, 1e-3)), s.lr, s.m[k]); m = np.where(d < s.r[0], s.m[k][0] * (d / s.r[0])**3, m); return G * m / np.maximum(d, 1e-3)**2
    def pot(s, d):
        if not hasattr(s, 'p'): x = np.geomspace(s.r[0], s.r[-1], 4000); f = s.g(x, 0) + s.g(x, 1); p = np.concatenate([[0], np.cumsum((f[1:] + f[:-1]) / 2 * np.diff(x))]); s.p = x, p - p[-1] - f[-1] * x[-1]
        return np.interp(d, *s.p)
def cluster(f, x):
    q = np.load(EXT / 'kick_clusters' / f'{f}_usual_0.npz')[f'{x:.2f} 0.2']; r = np.geomspace(5, 20000, 400); m = [np.interp(r, q[:, 0], np.maximum.accumulate(q[:, k] * q[:, 0]**2 / G)) for k in (1, 2)]; m = [np.exp(np.convolve(np.pad(np.log(y + 1e6), 8, 'edge'), np.ones(17) / 17, 'valid')) for y in m]; return Round(r, *m)      # smoothed over a third of an e-fold: one lump of 500 shells is spiky
class Galaxy:
    def __init__(s, f, x, back):
        z = np.load(OUT / f'gal_{f}.npz'); s.r = z['r']; M = 10**x; a = RE[x] / 1.8153; k = f'{x:g} 300'; stars = M * s.r**2 / (s.r + a)**2; s.mb = stars + np.maximum(z[k][0] - M, 0); s.on = z[k][1]; s.off = z[f'{x:g} 0'][1]; s.edge = float(z[k + ' edge']); w = np.load(OUT / f'refill_{f}.npz'); s.t, s.c = w[f'{x:g} t'], w[f'{x:g} c']; s.back = back
        s.c0 = s.c[np.abs(s.t) < .16].mean(0)
    def at(s, since):
        """round body, so long after half the zone was lost"""
        if since is None or s.back == 'none': return Round(s.r, s.mb, s.on)
        if s.back == 'all': return Round(s.r, s.mb, s.off)
        k = np.abs(s.t - min(since, s.t[-1] - .1)) < .2; return Round(s.r, s.mb, np.maximum(s.on + s.c[k].mean(0) - s.c0, 0) if since < .2 else np.maximum.accumulate(s.c[k].mean(0)))
class Sky:
    """grid, pulls and the solver"""
    def __init__(s, L, a0, nx=136, nr=68, beta=4.5):
        sh = lambda u: L * np.sinh(beta * u) / math.sinh(beta); s.a0 = a0; s.xf = sh(np.linspace(-1, 1, nx + 1)); s.rf = sh(np.linspace(0, 1, nr + 1)); s.x = (s.xf[1:] + s.xf[:-1]) / 2; s.R = (s.rf[1:] + s.rf[:-1]) / 2; s.nx, s.nr = nx, nr
        s.X, s.P = np.meshgrid(s.x, s.R, indexing='ij'); s.V = np.diff(s.xf)[:, None] * (s.rf[1:]**2 - s.rf[:-1]**2)[None] / 2; s.phi = None
        s.xg = np.concatenate([[2 * s.xf[0] - s.x[0]], s.x, [2 * s.xf[-1] - s.x[-1]]]); s.rg = np.concatenate([s.R, [2 * s.rf[-1] - s.R[-1]]]); s.hx = np.diff(s.xg)[:, None]; s.hr = np.diff(s.rg)[None]; s.ax = ((s.rf[1:]**2 - s.rf[:-1]**2) / 2)[None] * np.ones((nx + 1, 1)); s.ar = np.diff(s.xf)[:, None] * s.rf[None, 1:]
        i = np.arange(nx * nr).reshape(nx, nr); s.i = i
    def pulls(s, x, p, gal, cl, D):
        """ordinary and cold pull, as vectors, of galaxy and cluster at points"""
        d = np.hypot(x, p); o = []
        for k in (0, 1):
            g = gal.g(d, k) / np.maximum(d, 1e-9); v = [-g * x, -g * p]
            if cl is not None: e = np.hypot(D - x, p); h = cl.g(e, k) / np.maximum(e, 1e-9); v = [v[0] + h * (D - x), v[1] - h * p]
            o.append(v)
        return o
    def solve(s, q, gal, cl, D, turns=1, tol=0):
        nx, nr = s.nx, s.nr; c = np.minimum(1, 2 * q); al = s.a0 * np.maximum(2 * q - 1, 1e-5); pad = lambda y, ax: np.concatenate([np.take(y, [0], ax), y, np.take(y, [-1], ax)], ax) if ax == 0 else np.concatenate([y, np.take(y, [-1], 1)], 1)
        fx = lambda y: (pad(y, 0)[1:] + pad(y, 0)[:-1]) / 2; fr = lambda y: (pad(y, 1)[:, 1:] + pad(y, 1)[:, :-1]) / 2; cx, cr, lx, lr = fx(c), fr(c), fx(al), fr(al)
        b, k = s.pulls(s.xf[:, None], s.R[None], gal, cl, D); Fx = b[0] + (1 - cx) * k[0]; b, k = s.pulls(s.x[:, None], s.rf[None, 1:], gal, cl, D); Fr = b[1] + (1 - cr) * k[1]
        P = lambda x, p: gal.pot(np.hypot(x, p)) + (cl.pot(np.hypot(D - x, p)) if cl is not None else 0); lo, hi, top = P(s.xg[0], s.R), P(s.xg[-1], s.R), P(s.x, s.rg[-1]); phi = P(s.X, s.P) if s.phi is None else s.phi
        rhs = -(s.ax[1:] * Fx[1:] - s.ax[:-1] * Fx[:-1]) - s.ar * Fr; rhs[:, 1:] += (s.ar * Fr)[:, :-1]
        for it in range(turns):
            full = np.concatenate([lo[None], phi, hi[None]]); ex = -np.diff(full, axis=0) / s.hx; er = -np.diff(np.concatenate([phi, top[:, None]], 1), axis=1) / s.hr; er0 = np.concatenate([np.zeros((nx, 1)), er], 1); cr_ = (er0[:, 1:] + er0[:, :-1]) / 2; cx_ = (ex[1:] + ex[:-1]) / 2
            n1 = np.sqrt(ex**2 + fx(cr_)**2); n2 = np.sqrt(er**2 + fr(cx_)**2); n1, n2 = np.maximum(n1, 1e-9 * s.a0), np.maximum(n2, 1e-9 * s.a0); mx, mr = n1 / (lx + n1), n2 / (lr + n2)
            if it or s.phi is not None: mx, mr = (np.sqrt(mx * s.m[0]), np.sqrt(mr * s.m[1])) if hasattr(s, 'm') else (mx, mr)
            s.m = mx, mr; wx, wr = mx * s.ax / s.hx, mr * s.ar / s.hr; dia = wx[1:] + wx[:-1] + wr; dia[:, 1:] += wr[:, :-1]; y = -rhs; y[0] += wx[0] * lo; y[-1] += wx[-1] * hi; y[:, -1] += wr[:, -1] * top; i = s.i
            row = np.concatenate([i.ravel(), i[1:].ravel(), i[:-1].ravel(), i[:, 1:].ravel(), i[:, :-1].ravel()]); col = np.concatenate([i.ravel(), i[:-1].ravel(), i[1:].ravel(), i[:, :-1].ravel(), i[:, 1:].ravel()]); val = np.concatenate([dia.ravel(), -wx[1:-1].ravel(), -wx[1:-1].ravel(), -wr[:, :-1].ravel(), -wr[:, :-1].ravel()])
            new = splu(csc_matrix((val, (row, col)), shape=(nx * nr,) * 2), permc_spec='MMD_AT_PLUS_A', options=dict(SymmetricMode=True)).solve(y.ravel()).reshape(nx, nr); ch = np.abs(np.gradient(new - phi, s.x, axis=0)).max() / s.a0; phi = new
            if tol and it and ch < tol: break
        s.phi = phi; s.left = ch; full = np.concatenate([lo[None], phi, hi[None]]); ex = -np.diff(full, axis=0) / s.hx; er = np.concatenate([np.zeros((nx, 1)), -np.diff(np.concatenate([phi, top[:, None]], 1), axis=1) / s.hr], 1); s.Ax, s.Ar = (ex[1:] + ex[:-1]) / 2, (er[:, 1:] + er[:, :-1]) / 2; return s.Ax, s.Ar
    def inward(s, R):
        """pull towards the galaxy's centre at R, averaged over a sphere: what is common to the whole galaxy drops out"""
        u = (np.arange(40) + .5) / 20 - 1; x, p = R * u, R * np.sqrt(1 - u * u); f = lambda A: _bil(s.x, s.R, A, x, p); return float(-(f(s.Ax) * u + f(s.Ar) * np.sqrt(1 - u * u)).mean())
def _bil(X, Y, A, x, y):
    i = np.clip(np.searchsorted(X, x) - 1, 0, len(X) - 2); j = np.clip(np.searchsorted(Y, y) - 1, 0, len(Y) - 2); a = (x - X[i]) / (X[i + 1] - X[i]); b = np.clip((y - Y[j]) / (Y[j + 1] - Y[j]), 0, 1); return (1 - a) * ((1 - b) * A[i, j] + b * A[i, j + 1]) + a * ((1 - b) * A[i + 1, j] + b * A[i + 1, j + 1])
RAD = lambda x: (RE[x], 10., 20., 30.)
def lone(f, x, back='path', nx=136, nr=68):
    g = Galaxy(f, x, back); s = Sky(2 * g.edge, A0[f], nx, nr); q = (np.hypot(s.X, s.P) < g.edge).astype(float); s.solve(q, g.at(None), None, 0, 60, 1e-4); return g, s, q, [s.inward(R) for R in RAD(x)]
def fall(f, x, vk=300., cl=14.25, speed=1., hard=False, back='path', strain=True, carried=False, start=5000., stop=1000., tau=TAU, step=6., nx=136, nr=68):
    t0 = time.time(); SZ = step; g, s, q, ref = lone(f, x, back, nx, nr); c = cluster(f, cl); eps = 1.5 * MARK * (vk / KMS)**2; D, V, t, gone = start, 0., 0., None; vz = 4 / 3 * math.pi * g.edge**3; out, log, trail = 0., [], []; body = g.at(None) if back != 'all' else g.at(0.); s.phi = None; s.__dict__.pop('m', None); s.solve(q, body, c, D, 60, 1e-4); see = list(np.arange(start, stop - 1, -250.))
    d = np.hypot(s.X, s.P); n = 0
    while D > stop:
        dt = min(.02, SZ / max(V, 1)); V += dt * float(c.g(np.array(D), 0) + c.g(np.array(D), 1)); step = speed * V * dt; D -= step; t += dt; n += 1
        if not carried:
            out_now = (q[0] * np.diff(s.rf**2)).sum() * math.pi * step; k = np.clip(np.searchsorted(s.x, s.x + step) - 1, 0, s.nx - 2); w = ((s.x + step - s.x[k]) / (s.x[k + 1] - s.x[k]))[:, None]; q = np.where(s.X + step > s.x[-1], 0, (1 - np.minimum(w, 1)) * q[k] + np.minimum(w, 1) * q[k + 1])
            if D < EDGE: trail.append((out_now, step))
        if gone is not None and n % 5 == 0: body = g.at(t - gone)
        Ax, Ar = s.solve(q, body, c, D, 1); (b, k) = s.pulls(s.X, s.P, body, c, D); e = np.hypot(D - s.X, s.P); T = np.maximum((body.g(d, 0) + body.g(d, 1)) / d, (c.g(e, 0) + c.g(e, 1)) / e); fT = np.clip((T / MARK - .9) / .2, 0, 1); Ag = Ax * k[0] + Ar * k[1]; g2 = k[0]**2 + k[1]**2; co = np.minimum(1, 2 * q)
        up = (q > .5) | (eps * fT > (2 * Ag if hard else Ag - .5 * (1 - co) * g2))
        if strain: up &= 4 / C**2 * co * Ag < 1.3 * MU2
        q += (up - q) * (1 - math.exp(-dt / tau)); on = q > .5; vol = (s.V * on).sum() * 2 * math.pi; near = (s.V * (on & (d < g.edge))).sum() * 2 * math.pi / vz
        if gone is None and near < .5: gone = t
        if see and D <= see[0]:
            see.pop(0); u = q > .5; r1 = lambda m: float(d[m & u].max()) if (m & u).any() else 0.; core = [float(q[np.argmin(np.abs(s.x - y)), 0]) for y in (-RE[x], RE[x])]
            log.append([D, t, V * speed * KMS, near, vol / vz, r1(s.X > .7 * d), r1(s.P > .7 * d), *core, *[math.log10(s.inward(R) / z) if s.inward(R) > 0 else -9 for R, z in zip(RAD(x), ref)], t - gone if gone is not None else -1, s.left])
    a = np.array(trail) if trail else np.zeros((1, 2)); per = a[:, 0].sum() / max(a[:, 1].sum(), 1e-9); log = np.array(log); two = log[log[:, 0] <= 2000.]; share = (per * 3 * 2 * EDGE + two[-1][4] * vz * (1 if not carried else 1)) / vz
    return dict(log=log, share=share, re=float(two[:, 9].mean()), r10=float(two[:, 10].mean()), r20=float(two[:, 11].mean()), r30=float(two[:, 12].mean()), sec=time.time() - t0, ref=ref)
def tell(f, w, x, o):
    print(f'== {f}, {w}, 10^{x:g} Msun [{o["sec"]:.0f} s]: volume on per galaxy after three crossings {o["share"]:.4f} of its zone; pull at the half-light radius {o["re"]:+.3f} dex, at 10, 20, 30 kpc {o["r10"]:+.3f} {o["r20"]:+.3f} {o["r30"]:+.3f} (mean from 2 to 1 Mpc, against the same galaxy alone)')
    print('   D kpc, Gyr, km/s | zone still on, all on | on out to in front, at the side | q just behind, in front of the centre | dex at Re, 10, 20, 30 kpc | Gyr since half was lost'); [print('   ' + f'{l[0]:5.0f} {l[1]:5.2f} {l[2]:5.0f} | {l[3]:.3f} {l[4]:.3f} | {l[5]:4.0f} {l[6]:4.0f} | {l[7]:.2f} {l[8]:.2f} | {l[9]:+.3f} {l[10]:+.3f} {l[11]:+.3f} {l[12]:+.3f} | {l[13]:.2f}') for l in o['log'][::2]]; sys.stdout.flush()
if __name__ == '__main__' and sys.argv[1] == 'run':
    f, w = sys.argv[2:4]
    for x in [float(y) for y in sys.argv[4:]] or list(RE): o = fall(f, x, **ROWS[w]); tell(f, w, x, o); np.savez(OUT / f'fall_{f}_{w}_{x:g}.npz', log=o['log'], n=[o['share'], o['re'], o['r10'], o['r20'], o['r30']])
if __name__ == '__main__' and sys.argv[1] == 'test':
    law = lambda g, a: g / 2 + np.sqrt(g * g / 4 + a * g); a = A0['canonical']
    for x in (10., 11.):      # K1: alone, the law on ordinary matter inside the zone, ordinary gravity with everything outside
        g, s, q, ref = lone('canonical', x); b = g.at(None); R = np.array([*RAD(x), 60., 100., .8 * g.edge, 1.3 * g.edge]); want = [law(b.g(np.array(r), 0), a) if r < g.edge else b.g(np.array(r), 0) + b.g(np.array(r), 1) for r in R]; print(f'K1 alone, 10^{x:g}: pull over what it should be at ' + ' '.join(f'{r:.0f}' for r in R) + ' kpc: ' + ' '.join(f'{s.inward(r) / w:.3f}' for r, w in zip(R, want)))
        c = cluster('canonical', 14.25); s.phi = None; s.__dict__.pop('m', None); s.solve(q * 0, b, c, 2000., 40, 1e-5); (gb, gc) = s.pulls(s.X, s.P, b, c, 2000.); k = np.hypot(s.X, s.P) < .8 * s.xf[-1]; e = np.hypot(s.Ax - gb[0] - gc[0], s.Ar - gb[1] - gc[1]) / np.hypot(gb[0] + gc[0], gb[1] + gc[1]); print(f'K2 law off, cluster at 2 Mpc: pull against ordinary gravity\'s, middle and worst tenth of places: {np.median(e[k]):.4f}, {np.quantile(e[k], .9):.4f}')
if __name__ == '__main__' and sys.argv[1] == 'sum':
    for f in A0:
        print(f'== {f}: Z1 phi = 0.44 x the worst of four masses (SAFE under 0.40, STRAINED to 0.64); Z2 = mean at the half-light radius of 10^10.5, 11, 11.5, against +0.005 +- 0.03')
        for w in ROWS:
            z = {x: OUT / f'fall_{f}_{w}_{x:g}.npz' for x in RE}
            if not all(y.exists() for y in z.values()): print(f'   {w:9s} not all there yet'); continue
            n = {x: np.load(y)['n'] for x, y in z.items()}; phi = .44 * max(q[0] for q in n.values()); m = np.mean([n[x][1:] for x in (10.5, 11., 11.5)], 0); e = abs(m[0] - .005) / .03; print(f'   {w:9s} phi {phi:.3f} {"SAFE" if phi < .4 else "STRAINED" if phi < .64 else "NOT SAFE":9s} Z2 {m[0]:+.3f} dex, {e:.1f} errors {"PASS" if e <= 2 else "STRAINED" if e <= 3 else "FAIL":9s} at 10, 20, 30 kpc ' + ' '.join(f'{y:+.3f}' for y in m[1:]) + '   | 10^10 alone: ' + ' '.join(f'{y:+.3f}' for y in n[10.][1:]))
