"""Program one for LINE_BACK.md: rest_one.py, with the galaxy's cold matter followed piece by piece while it falls into the cluster, instead of taken from a galaxy that is alone.
python3 cold_one.py alone <canonical|alt> <mass> | even | halo <canonical|alt> <mass> | run <canonical|alt> <row> [<log mass> ...]"""
import pathlib, sys
H = pathlib.Path(__file__).resolve().parent; mine_ = sys.argv[1:]; sys.argv = ['x']; __file__ = str(H / 'rest_one.py'); T1 = (H / 'rest_one.py').read_text(); T1 = T1[:T1.index("def tell(f, w, x, o):")]
def put1(a, b):
    global T1
    assert T1.count(a) == 1, (T1.count(a), a); T1 = T1.replace(a, b)
put1("start=5000., stop=1000., dark=False):", "start=5000., stop=1000., dark=False, v0=0., how={}):")
put1("body = g.at(None) if back != 'all' else g.at(0.); s.phi = None", "K = Cold(f, x, g, eps=eps, **how); body = K.body(); s.phi = None")
put1("D, V, t, gone, n, log, rs = start, 0., 0., None, 0, [], s.R[None]", "D, V, t, gone, n, log, rs = start, v0 / KMS, 0., None, 0, [], s.R[None]")
put1("        if gone is not None and n % max(int(30 / step), 1) == 0: body = g.at(t - gone)\n", "        body = K.body()\n")
put1("Ax, Ar = s.solve(P.cells(at), body, c, D, 1)", "s.co = P.cells(at); Ax, Ar = s.solve(s.co, body, c, D, 1)")
put1("P.q[w] = q; on = q > .5;", "P.q[w] = q; K.move(dt, s, body, c, D, q, (P.p[w.start] - at, P.h)); on = q > .5;")
put1("t - gone if gone is not None else -1, s.left])", "t - gone if gone is not None else -1, s.left, *K.inside()])")
put1("lit=two[:, 11:15].mean(0),", "lit=two[:, 11:15].mean(0), cold=two[:, 17:20].mean(0),")
exec(compile(T1, str(H / 'rest_one.py'), 'exec')); __file__ = str(H / 'cold_one.py'); mine = mine_      # rest_one.py sets its own
LAM = .685 * H0**2; NAP = .0025
_solve = Sky.solve
def _keep(s, q, gal, cl, D, turns=1, tol=0):
    """fall.py's solver; keeps the pull on the cells' faces for the part without curl"""
    o = _solve(s, q, gal, cl, D, turns, tol); P = lambda x, p: gal.pot(np.hypot(x, p)) + (cl.pot(np.hypot(D - x, p)) if cl is not None else 0); full = np.concatenate([P(s.xg[0], s.R)[None], s.phi, P(s.xg[-1], s.R)[None]]); s.ex = -np.diff(full, axis=0) / s.hx; s.er = -np.diff(np.concatenate([s.phi, P(s.x, s.rg[-1])[:, None]], 1), axis=1) / s.hr; return o
Sky.solve = _keep
def free(s, c):
    """the part of c A without curl: -grad X with div grad X = -div(c A); far away X is that of a dipole"""
    nx, nr = s.nx, s.nr
    if not hasattr(s, 'lu'):
        wx, wr = s.ax / s.hx, s.ar / s.hr * np.ones((nx, 1)); dia = wx[1:] + wx[:-1] + wr; dia[:, 1:] += wr[:, :-1]; i = s.i; row = np.concatenate([i.ravel(), i[1:].ravel(), i[:-1].ravel(), i[:, 1:].ravel(), i[:, :-1].ravel()]); col = np.concatenate([i.ravel(), i[:-1].ravel(), i[1:].ravel(), i[:, :-1].ravel(), i[:, 1:].ravel()])
        s.lu = splu(csc_matrix((np.concatenate([dia.ravel(), -wx[1:-1].ravel(), -wx[1:-1].ravel(), -wr[:, :-1].ravel(), -wr[:, :-1].ravel()]), (row, col)), shape=(nx * nr,) * 2)); s.wx, s.wr = wx, wr
    cx = np.concatenate([c[:1], (c[1:] + c[:-1]) / 2, c[-1:]]); cr = np.concatenate([(c[:, 1:] + c[:, :-1]) / 2, c[:, -1:]], 1); fx, fr = s.ax * cx * s.ex, s.ar * cr * s.er; y = fx[1:] - fx[:-1] + fr; y[:, 1:] -= fr[:, :-1]
    p = -(c * s.Ax * s.V).sum() / 2; X = lambda x, r: p * x / (x * x + r * r)**1.5; lo, hi, top = X(s.xg[0], s.R), X(s.xg[-1], s.R), X(s.x, s.rg[-1]); y[0] += s.wx[0] * lo; y[-1] += s.wx[-1] * hi; y[:, -1] += s.wr[:, -1] * top; X = s.lu.solve(y.ravel()).reshape(nx, nr)
    ex = -np.diff(np.concatenate([lo[None], X, hi[None]]), axis=0) / s.hx; er = np.concatenate([np.zeros((nx, 1)), -np.diff(np.concatenate([X, top[:, None]], 1), axis=1) / s.hr], 1); return (ex[1:] + ex[:-1]) / 2, (er[:, 1:] + er[:, :-1]) / 2
class Cold:
    """pieces of cold matter about the galaxy: place and speed against it (x towards the cluster), mass, own turning"""
    def __init__(s, f, x, g, eps=0., n=60000, law=300, spin=True, kick=True, simple=False, fixed=None, seed=1):
        s.g, s.M, s.eps, s.spin, s.kick, s.simple, s.fixed = g, 10**x, eps, spin, kick, simple, fixed; s.lr0, s.h = np.log(g.r[0]), np.log(g.r[1] / g.r[0]); R, V, L, back, own, dm = np.load(OUT / f'start_{f}.npz')[f'{x:g} {law}'].T; k = R < 4 * g.edge; R, V, L, back, own, dm = [y[k] for y in (R, V, L, back, own, dm)]
        w = dm / (1 + R / g.edge); m = np.maximum(np.rint(n * w / w.sum()).astype(int), 6); rng = np.random.default_rng(seed); i = np.repeat(np.arange(len(R)), m); j = np.concatenate([np.arange(y) for y in m]); u = 2 * (j + rng.random(len(i))) / m[i] - 1; a = 2 * np.pi * (j * .6180339887498949 + rng.random(len(R))[i]); q = np.sqrt(1 - u * u)      # even over each sphere
        e = np.stack([u, q * np.cos(a), q * np.sin(a)], 1); t = rng.normal(size=e.shape); t -= (t * e).sum(1)[:, None] * e; t /= np.sqrt((t * t).sum(1))[:, None]; s.t = t; s.x = e * R[i][:, None]; s.v = e * V[i][:, None] + t * (L / R)[i][:, None]; s.m = (dm / m)[i]; s.back = back[i] > 0; s.own = own[i]; s.rng = rng
    def grid(s):
        """cold mass inside the radii of the galaxy's own table"""
        d = np.log(np.maximum(np.sqrt((s.x**2).sum(1)), 1e-3)); i = np.clip(np.ceil((d - s.lr0) / s.h).astype(int), 0, len(s.g.r)); return np.cumsum(np.bincount(i, s.m, len(s.g.r) + 1))[:-1]
    def body(s): return Round(s.g.r, s.g.mb, s.fixed if s.fixed is not None else s.grid())
    def inside(s): return [float(np.interp(r, s.g.r, s.fixed if s.fixed is not None else s.grid())) / s.M for r in (10., 30., 100.)]
    def move(s, dt, k=None, body=None, c=None, D=0., q=None, at=None):
        """k = solver after its last turn (None: law off and nothing lit)"""
        if s.fixed is not None: return
        if k is not None:
            Pc = [k.co[0] * k.Ax, k.co[0] * k.Ar] if s.simple else free(k, k.co[0]); gN = k.pulls(k.X, k.P, body, c, D); K = [a - gN[0][i] - gN[1][i] - p for i, (a, p) in enumerate(zip((k.Ax, k.Ar), Pc))]
        n = max(int(np.ceil(dt / NAP)), 1); h = dt / n; m = body.m[0] + body.m[1]; lr = body.lr; fall = float(c.g(np.array(D), 0) + c.g(np.array(D), 1)) if c is not None else 0.; cm = c.m[0] + c.m[1] if c is not None else None
        for _ in range(n):
            x = s.x; d2 = (x * x).sum(1); d = np.sqrt(d2); md = np.interp(.5 * np.log(np.maximum(d2, 1.)), lr, m) * np.minimum(d, 1.)**3; a = (LAM - G * md / (d2 + 9.)**1.5)[:, None] * x
            if c is not None: X = D - x[:, 0]; e2 = X * X + x[:, 1]**2 + x[:, 2]**2; T = G * np.interp(.5 * np.log(e2), c.lr, cm) / e2**1.5; a[:, 0] += T * X - fall; a[:, 1] -= T * x[:, 1]; a[:, 2] -= T * x[:, 2]
            if k is not None:
                r = np.sqrt(x[:, 1]**2 + x[:, 2]**2); w = np.flatnonzero((np.abs(x[:, 0]) < k.x[-1]) & (r < k.R[-1])); a[w, 0] += _bil(k.x, k.R, K[0], x[w, 0], r[w]); z = _bil(k.x, k.R, K[1], x[w, 0], r[w]) / np.maximum(r[w], 1e-6); a[w, 1] += z * x[w, 1]; a[w, 2] += z * x[w, 2]
                if s.kick:
                    Tg = G * md / np.maximum(d2 * d, 1.); w = np.flatnonzero((np.abs(Tg / MARK - 1) < .1) & ((Tg > T) if c is not None else True) & (np.abs(x[:, 0]) < k.x[-1]) & (r < k.R[-1])); i = np.clip(np.rint((x[w, 0] - at[0]) / at[1]).astype(int), 0, len(q) - 1); j = np.clip(np.searchsorted(k.rf, r[w]) - 1, 0, k.nr - 1); a[w] -= (s.eps * q[i, j] / (.2 * MARK) / d2[w])[:, None] * x[w]
            s.v += h * a; s.x = x = x + h * s.v
            if s.spin:      # turning back for the first time: the sideways speed of the kick's program
                w = np.flatnonzero(~s.back); w = w[(x[w] * s.v[w]).sum(1) < 0]
                if len(w): y = x[w]; b = np.sqrt((y * y).sum(1)); e = y / b[:, None]; t = s.t[w]; t = t - (t * e).sum(1)[:, None] * e; t /= np.maximum(np.sqrt((t * t).sum(1)), 1e-9)[:, None]; s.v[w] += t * (s.own[w] * np.sqrt(G * np.interp(np.log(b), lr, m) / b))[:, None]; s.back[w] = True
RUNS1 = {'at once': {}, 'tau20': dict(tau=.02), 'simple': dict(how=dict(simple=True)), 'no kick': dict(how=dict(kick=False)), 'no spin': dict(how=dict(spin=False)), 'cluster 14': dict(cl=14.), 'cluster 14.5': dict(cl=14.5), 'near': dict(start=3500.), 'fast': dict(v0=600.), 'finer': dict(step=1., fine=2, nx=200, nr=100, how=dict(n=200000)), 'stay': {}}
def alone(f, x, law, on, end, n=60000, see=.05):
    """a galaxy without a cluster; law on: its zone stays lit for good. Cold mass inside 10, 30, 100 kpc over time"""
    g = Galaxy(f, x, 'path'); K = Cold(f, x, g, eps=1.5 * MARK * (300 / KMS)**2, n=n, law=law); s = None; t, o = 0., []
    if on: s = Sky(2 * g.edge, A0[f]); P = Places(s, x, g.edge); w = P.window(0.); s.co = P.cells(0.); s.phi = None; s.solve(s.co, K.body(), None, 0, 60, 1e-4)
    while t < end - 1e-9:
        b = K.body(); dt = .01; t += dt
        if on: s.solve(s.co, b, None, 0, 1); K.move(dt, s, b, None, 0., P.q[w], (P.p[w.start], P.h))
        else: K.move(dt, None, b)
        if abs(t / see - round(t / see)) < 1e-6: o.append([t, *K.inside()])
    return np.array(o), K
if __name__ == '__main__' and mine and mine[0] == 'alone':
    f, x = mine[1], float(mine[2]); w = np.load(OUT / f'refill_{f}.npz'); t, c = w[f'{x:g} t'], w[f'{x:g} c']; q = lambda y: [np.interp(r, w['r'], y) / 10**x for r in (10, 30, 100)]
    o, _ = alone(f, x, 300, False, 4.); k = (t > 1) & (t < 4); a = o[o[:, 0] > 1, 1:].mean(0); b = np.mean([q(y) for y in c[k]], 0); print(f'(a) {f} 10^{x:g}, alone, law off: cold mass over ordinary inside 10, 30, 100 kpc, mean of 1 to 4 billion years: ' + ' '.join(f'{y:.2f}' for y in a) + '; refill.py ' + ' '.join(f'{y:.2f}' for y in b) + f' -> {"PASS" if abs(a[1] - b[1]) < .15 and abs(a[2] - b[2]) < .5 else "MISS"}', flush=True)
    l = [y for y in (H / 'stay_on.out').read_text().split('\n') if y.startswith(f'{f} 10^{x:g},')][0].split('kpc ')[1]; b = [float(y.split(' ')[0]) for y in l.replace('), ', ')|').split('|')[:3]]; o, _ = alone(f, x, 300, True, 2.7); a = o[o[:, 0] > 1.7, 1:].mean(0); print(f'(b) {f} 10^{x:g}, alone, law on, mean of 1.7 to 2.7 billion years: ' + ' '.join(f'{y:.2f}' for y in a) + '; stay_on.py ' + ' '.join(f'{y:.2f}' for y in b) + f' -> {"PASS" if abs(a[1] - b[1]) < .15 and abs(a[2] - b[2]) < .5 else "MISS"}', flush=True)
if __name__ == '__main__' and mine and mine[0] == 'halo':      # never had the law: no place is ever lit
    f, x = mine[1], float(mine[2]); g = Galaxy(f, x, 'path'); c = cluster(f, 14.25); o, _ = alone(f, x, 0, False, 5.); K = Cold(f, x, g, law=0); D, V, t, a = 5000., 0., 0., []
    while D > 1000.:
        dt = min(.01, 4 / max(V, 1)); V += dt * float(c.g(np.array(D), 0) + c.g(np.array(D), 1)); D -= V * dt; t += dt; K.move(dt, None, K.body(), c, D)
        if D < 2000.: a.append([dt, *K.inside()])
    a = np.array(a); a = (a[:, :1] * a[:, 1:]).sum(0) / a[:, 0].sum(); b = o[np.abs(o[:, 0] - t) < .4, 1:].mean(0); print(f'(c) {f} 10^{x:g}, never had the law, 2 to 1 Mpc from the centre after {t:.1f} billion years: cold mass over ordinary inside 10, 30, 100 kpc ' + ' '.join(f'{y:.2f}' for y in a) + '; the same alone ' + ' '.join(f'{y:.2f}' for y in b) + f'; kept inside 30 kpc {a[1] / b[1]:.2f} -> {"PASS" if a[1] / b[1] > .8 else "MISS"}', flush=True)
if __name__ == '__main__' and mine and mine[0] == 'even':
    g = Galaxy('canonical', 11., 'path')
    for nx, nr in ((136, 68), (200, 100)):
        s = Sky(2 * g.edge, A0['canonical'], nx, nr); P = Places(s, 11., g.edge); c = P.cells(0.)[0]; s.ex, s.er = np.ones((nx + 1, nr)), np.zeros((nx, nr)); s.Ax, s.Ar = np.ones((nx, nr)), np.zeros((nx, nr)); a, b = free(s, c); i = np.hypot(s.X, s.P) < .8 * g.edge; print(f'(d) lit ball in an even pull, {nx} cells: lets through {1 - a[i].mean():.4f} (spread {a[i].std():.4f}, sideways {np.abs(b[i]).max():.4f}); right 0.6667 -> {"PASS" if abs((1 - a[i].mean()) * 1.5 - 1) < .03 else "MISS"}')
def tell1(f, w, x, o):
    print(f'== {f}, {w}, 10^{x:g} Msun [{o["sec"]:.0f} s]: volume on per galaxy after three crossings {o["share"]:.4f} of its zone; half the zone gone after {o["gone"] if o["gone"] is None else round(o["gone"], 2)} Gyr; pull at the half-light radius, 10, 20, 30 kpc ' + ' '.join(f'{y:+.3f}' for y in o['n'][1:]) + '; cold mass over ordinary inside 10, 30, 100 kpc ' + ' '.join(f'{y:.3f}' for y in o['cold']))
    for l in o['log'][[0, 1, 2, 3, 4, 5, 6, 11, 16, 21, 25]] if len(o['log']) > 25 else o['log'][::3]: print('   ' + f'{l[0]:5.0f} kpc {l[1]:5.2f} Gyr {l[2]:5.0f} km/s | zone lit {l[3]:.3f}, ahead {l[4]:.3f} | dex ' + ' '.join(f'{y:+.3f}' for y in l[7:11]) + ' | lit ' + ' '.join(f'{y:.2f}' for y in l[11:15]) + ' | cold ' + ' '.join(f'{y:.3f}' for y in l[17:20]) + f' | left {l[16]:.1e}')
    sys.stdout.flush()
if __name__ == '__main__' and mine and mine[0] == 'run':
    f, w = mine[1:3]
    for x in [float(y) for y in mine[3:]] or list(RE):
        k = dict(RUNS1[w])
        if w == 'stay': k['how'] = dict(fixed=np.load(OUT / f'stay_{f}.npz')[f'{x:g}'])
        o = go(f, x, **k); tell1(f, w, x, o); np.savez(OUT / f'cold1_{f}_{w.replace(" ", "_")}_{x:g}.npz', log=o['log'], n=o['n'], lit=o['lit'], cold=o['cold'])
