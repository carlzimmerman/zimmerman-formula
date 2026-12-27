"""Program two for LINE_BACK.md: rest_two.py with the galaxy's cold matter followed piece by piece. Shares with cold_one.py only the starting state (start.py) and the rule. Pieces sit at random on their shells, move by kick-drift-kick, and pull on each other not only as a round body (terms of second to fourth order about the way).
python3 cold_two.py alone <canonical|alt> <mass> | even | halo <canonical|alt> <mass> | run <canonical|alt> <row> [<log mass> ...]"""
import pathlib, sys
H = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(H)); mine_ = sys.argv[1:]; sys.argv = ['x', 'none']; T2 = (H / 'rest_two.py').read_text(); T2 = T2[:T2.index("def tell(f, w, x, o):")]
def put2(a, b):
    global T2
    assert T2.count(a) == 1, (T2.count(a), a); T2 = T2.replace(a, b)
put2("stop=1000., dark=False, start=5000.):", "stop=1000., dark=False, start=5000., v0=0., how={}):")
put2("eps = 1.5 * MARK * (v * KM)**2; D, V, t, gone, n, B, log = start, 0., 0.,", "eps = 1.5 * MARK * (v * KM)**2; K = Pieces(f, x, g, eps, **how); g.m = K.m; D, V, t, gone, n, B, log = start, v0 * KM, 0.,")
put2("B = sh.solve(gN, gc, *P.seen(sh, at, a0), B,", "SE = P.seen(sh, at, a0); B = sh.solve(gN, gc, *SE, B,")
put2("on = q > .5; d = np.hypot(X, Y); near", "K.move(dt, sh, gN, B, SE[0], P, at, c, D); on = q > .5; d = np.hypot(X, Y); near")
put2("used / n, sh.left])", "used / n, sh.left, *K.inside()])")
put2("gone=gone, edge=g.edge)", "gone=gone, edge=g.edge, cold=two[:, 15:18].mean(0))")
exec(compile(T2, str(H / 'rest_two.py'), 'exec')); mine = mine_
PUSH = .685 * h0**2
class Pieces:
    def __init__(s, f, x, g, eps=0., n=60000, law=300, spin=True, kick=True, simple=False, fixed=None, seed=7):
        s.M, s.a, s.gas, s.lg, s.eps, s.spin, s.kick, s.simple, s.fixed = g.M, g.a, g.gas, g.lr, eps, spin, kick, simple, fixed; R, V, L, back, own, dm = np.load(Z.KZ / f'start_{f}.npz')[f'{x:g} {law}'].T; k = R < 4 * g.edge; R, V, L, back, own, dm = [y[k] for y in (R, V, L, back, own, dm)]
        rng = np.random.default_rng(seed); p = dm / (R + g.edge); p = np.maximum(p / p.sum(), 1e-4); p /= p.sum(); m = np.maximum(rng.multinomial(n, p), 1); i = np.repeat(np.arange(len(R)), m); e = rng.normal(size=(len(i), 3)); e /= Z.norm(e)[:, None]; t = np.cross(e, rng.normal(size=e.shape)); t /= Z.norm(t)[:, None]
        s.p, s.v, s.w, s.turned, s.own, s.rng = e * R[i, None], e * V[i, None] + t * (L[i] / R[i])[:, None], (dm / m)[i], back[i] > 0, own[i], rng; s.lb = np.linspace(np.log(.5), np.log(4000.), 361); s.sum()
    def sum(s): s.cum = np.concatenate([[0], np.cumsum(np.histogram(np.log(np.maximum(Z.norm(s.p), .51)), s.lb, weights=s.w)[0])])
    def m(s, r, since=None):
        l = np.log(np.maximum(r, 1e-3)); cold = np.interp(l, s.lb, s.cum) * np.minimum(r / .6, 1.)**3 if s.fixed is None else np.interp(l, s.lg, s.fixed) * np.minimum(r, 1.)**3; return s.M * r**2 / (r + s.a)**2 + np.interp(np.maximum(l, 0), s.lg, s.gas), cold
    def inside(s): return [float(s.m(np.array(r))[1]) / s.M for r in (10., 30., 100.)]
    def lumpy(s, sh):
        """the pieces' own pull beyond the round part, on the shells"""
        d = np.sqrt((s.p**2).sum(1) + 9.); u = s.p[:, 0] / d; i = np.clip(np.searchsorted(sh.r, d), 0, len(sh.r)); r = np.sqrt(sh.r**2 + 9.)[:, None]; a = b = 0.
        for l, P in ((2, (3 * u * u - 1) / 2), (3, (5 * u**3 - 3 * u) / 2), (4, (35 * u**4 - 30 * u * u + 3) / 8)):
            I = np.cumsum(np.bincount(i, s.w * P * d**l, len(sh.r) + 1))[:-1][:, None]; O = np.bincount(i, s.w * P / d**(l + 1), len(sh.r) + 1); O = np.cumsum(O[::-1])[::-1][1:][:, None]; a = a + G * (l * O * r**(l - 1) - (l + 1) * I / r**(l + 2)) * sh.P[l]; b = b + G * (I / r**(l + 2) + O * r**(l - 1)) * sh.Q[l]
        return a, b
    def move(s, dt, sh=None, gN=None, B=None, co=None, P=None, at=0., c=None, D=0.):
        if s.fixed is not None: return
        F = None
        if sh is not None: Ar, At = gN[0] + B[0], gN[1] + B[1]; q = (co * Ar, co * At) if s.simple else sh.free(co * Ar, co * At); z = s.lumpy(sh); F = B[0] - q[0] + z[0], B[1] - q[1] + z[1]
        fall = G * sum(c.m(D)) / D**2 if c is not None else 0.
        def pull(p):
            d2 = (p * p).sum(1); d = np.sqrt(d2); m = sum(s.m(d)); a = (PUSH - G * m / (d2 + 9.)**1.5)[:, None] * p; r = np.hypot(p[:, 1], p[:, 2]); Tc = 0.
            if c is not None: e = np.stack([D - p[:, 0], -p[:, 1], -p[:, 2]], 1); R = np.maximum(Z.norm(e), 1.); Tc = G * sum(c.m(R)) / R**3; a += Tc[:, None] * e; a[:, 0] -= fall
            if F is not None:
                w = np.flatnonzero(d < sh.r[-1]); fx, fy = sh.at(F, p[w, 0], r[w]); a[w, 0] += fx; a[w, 1:] += (fy / np.maximum(r[w], 1e-6))[:, None] * p[w, 1:]
                if s.kick: T = G * m / np.maximum(d, 1.)**3; w = np.flatnonzero((T > .9 * MARK) & (T < 1.1 * MARK) & (T > Tc)); i = np.clip(np.rint((p[w, 0] + at - P.p[0]) / P.hx).astype(int), 0, len(P.p) - 1); j = np.searchsorted(P.e, r[w], 'right') - 1; q = np.where(j < len(P.y), P.q[i, np.minimum(j, len(P.y) - 1)], 0.); a[w] -= (s.eps * q / (.2 * MARK) / d2[w])[:, None] * p[w]
            return a, m, d
        n = int(np.ceil(dt / .003)); h = dt / n; a, m, d = pull(s.p)
        for _ in range(n):
            s.v += a * h / 2; s.p = s.p + s.v * h; a, m, d = pull(s.p); s.v += a * h / 2
            if s.spin:
                w = np.flatnonzero(~s.turned & ((s.p * s.v).sum(1) < 0))
                if len(w): t = np.cross(s.p[w], s.rng.normal(size=(len(w), 3))); t /= Z.norm(t)[:, None]; s.v[w] += t * (s.own[w] * np.sqrt(G * m[w] / d[w]))[:, None]; s.turned[w] = True
        s.sum()
RUNS2 = {'at once': {}, 'tau20': dict(tau=.02), 'simple': dict(how=dict(simple=True)), 'no kick': dict(how=dict(kick=False)), 'no spin': dict(how=dict(spin=False)), 'cluster 14': dict(cl=14.), 'cluster 14.5': dict(cl=14.5), 'near': dict(start=3500.), 'fast': dict(v0=600.), 'finer': dict(step=1., fine=2, ns=220, nm=72, lmax=48, how=dict(n=200000)), 'stay': {}}
def by_itself(f, x, law, on, end):
    a0 = A0[f]; g = Z.Light(f, x, 1); K = Pieces(f, x, g, 1.5 * MARK * (300 * KM)**2, law=law); g.m = K.m; t, o, sh = 0., [], None
    if on: sh = Shells(.6, 2.1 * g.edge); P = Rest(x, g.edge, 2.1 * g.edge); SE = P.seen(sh, 0., a0); B = np.zeros((2, len(sh.r), len(sh.u)))
    while t < end - 1e-9:
        if on: (nb, nc), _ = pulls(g, None, None, sh.X, sh.Y, 0.); gc = polar(sh, nc); gN = [a + b for a, b in zip(polar(sh, nb), gc)]; B = sh.solve(gN, gc, *SE, B, 2e-3, 12 if t else 300, a0); K.move(.012, sh, gN, B, SE[0], P, 0.)
        else: K.move(.012)
        t += .012; o.append([t, *K.inside()])
    return np.array(o)
if __name__ == '__main__' and mine and mine[0] == 'alone':
    f, x = mine[1], float(mine[2]); w = np.load(Z.KZ / f'refill_{f}.npz'); t, c = w[f'{x:g} t'], w[f'{x:g} c']; good = lambda a, b: 'PASS' if abs(a[1] - b[1]) < .15 and abs(a[2] - b[2]) < .5 else 'MISS'
    o = by_itself(f, x, 300, False, 4.); a = o[o[:, 0] > 1, 1:].mean(0); b = np.mean([[np.interp(r, w['r'], y) / 10**x for r in (10, 30, 100)] for y in c[(t > 1) & (t < 4)]], 0); print(f'(a) {f} 10^{x:g}, alone, law off: cold mass over ordinary inside 10, 30, 100 kpc, mean of 1 to 4 billion years: ' + ' '.join(f'{y:.2f}' for y in a) + '; refill.py ' + ' '.join(f'{y:.2f}' for y in b) + f' -> {good(a, b)}', flush=True)
    l = [y for y in (H / 'stay_on.out').read_text().split('\n') if y.startswith(f'{f} 10^{x:g},')][0].split('kpc ')[1]; b = [float(y.split(' ')[0]) for y in l.replace('), ', ')|').split('|')[:3]]; o = by_itself(f, x, 300, True, 2.7); a = o[o[:, 0] > 1.7, 1:].mean(0); print(f'(b) {f} 10^{x:g}, alone, law on, mean of 1.7 to 2.7 billion years: ' + ' '.join(f'{y:.2f}' for y in a) + '; stay_on.py ' + ' '.join(f'{y:.2f}' for y in b) + f' -> {good(a, b)}', flush=True)
if __name__ == '__main__' and mine and mine[0] == 'halo':
    f, x = mine[1], float(mine[2]); c = Z.Heavy(14.25); K = Pieces(f, x, Z.Light(f, x, 1), law=0); D, V, t, a = 5000., 0., 0., []
    while D > 1000.:
        dt = min(.012, 5 / max(V, 1)); V += dt * G * sum(c.m(D)) / D**2; D -= V * dt; t += dt; K.move(dt, c=c, D=D)
        if D < 2000.: a.append([dt, *K.inside()])
    a = np.array(a); a = (a[:, :1] * a[:, 1:]).sum(0) / a[:, 0].sum(); o = by_itself(f, x, 0, False, t + .4); b = o[o[:, 0] > t - .4, 1:].mean(0); print(f'(c) {f} 10^{x:g}, never had the law, 2 to 1 Mpc from the centre after {t:.1f} billion years: cold mass over ordinary inside 10, 30, 100 kpc ' + ' '.join(f'{y:.2f}' for y in a) + '; the same alone ' + ' '.join(f'{y:.2f}' for y in b) + f'; kept inside 30 kpc {a[1] / b[1]:.2f} -> {"PASS" if a[1] / b[1] > .8 else "MISS"}', flush=True)
if __name__ == '__main__' and mine and mine[0] == 'even':
    for ns, nm, lm in ((140, 44, 30), (220, 72, 48)): sh = Shells(.6, 760., ns, nm, lm); P = Rest(11., 363., 760., 1, long=10.); c = P.seen(sh, 0., 1.)[0]; a, b = sh.free(c * sh.u, -c * sh.sn); i = sh.r < 290; X = a[i] * sh.u - b[i] * sh.sn; print(f'(d) lit ball in an even pull, {ns} shells: lets through {1 - X.mean():.4f} (spread {X.std():.4f}); right 0.6667 -> {"PASS" if abs((1 - X.mean()) * 1.5 - 1) < .03 else "MISS"}')
def tell2(f, w, x, o):
    print(f'== {f}, {w}, 10^{x:g} Msun [{o["sec"]:.0f} s]: volume on per galaxy after three crossings {o["share"]:.4f} of its zone; half the zone gone after {o["gone"] if o["gone"] is None else round(o["gone"], 2)} Gyr; pull at the half-light radius, 10, 20, 30 kpc ' + ' '.join(f'{y:+.3f}' for y in o['n'][1:]) + '; cold mass over ordinary inside 10, 30, 100 kpc ' + ' '.join(f'{y:.3f}' for y in o['cold']))
    for l in o['log'][[0, 1, 2, 3, 4, 5, 10, 15, 20, 24]] if len(o['log']) > 24 else o['log']: print('   ' + f'{l[0]:5.0f} kpc {l[1]:5.2f} Gyr {l[2]:5.0f} km/s | zone lit {l[3]:.3f}, ahead {l[4]:.3f} | dex ' + ' '.join(f'{y:+.3f}' for y in l[5:9]) + ' | lit ' + ' '.join(f'{y:.2f}' for y in l[9:13]) + ' | cold ' + ' '.join(f'{y:.3f}' for y in l[15:18]) + f' | turns {l[13]:.1f}, left {l[14]:.1e}')
    sys.stdout.flush()
if __name__ == '__main__' and mine and mine[0] == 'run':
    f, w = mine[1:3]
    for x in [float(y) for y in mine[3:]] or list(SIZE):
        k = dict(RUNS2[w])
        if w == 'stay': k['how'] = dict(fixed=np.load(Z.KZ / f'stay_{f}.npz')[f'{x:g}'])
        o = go(f, x, **k); tell2(f, w, x, o); np.savez(Z.KZ / f'cold2_{f}_{w.replace(" ", "_")}_{x:g}.npz', log=o['log'], n=o['n'], lit=o['lit'], cold=o['cold'])
