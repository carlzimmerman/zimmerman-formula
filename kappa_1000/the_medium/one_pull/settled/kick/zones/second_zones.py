"""Program two for LINE_ZONES.md: single clock elements in three dimensions, no grid and nothing solved. python3 second_zones.py one <canonical|alt> <mass> <row> | tell <canonical|alt>
Each element stands still in the cluster and keeps its own switch q; the galaxy passes on an orbit with sideways speed. The pull is put together place by place: P = g_b + (1 - c) g_c, A = P (1/2 + sqrt(1/4 + a/P)), a = a0 (2q - 1), c = 2q, both held between 0 and 1. Cluster: a cold body of the usual falling shape and gas with a flat middle (not the first program's). Galaxy: Hernquist stars; its cold matter from the kick's program, shared with program one. Units kpc, Gyr, Msun."""
import json, pathlib, sys
import numpy as np
H = pathlib.Path(__file__).resolve().parent; KZ = H.parents[5] / '_external_data' / 'kick_zones'; G, KM = 4.4985e-6, 1.02271; UN = 3.24078e-20 * (3.15576e16)**2; A0 = {'canonical': 9.3603e-11 * UN, 'alt': 1.1312e-10 * UN}
h0 = .0674 * KM; MARK = 31.5 * h0**2; SIZE = {10.: 2.5, 10.5: 3.5, 11.: 6.5, 11.5: 12.5}; SP = 299792.458 * KM
ROWS = {'main': {}, 'straight in': dict(side=0.), 'more from the side': dict(side=.6), 'kick 200': dict(v=200.), 'kick 350': dict(v=350.), 'cluster 10^14': dict(cl=14.), 'cluster 10^14.5': dict(cl=14.5), 'price 2 A.g_c': dict(hard=2.), 'no cold back': dict(back=0), 'cold as if never on': dict(back=2), 'answers in 2 Myr': dict(tau=.002, pace=3.), 'answers in 0.2 Myr': dict(tau=.0002, pace=3.), 'steps half as long': dict(pace=3.)}
norm = lambda y: np.sqrt((y * y).sum(-1)); nfw = lambda x: np.log(1 + x) - x / (1 + x)
class Heavy:
    """a cluster: settled edge r2 (200 times the critical density of about z = 0.2)"""
    def __init__(s, lm): s.mb = 10**lm; s.r2 = (s.mb * 6.41 * G / (100 * h0**2 * 1.3))**(1 / 3); s.c = 4.5; s.rc = .12 * s.r2
    def m(s, r): x = np.minimum(r, 5 * s.r2); f = nfw(s.c * x / s.r2) / nfw(s.c); return s.mb * f * x / np.sqrt(x**2 + s.rc**2), 5.41 * s.mb * f
class Light:
    """a galaxy: ordinary and cold mass inside r; back = 0 no cold matter comes back, 1 as in refill.py, 2 as if the law had never been on"""
    def __init__(s, f, x, back):
        z = np.load(KZ / f'gal_{f}.npz'); w = np.load(KZ / f'refill_{f}.npz'); s.M, s.a = 10**x, SIZE[x] / 1.8153; s.lr = np.log(z['r']); s.on, s.off = z[f'{x:g} 300'][1], z[f'{x:g} 0'][1]; s.gas = np.maximum(z[f'{x:g} 300'][0] - s.M, 0); s.edge = float(z[f'{x:g} 300 edge']); s.t, s.w, s.back = w[f'{x:g} t'], w[f'{x:g} c'], back
    def m(s, r, since):
        if since is None or s.back == 0: c = s.on
        elif s.back == 2: c = s.off
        else: c = s.w[np.abs(s.t - min(since, s.t[-1] - .2)) < .25].mean(0)
        l = np.log(np.maximum(r, 1)); return s.M * r**2 / (r + s.a)**2 + np.interp(l, s.lr, s.gas), np.interp(l, s.lr, c) * np.minimum(r, 1)**3
def orbit(c, side, far, pace, dt=.0005):
    """leapfrog from far out to the nearest point, or to 300 kpc; kept where the galaxy has moved by pace kpc or 8 million years have gone"""
    acc = lambda p: -G * sum(c.m(norm(p))) / norm(p)**3 * p; pos = np.array([far, 0., 0.]); vel = np.array([0., side * np.sqrt(G * sum(c.m(far)) / far), 0.]); path = [pos]
    for n in range(18000):
        vel = vel + acc(pos) * dt / 2; pos = pos + vel * dt; vel = vel + acc(pos) * dt / 2; path.append(pos)
        if (pos @ vel > 0 and n > 100) or norm(pos) < 300: break
    path = np.array(path); keep = [0]; way = np.concatenate([[0], np.cumsum(norm(np.diff(path, axis=0)))])
    for n in range(1, len(path)):
        if way[n] - way[keep[-1]] >= pace or n - keep[-1] >= 16: keep.append(n)
    return path[keep], np.array(keep) * dt
def run(f, x, v=300., cl=14.25, side=.3, hard=1., back=1, tau=.02, pace=6., far=5000.):
    a0 = A0[f]; g, c = Light(f, x, back), Heavy(cl); eps = 1.5 * MARK * (v * KM)**2; path, tm = orbit(c, side, far, pace); D = norm(path); rng = np.random.default_rng(1); RR = np.array([SIZE[x], 10., 20., 30., 60., 100.]); u = rng.normal(size=(200, 3)); u /= norm(u)[:, None]; u = np.concatenate([u, -u])
    def step(X, q, n, since):
        P, dt = path[n], tm[min(n + 1, len(tm) - 1)] - tm[min(n, len(tm) - 2)]
        d = X - P; r = np.maximum(norm(d), 1e-3); R = np.maximum(norm(X), 1.); mg, mc = g.m(r, since), c.m(R); nb, nc = [-G * mg[i][..., None] * d / r[..., None]**3 - G * mc[i][..., None] * X / R[..., None]**3 for i in (0, 1)]
        a, cc = a0 * np.clip(2 * q - 1, 0, 1), np.clip(2 * q, 0, 1); Pn = nb + (1 - cc)[..., None] * nc; p = np.maximum(norm(Pn), 1e-12); A = Pn * (.5 + np.sqrt(.25 + a / p))[..., None]; Ag = (A * nc).sum(-1)
        T = np.maximum(G * sum(mg) / r**3, G * sum(mc) / R**3); ft = np.clip((T / MARK - .9) / .2, 0, 1); price = hard * Ag - (.5 * (1 - cc) * norm(nc)**2 if hard < 2 else 0); go = ((q > .5) | (eps * ft > price)) & (4 / SP**2 * cc * Ag < .13 * h0**2); k = np.exp(-dt / tau); return np.where(go, 1 - (1 - q) * k, q * k), A
    # when half the zone is gone: elements filling the zone at 30 times
    ks = np.unique(np.linspace(1, len(path) - 1, 30).astype(int)); ball = u[::4, None] * (g.edge * ((np.arange(8) + .5) / 8)**(1 / 3))[None, :, None]; X = path[ks][:, None, None] + ball[None]; q = (norm(X - path[0]) < g.edge) * 1.; near = []
    for n in range(0, len(path)):
        q, _ = step(X, q, n, None)
        for i in np.flatnonzero(ks == n): near.append((tm[n], (q[i] > .5).mean()))
    low = [t for t, y in near if y < .5]; t0 = low[0] if low else None; since = lambda n: None if t0 is None or tm[n] < t0 else tm[n] - t0
    # the pull on spheres round the galaxy at chosen distances from the cluster
    k = sorted({int(np.argmax(D <= max(z, D.min() * 1.0001))) for z in (4000., 3000., 2000., 1750., 1500., 1250., 1000.)}); X = path[k][:, None, None] + u[None, :, None] * RR[None, None, :, None]; q = (norm(X - path[0]) < g.edge) * 1.; dex, lit = {}, {}; alone = []
    for r in RR: y, z = [G * m / r**2 for m in g.m(r, None)]; alone.append(y / 2 + np.sqrt(y * y / 4 + a0 * y) if r < g.edge else y + z)
    for n in range(max(k) + 1):
        q, a = step(X, q, n, since(n))
        if n in k: i = k.index(n); lit[n] = (q[i] > .5).mean(0); dex[n] = np.log10(np.maximum(-(a[i] * u[:, None]).sum(-1).mean(0), 1e-9) / np.array(alone))
    inner = [n for n in k if D[n] <= 2001] or k[-1:]
    # what stays lit in the cluster: elements scattered round the path inside the settled edge
    s = np.flatnonzero(D < c.r2); share = 0.
    if len(s):
        N = 5000; j = rng.integers(s[0], len(path) - 1, N); w = rng.normal(size=(N, 3)); tv = path[j + 1] - path[j]; tv /= norm(tv)[:, None]; w -= (w * tv).sum(-1)[:, None] * tv; w /= norm(w)[:, None]; X = path[j] + w * (g.edge * np.sqrt(rng.random(N)))[:, None]; q = np.zeros(N)
        for n in range(max(s[0] - 100, 0), len(path)): q, _ = step(X, q, n, since(n))
        share = (q > .5).mean() * np.pi * g.edge**2 * 3 * 2 * c.r2 / (4 / 3 * np.pi * g.edge**3)
    return dict(share=share, D=D, k=k, lit=lit, re=np.mean([dex[n][0] for n in inner]), r=[np.mean([dex[n][i] for n in inner]) for i in (1, 2, 3)], t0=t0, peri=D.min())
if __name__ == '__main__' and sys.argv[1] == 'one':
    f, x, w = sys.argv[2], float(sys.argv[3]), ' '.join(sys.argv[4:]); q = run(f, x, **ROWS[w]); q['far'] = [(float(q['D'][n]), [float(y) for y in q['lit'][n]]) for n in q['k']]; [q.pop(z) for z in ('D', 'k', 'lit')]; q = {a: (b if isinstance(b, (list, type(None))) else float(b)) for a, b in q.items()}; (KZ / 'two').mkdir(exist_ok=True); (KZ / 'two' / f'{f}_{x:g}_{w.replace(" ", "_")}.json').write_text(json.dumps(q, default=float))
if __name__ == '__main__' and sys.argv[1] == 'tell':
    f = sys.argv[2]
    for w in ROWS:
        o = {x: KZ / 'two' / f'{f}_{x:g}_{w.replace(" ", "_")}.json' for x in SIZE}; three = (10.5, 11., 11.5)
        if not all(z.exists() for z in o.values()): print(f'== {f}, {w}: not all there yet'); continue
        o = {x: json.loads(z.read_text()) for x, z in o.items()}; z2 = np.mean([o[x]['re'] for x in three]); print(f'== {f}, {w}: Z1 phi {.44 * max(q["share"] for q in o.values()):.3f}; Z2 {z2:+.3f} dex, {abs(z2 - .005) / .03:.1f} errors; at 10, 20, 30 kpc ' + ' '.join(f'{np.mean([o[x]["r"][i] for x in three]):+.3f}' for i in range(3)))
        if w in ('main', 'answers in 2 Myr'):
            for x, q in o.items(): print(f'   10^{x:g}: half the zone gone after {q["t0"]} Gyr; nearest {q["peri"]:.0f} kpc; at the half-light radius {q["re"]:+.3f}; share lit at {SIZE[x]:g}, 10, 20, 30, 60, 100 kpc: ' + '; '.join(f'{d:.0f} kpc out ' + ' '.join(f'{y:.2f}' for y in l) for d, l in q['far'][:4]))
