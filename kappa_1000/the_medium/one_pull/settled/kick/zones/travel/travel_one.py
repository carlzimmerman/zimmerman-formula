"""Program one for LINE_TRAVEL.md: a galaxy in a cluster whose zone is set at each place by how heavy the matter around reads there. Galaxy, cluster and solver: rest_one.py's (fall.py's grid).
python3 travel_one.py test | run <canonical|alt> <row> [<log mass> ...] | scan <canonical|alt> <log mark> [<log mass> ...]"""
import math, os, pathlib, sys, time
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ.setdefault(v, '1')
import numpy as np
from scipy.linalg import solveh_banded
H = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(H.parent)); mine = sys.argv[1:]; sys.argv = ['x']
import rest_one as O
G, A0 = O.G, O.A0; OUT = H.parents[6] / '_external_data' / 'kick_zones' / 'travel'; W = .3 * math.log(10); DS = np.arange(2000., 999., -125.)
LO, HI = 12., 12.3
ROWS = {'main': {}, 'all matter': dict(what='all', lo=12.75, hi=13.25), 'mark half': dict(lo=LO - .3, hi=HI - .3), 'mark twice': dict(lo=LO + .3, hi=HI + .3), 'sharp': dict(lo=12.1, hi=12.2), 'together': dict(order='together'), 'cluster 14': dict(cl=14.), 'cluster 14.5': dict(cl=14.5), 'no cold': dict(cold='none'), 'all cold': dict(cold='all'), 'bare': dict(own='bare'), 'finer': dict(nx=600)}
class Body:
    """a round body's own pull and tide (without its trace) at a distance: g = G m/d^2, s = G m/d^3 (1 - slope/3), slope of m smoothed over a third of an e-fold and at most 2 at the very middle, and m put together again from it, so that pull and tide belong together"""
    def __init__(s, r, m, at=0.):
        s.l = np.log(r); s.at = at; m = np.maximum(m, 1e-20); a = np.gradient(np.log(m), s.l); k = max(int(.33 / (s.l[1] - s.l[0])) // 2, 1); a = np.convolve(np.pad(a, k, 'edge'), np.ones(2 * k + 1) / (2 * k + 1), 'valid'); a = np.clip(np.where(r < 3, np.minimum(a, 2.), a), 0, 2.95); I = np.concatenate([[0], np.cumsum((a[1:] + a[:-1]) / 2 * np.diff(s.l))]); s.a = a; s.lm = I + (np.log(m) - I)[(r > 5) & (r < 500)].mean()
    def gs(s, d): l = np.log(np.maximum(d, 1e-2)); a = np.interp(l, s.l, s.a); lm = np.interp(l, s.l, s.lm) + np.where(l < s.l[0], 2 * (l - s.l[0]), 0); g = G * np.exp(lm - 2 * l); return g, g * np.exp(-l) * (1 - a / 3)
def grid_body(b, k, at=0.): r = np.geomspace(1., 8000., 700); m = sum(b.g(r, j) for j in k) * r**2 / G; return Body(r, np.maximum.accumulate(m), at)
class Read:
    """pull g and tide t of all bodies at places (x along the line to the cluster, p away from it); M = g^3/(G s^2), s^2 = t:t/6"""
    def __init__(s, bodies, x, p):
        gx = gp = xx = pp = xp = ff = 0.
        for b in bodies: X = x - b.at; d = np.maximum(np.hypot(X, p), 1e-3); g, q = b.gs(d); n, m = X / d, p / d; gx, gp = gx - g * n, gp - g * m; xx, pp, xp, ff = xx + q * (3 * n * n - 1), pp + q * (3 * m * m - 1), xp + q * 3 * n * m, ff - q
        s.gx, s.gp, s.xx, s.pp, s.xp, s.ff = gx, gp, xx, pp, xp, ff; s.g2 = gx**2 + gp**2 + 1e-30; s.tt = xx**2 + pp**2 + 2 * xp**2 + ff**2 + 1e-60; s.lM = 1.5 * np.log(s.g2) - np.log(s.tt / 6) - math.log(G)
def step(lM, lo, hi):
    """how much the place is on, and how that changes with log M"""
    d = (hi - lo) * math.log(10); y = np.clip((lM - lo * math.log(10)) / d, 0, 1); return 1 - y * y * (3 - 2 * y), -6 * y * (1 - y) / d
def shares(h, a0, order): return (h, a0 * h) if order == 'together' else (np.minimum(1, 2 * h), a0 * np.maximum(2 * h - 1, 0))
def law_cost(A, a): x = A / np.maximum(a, 1e-12); return -A + 2 * a * np.log1p(x) - A / (1 + x)
def cost(h, A, Ag, a0, order):
    """the clock's energy with h, and its change with h, at a fixed pull A; times 4 pi G"""
    c, a = shares(h, a0, order); e = c * Ag - np.where(a > 0, a * A - a * a * np.log1p(A / np.maximum(a, 1e-12)), 0)
    if order == 'together': return e, Ag + a0 * law_cost(A, a)
    return e, np.where(h < .5, 2 * Ag, 2 * a0 * law_cost(A, a))
def poisson(s, Vx, Vr):
    """potential whose push is the part of V without curl: div grad psi = div V, zero at the edge of the box"""
    nx, nr = s.nx, s.nr; wx, wr = s.ax / s.hx, s.ar / s.hr; dia = wx[1:] + wx[:-1] + wr; dia[:, 1:] += wr[:, :-1]; f = s.ar * Vr; y = -(s.ax[1:] * Vx[1:] - s.ax[:-1] * Vx[:-1]) - f; y[:, 1:] += f[:, :-1]
    B = np.zeros((nr + 1, nx * nr)); B[0] = dia.ravel(); z = -wr.copy(); z[:, -1] = 0; B[1] = z.ravel(); B[nr, :-nr] = -wx[1:-1].ravel(); return solveh_banded(B, y.ravel(), lower=True, overwrite_ab=True, check_finite=False).reshape(nx, nr)
def push(s, R, u):
    """psi from u = e' dh/dlnM"""
    k = 2 * u / R.tt; Q = [k * R.xx, k * R.pp, k * R.xp, k * R.ff]; P = 3 * u * R.gx / R.g2, 3 * u * R.gp / R.g2; r = s.R[None]; Vx, Vr = np.zeros((s.nx + 1, s.nr)), np.zeros((s.nx, s.nr))
    f = lambda y: (y[1:] + y[:-1]) / 2; up = lambda y: np.concatenate([(y[:, 1:] + y[:, :-1]) / 2, y[:, -1:] * 0], 1); rf = s.rf[None, 1:]
    q = up(Q[2]) * rf; qa = np.concatenate([np.zeros((s.nx, 1)), q], 1); dxp = np.diff(qa, axis=1) / (np.diff(s.rf)[None] * r); Vx[1:-1] = f(P[0]) + np.diff(Q[0], axis=0) / np.diff(s.x)[:, None] + f(dxp)
    dx = np.gradient(Q[2], s.x, axis=0); Vr[:, :-1] = ((P[1] + dx)[:, 1:] + (P[1] + dx)[:, :-1]) / 2 + np.diff(Q[1] * r, axis=1) / np.diff(s.R)[None] / rf[:, :-1] - ((Q[3] / r)[:, 1:] + (Q[3] / r)[:, :-1]) / 2; return poisson(s, Vx, Vr)
def heat(c, D): r = np.geomspace(D, 6000, 400); m = c.g(r, 0) * r**2 / G; rho = np.maximum(np.gradient(m, r) / r**2, 1e-9); return float(np.trapz(rho * (c.g(r, 0) + c.g(r, 1)), r) / rho[0])
def bodies(gal, cl, D, what): k = (0,) if what == 'b' else (0, 1); return [grid_body(gal, k)] + ([grid_body(cl, k, D)] if cl is not None else [])
def galaxy(f, x, cold='on', own='gas'):
    g = O.Galaxy(f, x, 'all' if cold == 'all' else 'none'); b = g.at(0.)
    if cold == 'none': b = O.Round(g.r, g.mb, 0 * g.mb)
    if own == 'bare': M = 10**x; b = O.Round(g.r, M * g.r**2 / (g.r + O.RE[x] / 1.8153)**2, b.m[1])
    return g, b
def still(f, x, D, lo=LO, hi=HI, what='b', order='cold first', cl=14.25, cold='on', own='gas', nx=400, whole=False, test=None):
    """one still picture: pull inward at the four radii over the same galaxy's alone (log), with and without the push, the share of its lone zone lit, the depth of the push over the heat of the gas"""
    a0 = A0[f]; g, b = galaxy(f, x, cold, own); c = O.cluster(f, cl) if D else None; L = min(2 * g.edge, .8 * D) if D else 2 * g.edge; s = O.Sky(L, a0, nx, nx // 2); lone = O.Round(g.r, g.mb, g.on); q = (np.hypot(s.X, s.P) < g.edge) * 1.
    if whole: s.solve((q, a0 * np.maximum(q, 1e-5)), lone, None, 0, 200, 1e-6); return [s.inward(R) for R in O.RAD(x)], lone
    B = bodies(b, c, D, what); w = np.array([-1 / 3, 0, 1 / 3]); xs = (s.x[:, None] + w * np.diff(s.xf)[:, None])[:, None, :, None]; rs = (s.R[:, None] + w * np.diff(s.rf)[:, None])[None, :, None, :]; d = np.hypot(xs, rs); T = np.maximum((b.g(d, 0) + b.g(d, 1)) / d, 0.); e = np.hypot(D - xs, rs); T = np.maximum(T, (c.g(e, 0) + c.g(e, 1)) / e); ft = np.clip((T / O.MARK - .9) / .2, 0, 1)
    hs = step(Read(B, xs, rs).lM, lo, hi)[0] * ft; cc, al = shares(hs, a0, order); s.solve((cc.mean((2, 3)), np.maximum(al.mean((2, 3)), 1e-5 * a0)), b, c, D, 200, 1e-5); got = np.array([s.inward(R) for R in O.RAD(x)])
    R = Read(B, s.X, s.P); h, dh = step(R.lM, lo, hi); (_, _), (kx, kr) = s.pulls(s.X, s.P, b, c, D); A = np.hypot(s.Ax, s.Ar); Ag = s.Ax * kx + s.Ar * kr; e0, e1 = cost(h, A, Ag, a0, order); psi = push(s, R, e1 * dh); vol = s.V * 2 * math.pi; dd = np.hypot(s.X, s.P); edge = (h > .001) & (h < .999) & (dd < .95 * L)
    if test is not None: return s, R, B, h, A, Ag, psi, vol, a0
    Ax, Ar = s.Ax, s.Ar; s.Ax, s.Ar = -np.gradient(psi, s.x, axis=0), -np.gradient(psi, s.R, axis=1); more = np.array([s.inward(r) for r in O.RAD(x)]); s.Ax, s.Ar = Ax, Ar; hot = heat(c, D)
    if edge.any(): o = np.argsort(psi[edge]); v = np.cumsum(vol[edge][o]); v /= v[-1]; low, top = np.interp([.1, .9], v, psi[edge][o]) / hot
    else: low = top = 0.
    on = h > .5; far = lambda m: float(dd[m & on].max()) if (m & on).any() else 0.; return dict(got=got, more=more, share=float((vol * on)[dd < g.edge].sum() / (4 / 3 * math.pi * g.edge**3)), depth=-low, hill=top, reach=[far(s.X > .8 * dd), far(s.P > .8 * dd), far(-s.X > .8 * dd)], left=s.left, fill=float(vol[edge].sum()))
def run(f, x, **k):
    ref, _ = still(f, x, 0, whole=True, nx=k.get('nx', 400)); o = [still(f, x, D, **k) for D in DS]; got, more = (np.array([y[z] for y in o]) for z in ('got', 'more')); lg = lambda y: np.log10(np.maximum(y / np.array(ref), .01)); return dict(n=[max(y['share'] for y in o), *lg(got).mean(0)], pushed=lg(got + more).mean(0), depth=[y['depth'] for y in o], hill=[y['hill'] for y in o], reach=[y['reach'] for y in o], left=max(y['left'] for y in o), fill=[y['fill'] for y in o], each=lg(got))
def tell(f, w, x, o, sec):
    print(f'== {f}, {w}, 10^{x:g} Msun [{sec:.0f} s]: share of its lone zone lit {o["n"][0]:.4f}; reach in front, at the side, behind, kpc, at 2000, 1500, 1000: ' + '; '.join(' '.join(f'{y:.0f}' for y in o['reach'][i]) for i in (0, 4, 8)) + '; pull at the half-light radius, 10, 20, 30 kpc, dex ' + ' '.join(f'{y:+.3f}' for y in o['n'][1:]) + ', with the push ' + ' '.join(f'{y:+.3f}' for y in o['pushed']) + '; trough over the heat of the gas at 2000, 1500, 1000 ' + ' '.join(f'{o["depth"][i]:.1f}' for i in (0, 4, 8)) + ', hill ' + ' '.join(f'{o["hill"][i]:.1f}' for i in (0, 4, 8)) + f'; left {o["left"]:.0e}', flush=True)
if __name__ == '__main__' and mine and mine[0] in ('run', 'scan'):
    OUT.mkdir(exist_ok=True); f, w = mine[1:3]; k = ROWS[w] if mine[0] == 'run' else dict(lo=float(w) - .15, hi=float(w) + .15, nx=240); w = w if mine[0] == 'run' else f'scan {w}'
    for x in [float(y) for y in mine[3:]] or list(O.RE): t = time.time(); o = run(f, x, **k); tell(f, w, x, o, time.time() - t); np.savez(OUT / f'one_{f}_{w.replace(" ", "_")}_{x:g}.npz', **o)
if __name__ == '__main__' and mine and mine[0] == 'test':
    law = lambda g, a: g / 2 + np.sqrt(g * g / 4 + a * g); a = A0['canonical']; r = np.geomspace(1, 8000, 700); P = Body(r, 0 * r + 1e11); X, Y = np.array([30., -50., 0.]), np.array([5., 40., 80.]); print('(a) a point of 1e11 reads ' + ' '.join(f'{y:.4f}' for y in np.exp(Read([P], X, Y).lM) / 1e11) + ' of its mass')
    g, b = galaxy('canonical', 11.); c = O.cluster('canonical', 14.25); B = bodies(b, c, 1500., 'b'); e = 3.; rng = np.random.default_rng(3); X, Y = rng.uniform(-150, 150, 400), rng.uniform(8, 150, 400); u = Read(B, X, Y); pull = lambda x, y: (lambda q: (q.gx, q.gp))(Read(B, x, y)); dx = [(p - m) / 2 / e for p, m in zip(pull(X + e, Y), pull(X - e, Y))]; dy = [(p - m) / 2 / e for p, m in zip(pull(X, Y + e), pull(X, Y - e))]; tr = (dx[0] + dy[1] + u.gp / Y) / 3; t2 = (dx[0] - tr)**2 + (dy[1] - tr)**2 + 2 * dy[0]**2 + (u.gp / Y - tr)**2; q = np.exp(np.log(u.tt) - np.log(t2)); print(f'    beside a galaxy in a cluster, tide by differences of the pull against the tide used, reading: middle {np.median(q):.4f}, nine in ten within {np.quantile(np.abs(q - 1), .9):.4f}')
    for x in (10., 11.): ref, lone = still('canonical', x, 0, whole=True); print(f'(b) alone, 10^{x:g}: pull over the law\'s at ' + ' '.join(f'{v:g}' for v in O.RAD(x)) + ' kpc: ' + ' '.join(f'{y / law(lone.g(np.array(v), 0), a):.4f}' for y, v in zip(ref, O.RAD(x))))
    for x, D in ((11., 1500.), (10.5, 1000.)):
        s, R, B, h, A, Ag, psi, vol, a0 = still('canonical', x, D, nx=600, test=1); d = np.hypot(s.X, s.P)
        for name, at in (('ahead', 1.), ('behind', -1.)):
            line = np.where((h[:, 0] > .02) & (h[:, 0] < .98) & (at * s.x > 5))[0]; o = []
            for i in line[[len(line) // 6, len(line) // 2, -len(line) // 6]]:
                y = float(s.x[i]); w = 6.; rr = np.geomspace(.05, 8000, 1500); m = 1e6 * (rr**3 / (rr**2 + w**2)**1.5); N = Body(rr, m, y); N.a = 3 * w * w / (rr**2 + w**2); N.gs = (lambda z, N=N: (lambda l: (G * np.exp(np.interp(l, N.l, N.lm) - 2 * l), G * np.exp(np.interp(l, N.l, N.lm) - 3 * l) * (1 - np.interp(l, N.l, N.a) / 3)))(np.log(np.maximum(z, .05)))); h2 = step(Read(B + [N], s.X, s.P).lM, LO, HI)[0]; dE = ((cost(h2, A, Ag, a0, '')[0] - cost(h, A, Ag, a0, '')[0]) * vol)[d < .95 * s.xf[-1]].sum() / (4 * math.pi * G); q = 3 * 1e6 / (4 * math.pi * w**3) * (1 + ((s.X - y)**2 + s.P**2) / w**2)**-2.5 * vol; hot = heat(O.cluster('canonical', 14.25), D) * 1e6; o.append(f'at {y:.0f} kpc {-dE / hot:+.3f} and {-(q * psi).sum() / hot:+.3f}')
            print(f'(c) push, 10^{x:g} at {D:.0f} kpc, lump {name}: depth over the heat of the gas from the energy counted again, and from psi: ' + ', '.join(o), flush=True)
