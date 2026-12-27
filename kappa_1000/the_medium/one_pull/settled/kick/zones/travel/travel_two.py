"""Program two for LINE_TRAVEL.md: the same rule on round shells about the galaxy with Legendre polynomials (rest_two.py's solver, second_zones.py's galaxy and cluster). Tides from the pull by differences of a spline, not from a slope; the push from sums on finer shells, not from a grid.
python3 travel_two.py test | run <canonical|alt> <row> [<log mass> ...] | scan <canonical|alt> <log mark> [<log mass> ...]"""
import os, pathlib, sys, time
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ.setdefault(v, '1')
import numpy as np
from scipy.interpolate import UnivariateSpline
H = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(H.parent)); mine = sys.argv[1:]; sys.argv = ['x', 'none']
import rest_two as W, second_zones as Z
G, A0, SIZE, MARK = Z.G, Z.A0, Z.SIZE, Z.MARK; OUT = Z.KZ / 'travel'; DS = np.arange(2000., 999., -125.); LN = np.log(10)
ROWS = {'main': {}, 'all matter': dict(what=1, lo=12.75, hi=13.25), 'mark half': dict(lo=11.7, hi=12.), 'mark twice': dict(lo=12.3, hi=12.6), 'sharp': dict(lo=12.1, hi=12.2), 'together': dict(one=True), 'cluster 14': dict(cl=14.), 'cluster 14.5': dict(cl=14.5), 'no cold': dict(cold=0), 'all cold': dict(cold=2), 'bare': dict(bare=True), 'finer': dict(ns=560, nm=96, lmax=60, fine=(1000, 240, 180))}
_sh = {}
def shells(L, ns, nm, lmax):
    k = round(L, 3), ns, nm, lmax
    if k not in _sh: _sh.clear(); _sh[k] = W.Shells(1., L, ns, nm, lmax)
    return _sh[k]
class Lump:
    """pull/r and tide of a round body from a smoothing spline of log mass against log radius; tide = -(r/3) d(G m/r^3)/dr"""
    def __init__(s, m, a=.4, b=9000., at=0.): r = np.geomspace(a, b, 500); s.at = at; s.f = UnivariateSpline(np.log(r), np.log(np.maximum(m(r), 1e-9)), k=4, s=500 * .015**2); s.d = s.f.derivative()
    def __call__(s, d): l = np.log(np.maximum(d, .4)); q = G * np.exp(s.f(l) - 3 * l); return q, q * (1 - s.d(l) / 3)
def field(L, x, y):
    """ordinary pull and trace-free tide of all lumps at (x, y); log M"""
    gx = gy = a = b = c = f = 0.
    for u in L: X = x - u.at; d = np.maximum(np.hypot(X, y), .01); q, t = u(d); gx = gx - q * X; gy = gy - q * y; n2, m2 = (X / d)**2, (y / d)**2; a = a + t * (3 * n2 - 1); b = b + t * (3 * m2 - 1); c = c + 3 * t * X * y / d**2; f = f - t
    g2, tt = gx**2 + gy**2 + 1e-30, a * a + b * b + 2 * c * c + f * f + 1e-60; return gx, gy, a, b, c, f, g2, tt, 1.5 * np.log(g2) - np.log(G * tt / 6)
def on(lM, lo, hi): y = np.clip((lM / LN - lo) / (hi - lo), 0, 1); return 1 - 3 * y**2 + 2 * y**3, -6 * y * (1 - y) / ((hi - lo) * LN)
def energy(h, A, Ag, a0, one):
    """clock's energy at h and its change with h, pull held; the change by differences of the energy"""
    def E(h):
        c, a = (h, a0 * h) if one else (np.clip(2 * h, 0, 1), a0 * np.clip(2 * h - 1, 0, 1)); a = np.maximum(a, 1e-9 * a0); return c * Ag - a * A + a * a * np.log1p(A / a)
    d = 1e-5; l, r = np.clip(h - d, 0, 1), np.clip(h + d, 0, 1); return E(h), (E(r) - E(l)) / (r - l)
def heat(c, D): r = np.geomspace(D, 6000, 500); m = c.m(r); rho = np.gradient(m[0], r) / r**2; g = G * (m[0] + m[1]) / r**2; return np.trapz(rho * g, r) / rho[0]
class Rings:
    """shells for the push alone; psi of div grad psi = div(P + div Q) from sums over Q itself, never over its derivatives: twice by parts against each Legendre polynomial's own solution, whose kink gives back Q_rr as it stands"""
    def __init__(s, r0, r1, ns, nm, lmax):
        s.r = np.geomspace(r0, r1, ns); s.h = np.log(r1 / r0) / (ns - 1); s.u, s.w = W.leggauss(nm); s.sn = np.sqrt(1 - s.u**2); s.X, s.Y = s.r[:, None] * s.u, s.r[:, None] * s.sn; s.l = l = np.arange(lmax + 1); P, d = np.zeros((lmax + 1, nm)), np.zeros((lmax + 1, nm)); P[0] = 1; P[1] = s.u; d[1] = 1
        for n in range(2, lmax + 1): P[n] = ((2 * n - 1) * s.u * P[n - 1] - (n - 1) * P[n - 2]) / n; d[n] = d[n - 2] + (2 * n - 1) * P[n - 1]
        s.P, s.T = P, -s.sn * d; s.C = s.T * s.u / s.sn; s.TT = -s.C - (l * (l + 1))[:, None] * P; s.sig = np.where(l > 0, np.sinc(l / (lmax + 1.)), 1.)
    def psi(s, F, u):
        gx, gy, a, b, c, f, g2, tt, _ = F; k = 2 * u / tt; co, si = s.u[None], s.sn[None]; Qr = k * (co**2 * a + 2 * co * si * c + si**2 * b); Qt = k * (si**2 * a - 2 * co * si * c + co**2 * b); Qx = k * (co * si * (b - a) + (co**2 - si**2) * c); Qf = k * f; v = 3 * u / g2 * s.r[:, None]; Vr, Vt = v * (gx * co + gy * si), v * (gy * co - gx * si); m = lambda z, y: (z * s.w) @ y.T; l = s.l
        rP, xT, tT, tP, fP, fC, vP, vT = m(Qr, s.P), m(Qx, s.T), m(Qt, s.TT), m(Qt, s.P), m(Qf, s.P), m(Qf, s.C), m(Vr, s.P), m(Vt, s.T); side = lambda k1, k2: rP * k2 + 2 * xT * (k1 - 1) + tT + k1 * tP + k1 * fP + fC - k1 * vP - vT; Fi, Fo = side(l, l * (l - 1)), side(-(l + 1), (l + 1) * (l + 2)); I, J = np.zeros_like(Fi), np.zeros_like(Fo); q, z = np.exp(-(l + 1) * s.h), np.exp(-l * s.h)
        for i in range(1, len(s.r)): I[i] = q * I[i - 1] + s.h / 2 * (q * Fi[i - 1] + Fi[i])
        for i in range(len(s.r) - 2, -1, -1): J[i] = z * J[i + 1] + s.h / 2 * (z * Fo[i + 1] + Fo[i])
        return Qr - (((I + J) / 2) * s.sig) @ s.P
def still(f, x, D, lo=12., hi=12.3, what=0, one=False, cl=14.25, cold=1, bare=False, ns=360, nm=64, lmax=40, test=False, fine=(600, 160, 120)):
    a0 = A0[f]; g, c = Z.Light(f, x, cold), Z.Heavy(cl); since = 0. if cold == 2 else None; edge = g.edge; L = min(2.1 * edge, .8 * D); sh = shells(L, ns, nm, lmax)
    def mg(r): m = g.m(r, since); return (g.M * r**2 / (r + g.a)**2 if bare else m[0]), (0 * m[1] if cold == 0 else m[1])
    r = sh.r[:, None]; R = np.maximum(np.hypot(D - sh.X, sh.Y), 1.); m, M = mg(r * np.ones_like(sh.X)), c.m(R); n = [(-G * m[i] * sh.X / r**3 + G * M[i] * (D - sh.X) / R**3, -G * m[i] * sh.Y / r**3 - G * M[i] * sh.Y / R**3) for i in (0, 1)]; gc = W.polar(sh, n[1]); gN = [p + q for p, q in zip(W.polar(sh, n[0]), gc)]
    pick = (lambda z: z[0] + z[1]) if what else (lambda z: z[0]); B = [Lump(lambda r: pick(mg(r))), Lump(lambda r: pick(c.m(r)), 1., 20000., D)]; d = np.maximum(np.hypot(sh.sx, sh.sy), .4); e = np.maximum(np.hypot(D - sh.sx, sh.sy), 1.); T = np.maximum(G * sum(mg(d)) / d**3, G * sum(c.m(e)) / e**3); h = on(field(B, sh.sx, sh.sy)[-1], lo, hi)[0] * np.clip((T / MARK - .9) / .2, 0, 1)
    cc, al = (h, h) if one else (np.clip(2 * h, 0, 1), np.clip(2 * h - 1, 0, 1)); P = sh.solve(gN, gc, cc.mean((2, 3)), a0 * al.mean((2, 3)), np.zeros((2, ns, nm)), 1e-5, 500, a0)
    lit = on(field(B, sh.X, sh.Y)[-1], lo, hi)[0] > .5; far = lambda z: float((r * np.ones_like(lit))[z & lit].max()) if (z & lit).any() else 0.; reach = [far(sh.X > .8 * r), far(sh.Y > .8 * r), far(-sh.X > .8 * r)]
    # the push on shells of its own, finer about the edge: the edge is thin
    s2 = Rings(float(np.clip(.15 * min(q for q in reach if q) if any(reach) else 1., .5, 30.)), min(L, max(6 * reach[1], 12.)), *fine); r2 = s2.r[:, None]; ax, ay = sh.at(P, s2.X, s2.Y); m, M, R = mg(r2 * np.ones_like(s2.X)), c.m(np.maximum(np.hypot(D - s2.X, s2.Y), 1.)), np.maximum(np.hypot(D - s2.X, s2.Y), 1.); n = [(-G * m[i] * s2.X / r2**3 + G * M[i] * (D - s2.X) / R**3, -G * m[i] * s2.Y / r2**3 - G * M[i] * s2.Y / R**3) for i in (0, 1)]; ax, ay = ax + n[0][0] + n[1][0], ay + n[0][1] + n[1][1]
    A = np.hypot(ax, ay); Ag = ax * n[1][0] + ay * n[1][1]; F = field(B, s2.X, s2.Y); h, dh = on(F[-1], lo, hi); e0, e1 = energy(h, A, Ag, a0, one); psi = s2.psi(F, e1 * dh); N = np.gradient((psi * s2.w).sum(1) / 2, s2.r)[:, None] * np.ones_like(psi); vol = 2 * np.pi * r2**3 * s2.h * s2.w
    if test: return s2, B, h, A, Ag, psi, vol, a0, c
    RR = np.array([SIZE[x], 10., 20., 30.]); inward = lambda y, u: np.interp(np.log(RR), np.log(u.r), -(y * u.w).sum(1) / 2); vs = 2 * np.pi * r**3 * sh.h * sh.w; k = (h > .001) & (h < .999) & (r2 < .95 * s2.r[-1]); hot = heat(c, D); low = top = 0.
    if k.any(): o = np.argsort(psi[k]); v = np.cumsum((vol * np.ones_like(psi))[k][o]); low, top = np.interp([.1, .9], v / v[-1], psi[k][o]) / hot
    want = []
    for q in RR: y = G * g.m(q, None)[0] / q**2; want.append(y / 2 + np.sqrt(y * y / 4 + a0 * y))
    return dict(got=inward(gN[0] + P[0], sh), more=inward(-N, s2), ref=np.array(want), share=float((vs * (lit & (r < edge))).sum() / (4 / 3 * np.pi * edge**3)), depth=-low, hill=top, reach=reach, left=float(sh.left), fill=float((vol * k).sum()))
def run(f, x, **k):
    o = [still(f, x, D, **k) for D in DS]; lg = lambda y: np.log10(np.maximum(y / o[0]['ref'], .01)); got, more = (np.array([y[z] for y in o]) for z in ('got', 'more')); return dict(n=[max(y['share'] for y in o), *lg(got).mean(0)], pushed=lg(got + more).mean(0), each=lg(got), left=max(y['left'] for y in o), **{z: [y[z] for y in o] for z in ('depth', 'hill', 'reach', 'fill')})
if __name__ == '__main__' and mine and mine[0] in ('run', 'scan'):
    from travel_one import tell
    OUT.mkdir(exist_ok=True); f, w = mine[1:3]; k = ROWS[w] if mine[0] == 'run' else dict(lo=float(w) - .15, hi=float(w) + .15); w = w if mine[0] == 'run' else f'scan {w}'
    for x in [float(y) for y in mine[3:]] or list(SIZE): t = time.time(); o = run(f, x, **k); tell(f, w, x, o, time.time() - t); np.savez(OUT / f'two_{f}_{w.replace(" ", "_")}_{x:g}.npz', **o)
if __name__ == '__main__' and mine and mine[0] == 'test':
    f = 'canonical'; a0 = A0[f]; P = Lump(lambda r: 1e11 * r**0); X, Y = np.array([30., -50., 1.]), np.array([5., 40., 80.]); print('(a) a point of 1e11 reads ' + ' '.join(f'{v:.4f}' for v in np.exp(field([P], X, Y)[-1]) / 1e11) + ' of its mass')
    g, c = Z.Light(f, 11., 1), Z.Heavy(14.25); B = [Lump(lambda r: g.m(r, None)[0]), Lump(lambda r: c.m(r)[0], 1., 20000., 1500.)]; rng = np.random.default_rng(4); X, Y = rng.uniform(-150, 150, 400), rng.uniform(8, 150, 400); e = .5; gg = lambda x, y: field(B, x, y)[:2]; q = field(B, X, Y); ax, ay = [(p - m) / 2 / e for p, m in zip(gg(X + e, Y), gg(X - e, Y))]; bx, by = [(p - m) / 2 / e for p, m in zip(gg(X, Y + e), gg(X, Y - e))]; tr = (ax + by + q[1] / Y) / 3; t2 = (ax - tr)**2 + (by - tr)**2 + 2 * ay**2 + (q[1] / Y - tr)**2; z = q[7] / t2; print(f'    beside a galaxy in a cluster, tide by differences of the pull against the tide used, reading: middle {np.median(z):.4f}, nine in ten within {np.quantile(np.abs(z - 1), .9):.4f}')
    for x in (10., 11.):
        g = Z.Light(f, x, 1); sh = shells(2.1 * g.edge, 360, 64, 40); r = sh.r[:, None]; m = g.m(r * np.ones_like(sh.X), None); gc = (-G * m[1] / r**2, 0 * m[1]); gN = (-G * (m[0] + m[1]) / r**2, 0 * m[0]); q = (np.hypot(sh.sx, sh.sy) < g.edge) * 1.; q = q.mean((2, 3)); P = sh.solve(gN, gc, q, a0 * q, np.zeros((2, 360, 64)), 1e-5, 800, a0); a = -((gN[0] + P[0]) * sh.w).sum(1) / 2; o = []
        for R in (SIZE[x], 10., 20., 30.): y = G * g.m(R, None)[0] / R**2; o.append(np.interp(np.log(R), np.log(sh.r), a) / (y / 2 + np.sqrt(y * y / 4 + a0 * y)))
        print(f'(b) alone, 10^{x:g}: pull over the law\'s at the half-light radius, 10, 20, 30 kpc: ' + ' '.join(f'{v:.4f}' for v in o))
    for x, D in ((11., 1500.), (10.5, 1000.)):
        sh, B, h, A, Ag, psi, vol, a0, c = still(f, x, D, test=True); hot = heat(c, D)
        for name, j in (('ahead', int(np.argmax(sh.u))), ('behind', int(np.argmin(sh.u)))):
            i = np.where((h[:, j] > .02) & (h[:, j] < .98) & (sh.r < .5 * sh.r[-1]))[0]; o = []
            for k in i[[len(i) // 6, len(i) // 2, -len(i) // 6]]:
                y, w = sh.r[k] * np.sign(sh.u[j]), 6.; N = lambda d: (G * 1e6 / (d * d + w * w)**1.5, G * 1e6 * d * d / (d * d + w * w)**2.5); N.at = y; h2 = on(field(B + [N], sh.X, sh.Y)[-1], 12., 12.3)[0]; dE = ((energy(h2, A, Ag, a0, False)[0] - energy(h, A, Ag, a0, False)[0]) * vol)[sh.r < .9 * sh.r[-1]].sum() / (4 * np.pi * G); q = (1 + ((sh.X - y)**2 + sh.Y**2) / w**2)**-2.5 * vol; o.append(f'at {y:.0f} kpc {-dE / 1e6 / hot:+.3f} and {-(q * psi).sum() / q.sum() / hot:+.3f}')
            print(f'(c) push, 10^{x:g} at {D:.0f} kpc, lump {name}: depth over the heat of the gas from the energy counted again, and from psi: ' + ', '.join(o), flush=True)
