"""Star-by-star program. Units: first tidal radius = 1, first mass = 1, 1/time^2 = 4 A W."""
import numpy as np, ctypes, os, sys, time
from scipy.linalg import expm
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../..'))
EXT = os.path.join(ROOT, '_external_data/tid1_blind')
A, Bo = 15.3, -11.9
W0 = A - Bo
K2 = 4 * A * W0
K = np.sqrt(K2)                       # km/s/kpc
G = 4.30091e-3
NU2 = 4 * np.pi * G * 0.1 * 1e6 / K2
W = W0 / K
TMYR = 977.79 / K
lib = ctypes.CDLL(EXT + '/nb.dylib')


def linmat():
    L = np.zeros((6, 6))
    L[0, 3] = L[1, 4] = L[2, 5] = 1
    L[3, 0] = 1
    L[3, 4] = 2 * W
    L[4, 3] = -2 * W
    L[5, 2] = -NU2
    return L


def run(x, m, dt=1 / 1024, T=25., every=0.75, eps=0.01, a0=0.):
    x = np.ascontiguousarray(x, float).copy()
    m = np.ascontiguousarray(m, np.float32)
    n = len(m)
    ne = int(round(every / dt))
    ns = int(round(T / dt)) // ne * ne
    out = np.zeros((ns // ne, n, 6))
    P = np.ascontiguousarray(expm(linmat() * dt))
    p = lambda z: z.ctypes.data_as(ctypes.c_void_p)
    lib.run(ctypes.c_int(n), p(x), p(m), ctypes.c_double(eps), ctypes.c_double(dt), ctypes.c_long(ns), ctypes.c_int(ne), p(P), ctypes.c_double(a0), p(out))
    return out


def jacobi(x, m, eps=0.01):
    d = x[:, None, :3] - x[None, :, :3]
    w = m[:, None] * m[None] / np.sqrt((d**2).sum(-1) + eps**2)
    np.fill_diagonal(w, 0)
    return 0.5 * (m * (x[:, 3:]**2).sum(1)).sum() - 0.5 * w.sum() + 0.5 * (m * (-x[:, 0]**2 + NU2 * x[:, 2]**2)).sum()


def masses(n, rng):
    """0.15 to 2.5 suns, slope -1.3 below 0.5 and -2.3 above"""
    g = np.geomspace(.15, 2.5, 2000)
    f = np.where(g < .5, g**-1.3, .5 * g**-2.3)
    c = np.cumsum(f * np.gradient(g))
    return np.interp(rng.random(n), c / c[-1], g)


def birth(rng, n, rh, q, spin, a0=0.):
    """Plummer ball, half mass in rh, cut at 1; round speeds from its own pull; q = speeds over balance"""
    b = rh / 1.305
    r = np.empty(0)
    while len(r) < n:
        t = b / np.sqrt(rng.random(4 * n)**(-2 / 3) - 1)
        r = np.r_[r, t[t < 1]]
    r = r[:n]
    u = rng.normal(size=(n, 3))
    u /= np.linalg.norm(u, axis=1)[:, None]
    gr = np.geomspace(1e-3, 1, 800)
    gn = gr / (gr**2 + b * b)**1.5 * (1 + b * b)**1.5
    g = .5 * (gn + np.sqrt(gn**2 + 4 * gn * a0)) if a0 > 0 else gn
    rho = (gr**2 + b * b)**-2.5
    f = rho * g
    I = np.r_[np.cumsum((.5 * (f[1:] + f[:-1]) * np.diff(gr))[::-1])[::-1], 0]
    s = np.sqrt(I / rho)
    v = rng.normal(size=(n, 3))
    nv = np.linalg.norm(v, axis=1)
    v *= np.where(nv > 2.4, 2.4 / nv, 1)[:, None]
    v *= (np.interp(r, gr, s) * q)[:, None]
    x = u * r[:, None]
    if spin:                          # no turning as seen from far away
        v[:, 0] += W * x[:, 1]
        v[:, 1] -= W * x[:, 0]
    m = masses(n, rng)
    mm = m.mean()
    m = m / m.sum()
    x -= (m[:, None] * x).sum(0)
    v -= (m[:, None] * v).sum(0)
    return np.c_[x, v], m, mm


def test():
    x0 = np.array([[.3, .2, .1, .05, -.1, .2]])
    o = run(x0, np.array([0.]), T=24)
    k = np.sqrt(4 * W * W - 1)
    x, y, z, vx, vy, vz = x0[0]
    t = np.arange(1, 33) * .75
    C = vy + 2 * W * x
    xg = 2 * W * C / k**2
    ex = xg + (x - xg) * np.cos(k * t) + vx / k * np.sin(k * t)
    ey = y + C * t - 2 * W * (xg * t + (x - xg) * np.sin(k * t) / k + vx / k**2 * (1 - np.cos(k * t)))
    n = np.sqrt(NU2)
    ez = z * np.cos(n * t) + vz / n * np.sin(n * t)
    print('lone star against the written-out epicycle, largest miss (tidal radii):', np.abs(o[:, 0, :3] - np.c_[ex, ey, ez]).max())
    x0 = np.array([[1., 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0]])
    o = run(x0, np.array([0., 1.]), T=2.25, eps=1e-4)
    print('star at the door after 54 Myr: moved', np.linalg.norm(o[-1, 0, :3] - x0[0, :3]))
    rng = np.random.default_rng(5)
    for rh, n in ((.15, 300), (.15, 1000), (.35, 600)):
        X, m, _ = birth(rng, n, rh, 1.05, 0)
        for dt in (1 / 1024, 1 / 2048):
            t0 = time.time()
            o = run(X, m, dt=dt, T=7.5)
            e = [jacobi(X, m)] + [jacobi(q, m) for q in o]
            print('rh %.2f n %d dt 1/%d: Jacobi energy %.5f -> %.5f, worst change %.5f (%.0f s)' % (rh, n, 1 / dt, e[0], e[-1], np.abs(np.array(e) - e[0]).max(), time.time() - t0), flush=True)


def one(kind, i):
    fn = '%s/%s_%03d.npz' % (EXT, kind, i)
    if os.path.exists(fn):
        return
    rng = np.random.default_rng({'lib1': 1000, 'lib2': 5000, 'law': 9000}[kind] + i)
    a0, eps, lu = 0., .01, lambda a, b: np.exp(rng.uniform(np.log(a), np.log(b)))
    if kind == 'lib1':
        n = int(lu(200, 1300)); rh = lu(.12, .5); q = rng.uniform(.95, 1.35); sp = i % 2
    if kind == 'lib1' and i >= 96:            # wide and heavy ones, asked for by the real sizes
        n = int(lu(500, 1600)); rh = lu(.35, .65); q = rng.uniform(.95, 1.2)
    if kind == 'lib2':
        n = int(lu(250, 1100)); rh = lu(.18, .42); q = rng.uniform(1., 1.2); sp = 1
    if kind == 'lib2' and i >= 96:            # wide ones, else the skies are smaller than the real clusters
        n = int(lu(400, 1300)); rh = lu(.38, .65); q = rng.uniform(1., 1.2)
    if kind == 'law':
        n = 600; rh = lu(.2, .55); q = rng.uniform(.95, 1.2); sp = 1; Ms = lu(100, 2500); eps = .03
        rj = (G * Ms / (K2 * 1e-6))**(1 / 3)
        a0 = 3703. / (rj * 1e-3 * K2)
    X, m, mm = birth(rng, n, rh, q, sp, a0)
    t0 = time.time()
    o = run(X, m, eps=eps, a0=a0, dt=1 / 512 if i >= 96 else 1 / 1024)
    np.savez_compressed(fn, x=o.astype(np.float32), m=m, mm=mm, rh=rh, q=q, sp=sp, a0=a0, Ms=Ms if kind == 'law' else n * mm)
    print(kind, i, n, '%.2f %.2f %.0fs' % (rh, q, time.time() - t0), flush=True)


if __name__ == '__main__':
    if sys.argv[1] == 'test':
        test()
    else:
        for i in range(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])):
            one(sys.argv[1], i)
