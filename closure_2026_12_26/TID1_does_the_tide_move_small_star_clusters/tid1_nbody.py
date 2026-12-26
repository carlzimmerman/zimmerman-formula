"""TID1: a library of made-up small star clusters in the Galaxy's tide. Plain Newton, every star pulls every star, no push, no law, no hidden matter. No real motion is used or opened.
python3 -B tid1_nbody.py run <part> <parts> [suffix] [local density] -> _external_data/tid1/lib<suffix>_*.npz ; "energy" -> check that the energy is kept.
Units: pc, km/s, solar masses; time in pc/(km/s) = 0.9778 million years. x away from the Galaxy's centre, y along its turning, z out of the disc; the frame turns with the cluster."""
import ctypes, os, sys, subprocess, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); BIG = os.path.join(HERE, "..", "..", "_external_data", "tid1"); G = 4.30091e-3; MYR = .977792
A_, B_ = 15.3e-3, -11.9e-3; OM = A_ - B_; TX = 4 * A_ * OM; nu2 = lambda rho=.1: 4 * np.pi * G * rho - 2 * (A_ ** 2 - B_ ** 2)      # Oort's numbers; stars and gas near the Sun 0.1 Msun/pc^3
_P = ctypes.POINTER(ctypes.c_double)
def C():
    f = os.path.join(BIG, "libtid1.dylib")
    if not os.path.exists(f) or os.path.getmtime(f) < os.path.getmtime(os.path.join(HERE, "tid1_nbody.c")): subprocess.check_call(["clang", "-O3", "-ffast-math", "-march=native", "-shared", "-fPIC", "-o", f, os.path.join(HERE, "tid1_nbody.c")])
    return ctypes.CDLL(f)
def run(x, v, m, dt, ns, every, eps=.03, om=OM, tx=TX, n2=None):
    n = len(m); x, v, m = (np.ascontiguousarray(a, float) for a in (x, v, m)); o = np.empty((ns // every, n, 6)); f = lambda a: a.ctypes.data_as(_P); c = ctypes.c_double
    C().run(n, f(x), f(v), f(m), c(dt), ns, every, c(eps ** 2), c(om), c(tx), c(nu2() if n2 is None else n2), f(o)); return o
def imf(n, g, lo=.1, hi=4.):
    """Kroupa's mix of star masses"""
    a, b = 1.3, 2.3; k = .5 ** (b - a); I = (.5 ** (1 - a) - lo ** (1 - a)) / (1 - a); J = k * (hi ** (1 - b) - .5 ** (1 - b)) / (1 - b); f = I / (I + J); u = g.random(n)
    return np.where(u < f, (lo ** (1 - a) + u / f * (.5 ** (1 - a) - lo ** (1 - a))) ** (1 / (1 - a)), (.5 ** (1 - b) + np.maximum(u - f, 0) / (1 - f) * (hi ** (1 - b) - .5 ** (1 - b))) ** (1 / (1 - b)))
def birth(n, fr, q, g):
    """Plummer ball; half of its mass inside fr times its tidal radius; speeds q times those that hold it in balance; no spin against the sky"""
    m = imf(n, g); M = m.sum(); b = fr * (G * M / TX) ** (1 / 3) / 1.305; r = np.minimum(b / np.sqrt(g.random(n) ** (-2 / 3) - 1), 10 * b); u = lambda: (lambda d: d / np.linalg.norm(d, axis=1)[:, None])(g.normal(size=(n, 3))); x = r[:, None] * u(); z = np.zeros(n); k = np.ones(n, bool)
    while k.any(): a, c = g.random(k.sum()), .1 * g.random(k.sum()); ok = c < a * a * (1 - a * a) ** 3.5; i = np.flatnonzero(k)[ok]; z[i] = a[ok]; k[i] = False
    v = (q * z * np.sqrt(2 * G * M) * (r * r + b * b) ** -.25)[:, None] * u(); x -= (m[:, None] * x).sum(0) / M; v -= (m[:, None] * v).sum(0) / M; v[:, 0] += OM * x[:, 1]; v[:, 1] -= OM * x[:, 0]; return x, v, m
GRID = [(n, fr, q, s) for n, S in ((150, 3), (250, 3), (400, 3), (650, 3), (1000, 1), (1600, 1)) for s in range(S) for q in (1., 1.25, 1.5) for fr in (.15, .3, .45, .6)]      # births: the pilot's grid, not tuned to anything
def energy(x, v, m, eps):
    r = np.sqrt(((x[:, None] - x[None]) ** 2).sum(-1) + eps ** 2); np.fill_diagonal(r, np.inf); P = -.5 * G * (m[:, None] * m[None] / r).sum(); return (.5 * m * (v ** 2).sum(1)).sum() + P + (m * (-.5 * TX * x[:, 0] ** 2 + .5 * nu2() * x[:, 2] ** 2)).sum(), P
if __name__ == "__main__":
    if sys.argv[1] == "energy":
        for n, fr, q, s in ((250, .15, 1., 0), (400, .3, 1.25, 1), (650, .45, 1.5, 2)):
            g = np.random.default_rng(7 * n + s); x, v, m = birth(n, fr, q, g); E, P = energy(x, v, m, .03); o = run(x, v, m, .01, 30000, 10000); print("stars %4d size %.2f speeds x%.2f: energy lost or gained in 98, 196, 293 million years, in units of the first binding energy:" % (n, fr, q), " ".join("%+.4f" % ((energy(k[:, :3], k[:, 3:], m, .03)[0] - E) / abs(P)) for k in o))
    else:
        w, W = int(sys.argv[2]), int(sys.argv[3]); suf = sys.argv[4] if len(sys.argv) > 4 else ""; n2 = nu2(float(sys.argv[5])) if len(sys.argv) > 5 else None; C(); J = sorted(range(len(GRID)), key=lambda i: -GRID[i][0])
        for i in J[w::W]:
            f = os.path.join(BIG, "lib%s_%03d.npz" % (suf, i))
            if os.path.exists(f): continue
            n, fr, q, s = GRID[i]; g = np.random.default_rng(1000 + i); x, v, m = birth(n, fr, q, g); o = run(x, v, m, .01, 60000, 2000, n2=n2); np.savez(f, o=o.astype("f4"), m=m, birth=np.array([n, fr, q, s]), t=(np.arange(len(o)) + 1) * 20 * MYR); print(i, n, fr, q, s, flush=True)
