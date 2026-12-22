"""PKW1: e(u) of the peaked window law, by Mellin inversion (NOTES.md, method 2). kappa = 1/2 FITTED."""
import math, os
import numpy as np
from scipy.special import gamma
SQ3 = math.sqrt(3.0)
MUT = os.environ.get("PKW1_MUTATE", "0") == "1"


def M1(a, b, z):                                   # Kummer 1F1(a; b; -z), complex a (na,), real z (nz,), z <= about 2
    a = np.asarray(a, complex)[:, None]; z = np.asarray(z, float)[None, :]
    t = np.ones((a.shape[0], z.shape[1]), complex); s = t.copy()
    for n in range(400):
        t = t * (a + n) / (b + n) * (-z) / (n + 1); s = s + t
        if np.max(np.abs(t)) < 1e-17 * np.max(np.abs(s)): break
    return s


def K(p, m, nx=200):
    """added pull of a point mass for e = u^-p, in units of g_N y^-p."""
    p = np.atleast_1d(np.asarray(p, complex)); a = 1 + p
    pre = 4 * math.pi * (2 * math.pi) ** (-1.5 * (1 - p)) * 2.0 ** (-1 - p) * 2 * gamma(1.5 - p) / gamma(1.5)
    if m == 0:
        q = 1 - p
        return pre * (2 - p) * math.sqrt(math.pi / 2) * q ** -1.5 * (1 + 1 / q) ** (-a)
    g, w = np.polynomial.legendre.leggauss(nx); x = 0.5 * SQ3 * (g + 1); w = 0.5 * SQ3 * w; z = x * x / 2
    c = 1 - x * x / 3; W = c ** m; Wp = m * c ** (m - 1)
    ex = np.exp(-(1 - p)[:, None] * z)
    q1 = ex * ((2 - p)[:, None] * W - c * Wp); q2 = -ex * Wp / 3
    A = a[:, None]; f0 = M1(a, 1.5, z); f1 = -(A / 1.5) * M1(a + 1, 2.5, z); f2 = A * (A + 1) / (1.5 * 2.5) * M1(a + 2, 3.5, z)
    return pre * np.sum(w * x * x * (q1 * f0 + q2 * (2 * z * f2 + 3 * f1)), axis=1)


def H(p): return gamma(1 - p) * gamma(2 * p - 1) / (p * gamma(p))


class E:
    """e(u) and u e'(u); table in ln u with cubic interpolation of e sqrt(u) (1 + sqrt u)."""
    def __init__(self, m, c=0.75, tmax=40.0, nt=8001, mutate=None):
        self.m = m; self.mut = MUT if mutate is None else mutate
        tau = np.linspace(0, tmax, nt); p = c + 1j * tau; k = K(p, m); r = H(p) / k
        good = np.isfinite(r); r = np.where(good, r, 0); self.r_end = abs(r[-1]) / abs(r[0]); self.p, self.r, self.k = p, r, k
        w = np.full(nt, tau[1]); w[0] *= .5; w[-1] *= .5
        self.L = np.linspace(-30, 30, 2401); C = (1 / math.pi) * w * r
        ph = np.exp(-np.outer(self.L, p)); e = (ph @ C).real; de = (ph @ (-p * C)).real        # e and u e'
        self.C = float(1 / K(0.5, m)[0].real)
        lo = self.L < -24                                                                      # deep end: the pole at p = 1/2 alone
        s = np.exp(self.L / 2); self.g = e * s * (1 + s); self.h = de * s * (1 + s)
        from scipy.interpolate import CubicSpline
        self.sg = CubicSpline(self.L, self.g); self.sh = CubicSpline(self.L, self.h)

    def __call__(self, u):
        l = np.log(np.maximum(u, 1e-300)); q = np.clip(l, -28, 28); s = np.exp(np.clip(l, -600, 600) / 2); d = s * (1 + s)
        e, h = self.sg(q) / d, self.sh(q) / d
        if self.mut:
            f = 1 - (1 / 3) / (1 + u); h = h * f + e * (u / 3) / (1 + u) ** 2; e = e * f
        return e, h


if __name__ == "__main__":
    for m in (3, 4, 0):
        o = E(m); print("m", m, "C", o.C, "K(1)", K(0.999999, m), "end", o.r_end, "min|K|", np.min(np.abs(o.k)), "min g", o.g.min())
        for u in (1e-12, 1e-8, 1e-4, 1e-2, 1, 1e2, 1e4, 1e8): e, h = o(np.array([u])); print("  u %.0e e %.6e e*sqrt(u) %.5f e*u %.5f  -dln/dln %.4f" % (u, e[0], e[0] * u ** .5, e[0] * u, -h[0] / e[0]))
    # zeros of K on the real strip and winding along Re p = 0.5+, 1-
    for m in (3, 4, 0):
        x = np.linspace(-0.5, 1.4, 20); print(m, np.round(K(x, m).real, 5))
