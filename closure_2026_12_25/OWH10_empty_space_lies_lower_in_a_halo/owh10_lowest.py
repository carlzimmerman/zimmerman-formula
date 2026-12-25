"""OWH10, a note on its energy: is the round halo its lowest state?  python3 -B owh10_lowest.py formula|shapes|search SEED|bound
The energy is -B times the volume where the pull of a halo's own calm charge is above a set strength. Units: G = N = strength = 1; volumes over 4 pi/3, that of any round halo that lies inside its edge.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; B set by hand; footings never pooled."""
import sys
import time

import numpy as np

T0 = time.time()
V0 = 4 * np.pi / 3


def share(q, s, w=None, soft=0.):
    """share of the places q where the pull of the masses at s is above 1"""
    c = np.zeros(len(q), bool)
    w = np.full(len(s), 1 / len(s)) if w is None else w
    B = max(400, 200000 // len(s))
    for i in range(0, len(q), B):
        d = q[i:i + B, None, :] - s[None]
        r2 = (d ** 2).sum(2) + soft ** 2 + 1e-12
        f = (d / r2[..., None] ** 1.5 * w[None, :, None]).sum(1)
        c[i:i + B] = (f ** 2).sum(1) > 1
    return c.mean()


def formula():
    """a halo whose pull outside is 1/r^2 and a ripple e P_l: the volume by integration over the angle, against -(3/8)(l+1)(l-1)(2l+1) e^2/(2l+1)"""
    x, w = np.polynomial.legendre.leggauss(200)
    for l in range(1, 9):
        P = np.polynomial.legendre.Legendre.basis(l)
        p, dp = P(x), P.deriv()(x) * np.sqrt(1 - x * x)
        o = []
        for e in (4e-3 / l ** 2, 2e-3 / l ** 2):
            lo, hi = np.full(200, .5), np.full(200, 1.5)
            for _ in range(60):
                r = .5 * (lo + hi)
                g = (r ** -2 + e * (l + 1) * p * r ** -(l + 2.)) ** 2 + (e * dp * r ** -(l + 2.)) ** 2
                lo, hi = np.where(g > 1, r, lo), np.where(g > 1, hi, r)
            o.append((.5 * (w * r ** 3).sum() - 1) / e ** 2)
        print("formula, ripple of order %d: change of the volume over e^2 %+.4f, %+.4f; on paper %+.4f" % (l, *o, -3 / 8 * (l + 1) * (l - 1)))


def shapes():
    def src(k, a):
        if k == "line":
            u = (np.arange(900) + .5) / 900
            return np.c_[0 * u, 0 * u, a * (2 * u - 1)]
        if k == "ring":
            p = 2 * np.pi * np.arange(900) / 900
            return np.c_[a * np.cos(p), a * np.sin(p), 0 * p]
        u = (np.arange(30) + .5) / 30
        r, p = np.meshgrid(a * (np.sqrt(u) if k == "disc, even" else u), 2 * np.pi * (np.arange(36) + .5) / 36, indexing="ij")
        p = (p + .7 * np.arange(30)[:, None]).ravel()
        return np.c_[r.ravel() * np.cos(p), r.ravel() * np.sin(p), 0 * p]
    for k in ("disc, even", "disc, 1/R", "ring", "line"):
        o = []
        for a in (.3, .6, 1., 1.5):
            X, n = 1.3 + a, 60
            R, Z = np.meshgrid(np.sqrt((np.arange(n) + .5) / n) * X, (np.arange(n) + .5) / n * X, indexing="ij")
            o.append("%.1f: %.3f" % (a, share(np.c_[R.ravel(), 0 * R.ravel(), Z.ravel()], src(k, a), soft=.03 if "disc" in k else 0) * 2 * np.pi * X ** 3 / V0))
        print("shape, %-11s by its half size: %s" % (k, ", ".join(o)), flush=True)


H = (.5 + np.arange(24000)[:, None] * np.array([.8191725134, .6710436067, .5497004779])) % 1 * 2 - 1


def search(seed):
    """2 to 7 masses, any places, any shares, started far from round; a climb that keeps every gain. The climb learns its own 24000 places by heart, so every end is measured again with 1.5 million fresh ones"""
    g = np.random.default_rng(seed)

    def vol(s, w):
        s = s - (w[:, None] * s).sum(0)
        L = 1.25 + np.abs(s).max()
        return share(H * L, s, w) * (2 * L) ** 3 / V0

    def fresh(s, w):
        s = s - (w[:, None] * s).sum(0)
        L = 1.05 + np.abs(s).max()
        p = share(g.uniform(-L, L, (1500000, 3)), s, w)
        return p * (2 * L) ** 3 / V0, np.sqrt(p * (1 - p) / 1.5e6) * (2 * L) ** 3 / V0
    top = 0
    for t in range(4):
        K = int(g.integers(2, 8))
        s, w = g.normal(0, .8, (K, 3)), g.dirichlet(np.ones(K))
        v = v0 = vol(s, w)
        size = lambda: np.sqrt((w[:, None] * (s - (w[:, None] * s).sum(0)) ** 2).sum())
        s0, h = size(), .3
        for n in range(150):
            a, b = s + h * g.normal(0, 1, s.shape), w * np.exp(h * g.normal(0, 1, K))
            b /= b.sum()
            z = vol(a, b)
            if z > v:
                s, w, v = a, b, z
            else:
                h = max(h * .985, .03)
        z, e = fresh(s, w)
        top = max(top, z - e)
        print("search %d.%d, %d masses: from %.3f (size %.2f) to %.3f by its own places, measured afresh %.4f +- %.4f (size %.2f, largest share %.2f)" % (seed, t, K, v0, s0, v, z, e, size(), w.max()), flush=True)
    print("search %d: the most, less one error, %.4f; %.0f s" % (seed, top, time.time() - T0))


def bound():
    """the bound proved in the note, 4, and a sharper one from the same two facts (flux and isoperimetry), by integration"""
    m = np.geomspace(1, 1e9, 400001)
    k = np.maximum(m ** (2 / 3) - 1, 1e-14)
    f = k / (1 + 2 * k)  # the best share of the flux for the rest of the surface: d/df of (1 - f) f/(k + f)^2 = 0
    q = (1 - f) * f / (k + f) ** 2
    q = q / (1 + q)
    print("bound: no charge can hold more than %.3f of the round volume (4 by the short proof)" % (1 + (.5 * (q[1:] + q[:-1]) * np.diff(m)).sum() + 3 * q[-1] * m[-1]))


if __name__ == "__main__":
    {"formula": formula, "shapes": shapes, "bound": bound}.get(sys.argv[1], lambda: search(int(sys.argv[2])))()
