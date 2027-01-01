"""Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

LCC29: the statements by numbers, from another side. Lean proves what is written; this asks whether what is written
is what is meant. Own code, no Lean: round pieces, their pull, and ways down followed step by step.

    nice -n 10 python3 -B closure_2026_12_31/LCC29_the_way_down_leads_to_the_stars/by_numbers.py > by_numbers.out

G = 1 throughout. A way down is followed by its length (the curve is the same, only the clock differs), fourth order,
until it has gone 2.5 times its first distance from everything; then it is at a foot, to within a step.

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import warnings

import numpy as np

warnings.simplefilter("error")

LINE = ("Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; "
        "footings never pooled.")
rng = np.random.default_rng(29)


class Piece:
    """An even shell from r1 to R about c with mass m; r1 = 0: an even ball."""
    def __init__(self, c, m, R, r1=0.0):
        self.c, self.m, self.R, self.r1 = np.asarray(c, float), m, R, r1

    def M(self, r):
        return self.m * (np.clip(r, self.r1, self.R) ** 3 - self.r1 ** 3) / (self.R ** 3 - self.r1 ** 3)

    def pull(self, x):
        d = x - self.c
        r = np.maximum(np.linalg.norm(d, axis=-1, keepdims=True), 1e-90)
        return -self.M(r) / r ** 3 * d


def pull(pieces, x):
    return sum(p.pull(x) for p in pieces)


def unit(n=None):
    v = rng.normal(size=(1 if n is None else n, 3))
    v /= np.linalg.norm(v, axis=1, keepdims=True)
    return v[0] if n is None else v


def follow(pieces, x, step, length, watch=None):
    """Ends of the ways down from the places x; watch(x) is a number whose largest value on the way is kept."""
    x = np.array(x, float)
    top = np.full(len(x), -np.inf) if watch is None else watch(x)
    def f(y):
        F = pull(pieces, y)
        n = np.linalg.norm(F, axis=1, keepdims=True)
        return np.where(n > 1e-12, F / np.maximum(n, 1e-300), 0.0)
    for _ in range(int(length / step)):
        k1 = f(x); k2 = f(x + step / 2 * k1); k3 = f(x + step / 2 * k2); k4 = f(x + step * k3)
        x = x + step / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if watch is not None:
            top = np.maximum(top, watch(x))
    assert np.isfinite(x).all()
    return x, top


def dist(x, c):
    return np.linalg.norm(x - c, axis=1)


def t1(bodies=60, places=20):
    """Stars of a tiny mass about s, calm pieces with their middle in the star ball or hollow round the stars."""
    miss = 0
    for _ in range(bodies):
        s, R = rng.normal(size=3), 1.0
        body = [Piece(s, 10 ** rng.uniform(-4, 0), R)]
        for _ in range(rng.integers(1, 4)):
            if rng.random() < 0.5:
                body.append(Piece(s + unit() * rng.uniform(0, R), rng.uniform(0.2, 5), rng.uniform(1, 8)))
            else:
                off, r1 = rng.uniform(0, 3), 0.0
                r1 = off + rng.uniform(0.1, 1)
                body.append(Piece(s + unit() * off, rng.uniform(0.2, 5), r1 + rng.uniform(0.5, 4), r1))
        x = s + unit(places) * rng.uniform(0, 12, size=(places, 1))
        end, _ = follow(body, x, 0.02, 45)
        miss += int(np.sum(dist(end, s) > R + 0.04))
    print("T1 (b): %d bodies, %d places each; ways that do not end at the stars: %d" % (bodies, places, miss))
    return miss == 0


def t2(bodies=120, places=24):
    """Galaxy within a of s with its mass as near to the torn part as it may be; part of several pieces within b of p."""
    out = {1.01: 0, 0.2: 0}
    for _ in range(bodies):
        b, rho = 1.0, rng.uniform(1.3, 3)
        a = rng.uniform(0.5, 6)
        d = rho + a + rng.uniform(0.5, 6)
        e = unit()
        s, p = np.zeros(3), d * e
        r0 = min(0.3, a / 2)
        M1 = 1.0
        galaxy = [Piece((a - r0) * e, M1, r0)]
        need = M1 * (rho + b) ** 3 / ((rho - b) * (d - rho - a) ** 2)
        k = rng.integers(1, 4)
        w = rng.dirichlet(np.ones(k))
        where = [(unit(), rng.uniform(0.1, 0.6)) for _ in range(k)]
        x = p + unit(places) * rho * rng.uniform(0.7, 1, size=(places, 1))
        x[0] = p - rho * e
        for f in out:
            part = [Piece(p + u * (b - q), w[i] * need * f, q) for i, (u, q) in enumerate(where)]
            _, top = follow(galaxy + part, x, 0.01, 8, lambda y: dist(y, p))
            out[f] += int(np.any(top > rho + 0.02))
    print("T2 (a): %d bodies; mass of the part 1.01 times the demand: bodies with a way that leaves: %d; 0.2 times: %d"
          % (bodies, out[1.01], out[0.2]))
    return out[1.01] == 0 and out[0.2] > 0


def t2_algebra(n=400000):
    """Does the demand from the potentials ever hold when the demand on the pull fails both at b and at rho?"""
    b = 10 ** rng.uniform(-2, 1, n); rho = b * (1 + 10 ** rng.uniform(-3, 2, n)); a = 10 ** rng.uniform(-2, 2, n)
    d = rho + a + 10 ** rng.uniform(-2, 2, n); M1 = 1.0; M2 = 10 ** rng.uniform(-4, 4, n)
    pot = M1 * (1 / (d - rho - a) - 1 / (d + b + a)) < M2 * (1 / b - 1 / rho)
    at_b, at_rho = M1 * b ** 2 < M2 * (d - b - a) ** 2, M1 * rho ** 2 < M2 * (d - rho - a) ** 2
    bad = int(np.sum(pot & ~at_b & ~at_rho)); more = int(np.sum(~pot & (at_b | at_rho)))
    print("T2 (c): %d draws; potentials yes, pull no: %d; pull yes, potentials no: %d" % (n, bad, more))
    return bad == 0 and more > 0


def t2_both_sides(bodies=60, places=16):
    """Even ball of mass m, edge b, at the distance d from a galaxy of mass 1 inside radius 1, all round about 0."""
    light = heavy = 0
    for _ in range(bodies):
        b, d = rng.uniform(0.2, 3), rng.uniform(0.5, 12)
        c = d * unit()
        galaxy = [Piece([0, 0, 0], 0.3, 0.4), Piece([0, 0, 0], 0.7, 1)]
        x = np.vstack([c, c + unit(places) * rng.uniform(0, 1.5 * b, size=(places, 1))])
        end, _ = follow(galaxy + [Piece(c, 0.98 * b ** 2 / d ** 2, b)], x, 0.01, 2.5 * (d + 1.5 * b))
        light += int(np.any(dist(end, np.zeros(3)) > 1.02))
        d = b + rng.uniform(1.1, 9) + b
        c = d * unit()
        x = c + unit(places) * b * rng.uniform(0, 1, size=(places, 1)) ** (1 / 3)
        _, top = follow(galaxy + [Piece(c, 1.02 * b ** 2 / (d - b) ** 2, b)], x, 0.005, 3 * b, lambda y: dist(y, c))
        heavy += int(np.any(top > b + 0.01))
    print("T2 (g): %d bodies each; 0.98 of the lower demand, bodies with a way that misses the stars: %d; 1.02 of the "
          "upper demand, bodies with a way that leaves the piece: %d" % (bodies, light, heavy))
    return light == 0 and heavy == 0


def t2_halo_stays(bodies=60, places=20):
    """A round galaxy, and a part of several pieces within b of p, as heavy as the demand of (h) allows."""
    miss = 0
    for _ in range(bodies):
        b, r1 = rng.uniform(0.3, 2), rng.uniform(1.5, 8)
        d = r1 + b + rng.uniform(0.3, 6)
        p = d * unit()
        galaxy = [Piece([0, 0, 0], rng.uniform(0.01, 1), 1), Piece([0, 0, 0], rng.uniform(0.5, 5), rng.uniform(1, 12))]
        r = np.linspace(1, r1, 4000)
        M2 = 0.98 * (d - r1 - b) ** 2 * np.min(sum(q.M(r) for q in galaxy) / r ** 2)
        k = rng.integers(1, 4)
        w, q = rng.dirichlet(np.ones(k)), rng.uniform(0.1, 0.6, size=k) * b
        part = [Piece(p + unit() * (b - q[i]), w[i] * M2, q[i]) for i in range(k)]
        x = np.vstack([p / d * r1, unit(places) * r1 * rng.uniform(0.5, 1, size=(places, 1))])
        end, _ = follow(galaxy + part, x, 0.01, 3 * r1)
        miss += int(np.any(dist(end, np.zeros(3)) > 1.02))
    print("T2 (h): %d bodies, the part at 0.98 of the demand; bodies with a way from the halo that misses the stars: %d"
          % (bodies, miss))
    return miss == 0


def t4(places=60):
    s = np.array([2.0, 0, 0]); stars = Piece(s, 1, 1)
    small, wide = Piece([0, 0, 0], 20, 0.5), Piece([0, 0, 0], 20, 5)
    y = unit(2000) * rng.uniform(5, 50, size=(2000, 1))
    same = np.max(np.abs(small.pull(y) - wide.pull(y)))
    x = unit(places) * rng.uniform(0, 15, size=(places, 1))
    ends = [dist(follow([stars, c], x, 0.01, 40)[0], s) for c in (wide, small)]
    print("T4: largest difference of the two calm pulls outside radius 5: %.1e; distance of the ends from the stars: "
          "wide %.3f to %.3f, small %.3f to %.3f" % (same, ends[0].min(), ends[0].max(), ends[1].min(), ends[1].max()))
    return same < 1e-12 and ends[0].max() < 0.5 and ends[1].min() > 1


def t4_one_ball(d=8.0):
    """Stars 1, radius 1, about 0; a lump 1/5 at d, radius d/2 or d/4; the bit at 2 d, on the line and a little off it."""
    c = np.array([d, 0, 0]); stars, wide, small = Piece([0, 0, 0], 1, 1), Piece(c, 0.2, d / 2), Piece(c, 0.2, d / 4)
    y = c + unit(2000) * rng.uniform(d / 2, 8 * d, size=(2000, 1))
    same = np.max(np.abs(small.pull(y) - wide.pull(y)))
    x = np.array([[2 * d, 0, 0], [2 * d, 0.3, 0], [2 * d, 0, -0.5]])
    ends = [follow([stars, q], x, 0.005, 40)[0] for q in (wide, small)]
    a, b = dist(ends[0], np.zeros(3)).max(), dist(ends[1], c).max()
    print("T4, one ball between: largest difference of the pulls outside it: %.1e; wide lump, the ends lie within %.3f of "
          "the middle of the stars; small lump, within %.3f of the middle of the lump" % (same, a, b))
    return same < 1e-12 and a < 1 and b < d / 4


def t5():
    """Lone ball of stars, mass 1, radius 1: time of arrival from r0, followed in time, against (r0^3 - 1)/3."""
    worst = 0.0
    for r0 in (1.5, 3.0, 6.0):
        n, T = 200000, (r0 ** 3 - 1) / 3
        x, h = np.array([[r0, 0, 0]]), 1.2 * T / n
        star, t = [Piece([0, 0, 0], 1, 1)], 0.0
        while np.linalg.norm(x) > 1:
            k1 = pull(star, x); x = x + h * pull(star, x + h / 2 * k1); t += h
        worst = max(worst, abs(t / T - 1))
    print("T5: time of arrival at a lone ball of stars against (r^3 - R^3)/(3 G M): worst 1 part in %.0f" % (1 / worst))
    return worst < 1e-3


def off_the_middle(places=40):
    """Halo (even ball) ten times as wide as the stars (even ball), their middle 2 R off. Lean: no way ends at the
    stars if they have less than 1/1000 of its mass. By hand: a foot in the stars needs n/R^2 >= m/1000 at their edge;
    one beside them exists as long as n/(2 - y)^2 <= m y/1000 somewhere on the line between the middles, and
    y (2 - y)^2 is largest at y = 2/3: n/m <= 32/27000 = 1/844. So none below 1/1000, all above 1/844, some between."""
    s = np.array([2.0, 0, 0])
    x = unit(places) * 10 * rng.uniform(0, 1, size=(places, 1)) ** (1 / 3)
    def n_at_stars(f):
        end, _ = follow([Piece(s, 1 / f, 1), Piece([0, 0, 0], 1, 10)], x, 0.01, 25)
        return int(np.sum(dist(end, s) <= 1.0))
    got = {f: n_at_stars(f) for f in (1001, 900, 800, 200)}
    print("T1 with the stars two of their radii off the middle of a halo ten times wider; ways that end at the stars: "
          + ", ".join("1/%d: %d of %d" % (f, n, places) for f, n in got.items()))
    return got[1001] == 0 and 0 < got[900] < places and got[800] == places


if __name__ == "__main__":
    print(LINE)
    good = [t1(), t2(), t2_algebra(), t2_both_sides(), t2_halo_stays(), t4(), t4_one_ball(), t5(), off_the_middle()]
    print("ALL AS PROVED" if all(good) else "NOT AS PROVED: %s" % good)
    print(LINE)
    raise SystemExit(0 if all(good) else 1)
