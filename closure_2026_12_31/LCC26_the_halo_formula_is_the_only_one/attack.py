"""LCC26: a small attack by numbers on the four statements, run before the Lean proofs. The last part
(tests that read a fourth number) was added after its two Lean files, as a check from another side.

    python3 -B closure_2026_12_31/LCC26_the_halo_formula_is_the_only_one/attack.py > attack.out

It proves nothing. It looks for counterexamples and checks that the formulas that go into Lean are
the ones that are meant. Units: G M of a ball is mu, its radius R.
LCC26; information only; adopts nothing; moves no gate word."""
import numpy as np

rng = np.random.default_rng(26)


def W(mu, R, r):                       # potential of an even ball with its outside, nil far away
    r = np.abs(r)
    return np.where(r <= R, -mu / (2 * R) * (3 - (r / R) ** 2), -mu / np.maximum(r, R))


def f(mu, R, x):                       # its pull (slope of W), with sign
    return mu * x / np.maximum(np.abs(x), R) ** 3


def fall(mu, R, x, v, T, n):           # straight motion through the middle, fourth order
    h, out = T / n, [(x, v)]
    for _ in range(n):
        k1, l1 = v, -f(mu, R, x)
        k2, l2 = v + h / 2 * l1, -f(mu, R, x + h / 2 * k1)
        k3, l3 = v + h / 2 * l2, -f(mu, R, x + h / 2 * k2)
        k4, l4 = v + h * l3, -f(mu, R, x + h * k3)
        x, v = x + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4), v + h / 6 * (l1 + 2 * l2 + 2 * l3 + l4)
        out.append((x, v))
    return np.array(out)


print("T1. slope of W against the pull, largest error over 2000 places: %.1e" % max(
    abs((W(m, R, x + 1e-5) - W(m, R, x - 1e-5)) / 2e-5 - f(m, R, x))
    for m, R, x in zip(*rng.uniform(.3, 3, (3, 2000)))))

TESTS = {   # s, W, g -> held?
    "the rule, s^2/2 + W < 0": lambda s, w, g: s * s / 2 + w < 0,
    "s^2 + W < 0": lambda s, w, g: s * s + w < 0,
    "s^2/2 + W < -1/2": lambda s, w, g: s * s / 2 + w < -.5,
    "at rest where nothing pulls": lambda s, w, g: (s == 0) & (g == 0) & (w < 0),
    "s^2/2 + W < -|W|/(10 sqrt g)": lambda s, w, g: s * s / 2 + w < -np.abs(w) / (10 * np.sqrt(np.maximum(g, 1e-300))),
}
print("T1. share of 300 falls through a ball on which the answer changes / same, orbits that stay outside (e > 0, going out)")
chg = {k: [0, 0] for k in TESTS}
for _ in range(300):
    mu, R = rng.uniform(.3, 3, 2)
    x, v = rng.uniform(.1, 4), -rng.uniform(0, 1.5)
    o = fall(mu, R, x, v, 12., 4000)
    x2 = R * rng.uniform(1.001, 3)
    o2 = fall(mu, R, x2, np.sqrt(2 * mu / x2) * rng.uniform(.9, 1.4), 2., 1000)
    for j, orb in enumerate((o, o2)):
        if j == 1:
            orb = orb[np.abs(orb[:, 0]) >= R]
        s, w, g = np.abs(orb[:, 1]), W(mu, R, orb[:, 0]), np.abs(f(mu, R, orb[:, 0]))
        e = s * s / 2 + w
        if abs(e[0]) < 1e-3 or np.ptp(e) > 1e-6:
            continue
        for k, t in TESTS.items():
            a = t(s, w, g)
            # a change that hangs on round-off at the line itself does not count
            chg[k][j] += bool(a.any() and not a.all())
for k, (a, b) in chg.items():
    print("    %-32s %.2f / %.2f" % (k, a / 300, b / 300))
print("    (the fourth never changes: a bit that moves is never in that state, a bit in that state never leaves it)")

bad = 0
for _ in range(2000):                  # every live state sits in a ball of any greater depth
    w, g, d = -rng.uniform(.1, 2), rng.uniform(.05, 3), 0
    d = -w * rng.uniform(1.0001, 5)    # depth at the middle
    V = 2 * d / 3
    if -w >= V:
        y = np.sqrt(3 + 2 * w / V); R = V * y / g; r = y * R
    else:
        u = -w / V; R = V * u * u / g; r = R / u
    bad += abs(W(V * R, R, r) - w) > 1e-9 or abs(f(V * R, R, r) - g) > 1e-9
print("T1. 2000 states (W, g): a ball of the asked greater depth that holds them exists; failures:", bad)

bad = 0
for _ in range(2000):                  # one ball is enough, with (B) in full: e1 and e2 = q e1 share a place with the same pull
    q = np.exp(rng.uniform(0, 6))
    p = [z.real for z in np.roots([1, 0, 0, 2 * q, -3]) if abs(z.imag) < 1e-9 and z.real > 0][0]
    V0, g0 = 1.3, .7
    R = V0 / g0
    rin, rout = R * p * p, R / p
    bad += not (0 < p <= 1 + 1e-12 and abs(f(V0 * R, R, rin) - f(V0 * R, R, rout)) < 1e-9
                and abs(W(V0 * R, R, rin) - q * W(V0 * R, R, rout)) < 1e-9)
print("T1. one ball: two places with one pull and depths in any ratio from 1 up; failures in 2000:", bad)

K, S, B = 3, 4, 7                      # T3: colours, sites, bits


def dens(z, m, site):
    n = np.zeros((S, K, K), complex)
    for b in range(B):
        n[site[b]] += m[b] * np.outer(z[b], z[b].conj())
    return n


J = rng.normal(size=(S, S)); J = J + J.T
c3 = rng.normal(size=S)


def slope(n, outer=None):              # E = sum J tr(n_i n_j)/2 + sum c_i tr(n_i^3)/3, and an outer field that breaks the evenness
    Y = np.einsum("ij,jab->iab", J, n) + np.array([c3[i] * n[i] @ n[i] for i in range(S)])
    return Y if outer is None else Y + outer


def turn(z, m, site, outer, T=3., n=3000):
    F = lambda z: np.array([-1j * slope(dens(z, m, site), outer)[site[b]] @ z[b] for b in range(B)])
    h = T / n
    top = 0
    for _ in range(n):
        k1 = F(z); k2 = F(z + h / 2 * k1); k3 = F(z + h / 2 * k2); k4 = F(z + h * k3)
        z = z + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        top = max(top, np.linalg.eigvalsh(dens(z, m, site).sum(0))[-1])
    return z, top


m = rng.uniform(.5, 2, B); site = rng.integers(0, S, B)
z0 = np.zeros((B, K), complex)
half = rng.integers(0, 2, B); half[:2] = 0, 1
for b in range(B):
    z0[b, half[b]] = np.exp(1j * rng.uniform(0, 6))
z0 = z0 @ np.linalg.qr(rng.normal(size=(K, K)) + 1j * rng.normal(size=(K, K)))[0]
M = [m[half == 0].sum(), m[half == 1].sum()]
Q0 = dens(z0, m, site).sum(0)
z1, top = turn(z0, m, site, None)
print("T3. two halos (%.3f and %.3f), seven bits: change of Q %.1e, largest share of one colour ever %.3f (bound %.3f)"
      % (*M, np.abs(dens(z1, m, site).sum(0) - Q0).max(), top, max(M)))
z2 = z0 + .6 * (rng.normal(size=(B, K)) + 1j * rng.normal(size=(B, K)))
z2 /= np.linalg.norm(z2, axis=1)[:, None]
z3, _ = turn(z2, m, site, None)
print("T3. mixed start: each bit turns by %.2f or more, Q changes by %.1e"
      % (min(1 - abs(np.vdot(z2[b], z3[b])) for b in range(B)), np.abs(dens(z3, m, site).sum(0) - dens(z2, m, site).sum(0)).max()))
out = np.zeros((S, K, K), complex); out[:, 0, 1] = out[:, 1, 0] = rng.normal(size=S)
z4, _ = turn(z2, m, site, out)
print("T3. with an outer field that prefers colours: Q changes by %.2f" % np.abs(dens(z4, m, site).sum(0) - dens(z2, m, site).sum(0)).max())

bad = 0                                # T4: least energy of each outcome against the claimed line
for _ in range(20000):
    uj, uk = rng.normal(size=(2, 3))
    Hj, Hk = rng.normal(size=2)
    w2 = ((uj - uk) ** 2).sum()
    E0 = (uj @ uj + uk @ uk) / 2 + Hj + Hk
    v, H, tot = {"j": uj, "k": uk}, {"j": Hj, "k": Hk, "x": 0.}, uj + uk
    for a in "jkx":
        for b in "jkx":
            if a == b == "x":
                lo = tot @ tot / 4
            elif a == "x" or b == "x":
                c = v[b if a == "x" else a]; lo = (c @ c + (tot - c) @ (tot - c)) / 2
            else:
                lo = (v[a] @ v[a] + v[b] @ v[b]) / 2 if np.allclose(v[a] + v[b], tot) else np.inf
            can = lo + H[a] + H[b] <= E0 + 1e-12
            claim = {"jk": True, "kj": True, "jj": False, "kk": False, "jx": Hk >= 0, "xj": Hk >= 0,
                     "kx": Hj >= 0, "xk": Hj >= 0, "xx": w2 / 4 >= -(Hj + Hk)}[a + b]
            bad += can != claim
print("T4. nine outcomes of 20000 touches against the claimed lines; mismatches:", bad)

# A fourth number at the place (added later).
# (a) the density: every state (W, g, d) sits in a halo of two even balls with one and the same middle (c, d0)


def two_balls(w, g, d, c, d0=None):    # mu, R, mu2, R2, place r; with d0 = None: the least d0 that the recipe serves
    if d == 0:
        r = -w / g; m = g * r * r; k = 2 * c / (3 * w)
        if d0 is None:
            return 3 * m / r ** 3 * (8 + (k - 2) * ((k + 1) ** 2 + 3))
        p = np.sqrt((d0 * r ** 3 / (3 * m) - 8) / (k - 2) - 3) - 1
        y = (k - 2) / (p - 2)
        return y * m, r / p, (1 - y) * m, r / 2, r
    a = lambda r: w - c + g * r - d * r * r / 2
    b = lambda r: (g - d * r / 3) * r * r
    F = lambda r: 8 / 9 * a(r) ** 3 / b(r) ** 2
    hi = min(-w / g, g / d)
    if d0 is None:
        return d + F(hi)
    lo = hi * 1e-9
    for _ in range(200):
        r = np.sqrt(lo * hi)
        lo, hi = (r, hi) if F(r) > d0 - d else (lo, r)
    N = 2 / d * (-w - g * r + d * r * r / 2)
    return b(r), 1.5 * b(r) / a(r), d * N ** 1.5 / 3, np.sqrt(N), r


err = 0
for _ in range(2000):
    w1, w2, g1, g2 = *-rng.uniform(.1, 2, 2), *rng.uniform(.05, 3, 2)
    d1, d2 = rng.uniform(.05, 5) * (rng.random() < .6), rng.uniform(.05, 5) * (rng.random() < .6)
    c = 3 * min(w1, w2) - 1
    d0 = 1.5 * max(two_balls(w1, g1, d1, c), two_balls(w2, g2, d2, c))
    for w, g, d in ((w1, g1, d1), (w2, g2, d2)):
        m1, R1, m2, R2, r = two_balls(w, g, d, c, d0)
        assert m1 > 0 and m2 >= 0 and 0 < R1 <= R2 * (1 + 1e-9)
        rho = 3 * m1 / R1 ** 3 * (r <= R1) + 3 * m2 / R2 ** 3 * (r <= R2)
        err = max(err, abs(W(m1, R1, r) + W(m2, R2, r) - w), abs(f(m1, R1, r) + f(m2, R2, r) - g), abs(rho - d),
                  abs(W(m1, R1, 0) + W(m2, R2, 0) - c), abs((3 * m1 / R1 ** 3 + 3 * m2 / R2 ** 3) / d0 - 1))
print("T1, density read too. 2000 pairs of states (W, g, density) in halos of two even balls with one middle; largest error: %.1e" % err)


def mass2(w, g, d):                    # the square of the mass, read off at one place of a single even ball
    return np.where(d > 0, ((3 * g * g / np.where(d > 0, d, 1) - 2 * w) / 3) ** 3 * 3 / np.where(d > 0, d, 1), w ** 4 / g ** 2)


def run(F, x, v, T, n):                # many motions x'' = -F(x) at once, fourth order; T: one end time each, or one for all
    h, X, V = T / n, [x], [v]
    for _ in range(n):
        k1, l1 = v, -F(x)
        k2, l2 = v + h / 2 * l1, -F(x + h / 2 * k1)
        k3, l3 = v + h / 2 * l2, -F(x + h / 2 * k2)
        k4, l4 = v + h * l3, -F(x + h * k3)
        x, v = x + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4), v + h / 6 * (l1 + 2 * l2 + 2 * l3 + l4)
        X.append(x); V.append(v)
    return np.array(X), np.array(V)


mu, R = rng.uniform(.3, 3, (2, 300))
share = []
for m2, R2 in ((0 * mu, R), (mu * rng.uniform(.5, 3, 300), R * rng.uniform(1.5, 4, 300))):
    x, v = run(lambda x: f(mu, R, x) + f(m2, R2, x), rng.uniform(.5, 2, 300) * R2, 0 * mu, 12., 4000)
    r, s = np.abs(x[1:]), np.abs(v[1:])
    w, g = W(mu, R, r) + W(m2, R2, r), np.abs(f(mu, R, r) + f(m2, R2, r))
    rho = 3 * mu / R ** 3 * (r <= R) + 3 * m2 / R2 ** 3 * (r <= R2)
    q = mass2(w, g, rho) / (s * s / 2 + w) ** 4      # the other test asks whether this is below a number
    share.append(np.mean(np.ptp(q, axis=0) > 1e-3 * np.median(q, axis=0)))
print("T1, density read too. share of 300 falls on which 'the mass, read off at the place' changes: one ball %.2f, two balls %.2f" % tuple(share))

# (b) the direction: every state (s, W, g, q = v . grad W) lies on an orbit through the middle of a squashed well
s, w, g = rng.uniform(.05, 2, 200), rng.uniform(-2, 2, 200), rng.uniform(.05, 3, 200)
q, c = s * g * rng.uniform(-1, 1, 200), w - rng.uniform(.1, 3, 200)
k, m = q / g, np.sqrt(2 * (w - c))
p, r = np.hypot(m, k), np.sqrt(s * s - k * k)
a = g / m; t = np.arccos(k / p) / a; b = np.pi / t
sq = np.stack([a * a, b * b], 1)
x, v = run(lambda x: sq * x, np.zeros((200, 2)), np.stack([p, r], 1), t[:, None], 4000)
x, v = x[-1], v[-1]
grad = sq * x
err = max(np.abs(np.hypot(*v.T) - s).max(), np.abs(c + (grad * x).sum(1) / 2 - w).max(), np.abs(np.hypot(*grad.T) - g).max(),
          np.abs((v * grad).sum(1) - q).max())
print("T1, direction read too. 200 states reached from the middle of a squashed well; largest error: %.1e" % err)
mu, R = rng.uniform(.3, 3, (2, 200, 1))
x, v = run(lambda x: mu * x / np.maximum(np.linalg.norm(x, axis=1, keepdims=True), R) ** 3, rng.normal(size=(200, 2)),
           .7 * rng.normal(size=(200, 2)), 10., 8000)
L = x[:, :, 0] * v[:, :, 1] - x[:, :, 1] * v[:, :, 0]
print("T1, direction read too. 200 orbits in even balls: the spin, nil for 'along the pull', changes by %.1e at most" % np.ptp(L, axis=0).max())
