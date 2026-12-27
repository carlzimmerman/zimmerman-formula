"""LCC17, what is known by numbers before any proof. python3 -I lcc17_known.py [MUTATE]   (MUTATE: wrong formulas; lines must fail)
The ripple: axial, round the third axis A = (-x2, x1, 0), z = x3, u = r^2. shape s = al (c A + A c) + (ta - al)/u z (x A + A x), drift b = be z A, matter x_j = xi_j z A, flux p = -s P; nothing else ripples.
For one swing q (radians per unit of time) every field is a function of r times cos(q t) (al, ta, xi, w) or -q sin(q t) (be, X, Y, P); lam^2 = -q^2 below. Units c = 4 pi G = 1.
(a) by exact fractions: the action's equations at a point in space follow from six equations in u;  (b) the galaxy of LCC16: the six equations, turned into sums over r, are solved by going round and round: how small the correction is;
(c) the sum over the swings 1 to 2: it is in the shell at t = 0, fades within r = 4, and fades far out as it should;  (d) its store: above zero, the same at all times; matter's part;  (e) another way: the same start run forward in time on a grid.
Information only; adopts nothing; kappa = 1/2 and 5.41 are FITTED; footings never pooled."""
import sys, random, time
import numpy as np
from fractions import Fraction as Fr
MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"
np.seterr(all="ignore"); T0 = time.time(); good = bad = 0
def line(name, ok, text):
    global good, bad
    good += bool(ok); bad += not ok
    print(("pass  " if ok else "FAIL  ") + name + ": " + text, flush=True)

# ---------- (a) exact fractions: values with first and second slopes in space
class Jet:
    """value, slopes, second slopes in x, y, z at a point"""
    __slots__ = ("v", "g", "h")
    def __init__(s, v, g=None, h=None):
        s.v = v; s.g = g or [Fr(0)] * 3; s.h = h or [[Fr(0)] * 3 for _ in range(3)]
    def __add__(a, b):
        if not isinstance(b, Jet): b = Jet(Fr(b))
        return Jet(a.v + b.v, [p + q for p, q in zip(a.g, b.g)], [[a.h[i][j] + b.h[i][j] for j in range(3)] for i in range(3)])
    __radd__ = __add__
    def __mul__(a, b):
        if not isinstance(b, Jet): b = Jet(Fr(b))
        return Jet(a.v * b.v, [a.v * b.g[i] + a.g[i] * b.v for i in range(3)], [[a.v * b.h[i][j] + a.h[i][j] * b.v + a.g[i] * b.g[j] + a.g[j] * b.g[i] for j in range(3)] for i in range(3)])
    __rmul__ = __mul__
    def __neg__(a): return a * -1
    def __sub__(a, b): return a + (b * -1 if isinstance(b, Jet) else -b)
def part_a(seed):
    rnd = random.Random(seed); F = lambda lo=50, hi=150: Fr(rnd.randint(lo, hi), 97)
    X = [Fr(rnd.randint(-9, 9) or 4, 7 + i) for i in range(3)]; u = sum(t * t for t in X); R3 = range(3); c = [0, 0, 1]
    co = [Jet(X[i], [Fr(i == j) for j in R3]) for i in R3]; uj = sum((t * t for t in co), Jet(Fr(0)))
    rad = lambda a, b, d: Jet(a) + (uj - u) * b + (uj - u) * (uj - u) * (d / 2)          # a function of u with value a, slope b, second slope d
    A = [-co[1], co[0], Jet(Fr(0))]; z = co[2]
    n, n1, n2, f, f1, f2, sl, ld, W, W1 = (F() for _ in range(10)); L2 = -F(200, 400)     # L2 = lam^2
    M = [F(), F()]; Kp = [F(1, 40), F(1, 40)]                                              # Kp_j: pull per rest mass on matter moved across, M_j Phi'/r + m f Y'/r over M_j
    q = f**7 / n; e = n * f; q1 = q * (7 * f1 / f - n1 / n); e1 = n1 * f + n * f1; e2 = n2 * f + 2 * n1 * f1 + n * f2
    mt = -2 * e1 - 8 * u * n1 * f1 - f**5 * n * W
    mt1 = -2 * e2 - 8 * n1 * f1 - 8 * u * (n2 * f1 + n1 * f2) - 5 * f**4 * f1 * n * W - f**5 * n1 * W - f**5 * n * W1
    de = -8 * e2 + 64 * n1 * f1 + 4 * f**5 * n * sl * ld / u
    kap = [Kp[j] * n / f**5 for j in (0, 1)]; th = sum(M[j] * Kp[j] / (L2 + kap[j]) for j in (0, 1)); vp = L2 * th
    if MUT: de = de * 2; vp = -vp
    Y, Xx, be, B, Om, om = (F() for _ in range(6)); ta = Y + be + 2 * u * B; al = Xx + be
    G = (L2 * q * Y / 2 + 2 * mt * ta - Om / 4 + om) / (2 * e)
    Y1 = 2 * (q * Xx - u * th * be) / (u * q) - 2 * Y / u - q1 * Y / q; X1 = (Y - Xx) / (2 * u) + G / 2
    B1 = (q1 * Y / (2 * q) + th * be / q - Fr(7, 2) * B) / u; Om1 = 4 * (-de * al + 2 * mt1 * ta - vp * be); om1 = (Om / 2 - Fr(5, 2) * om) / u
    ta1 = 2 * (al - ta) / u; al1 = X1 + B; line_ta = Y1 + 3 * B + 2 * u * B1
    out = [line_ta - ta1]                                                                  # the shape lies in its own crests
    # second slopes of al: from the slope of X1
    G1 = (L2 * (q1 * Y + q * Y1) / 2 + 2 * mt1 * ta + 2 * mt * ta1 - Om1 / 4 + om1) / (2 * e) - G * e1 / e
    X2 = (Y1 - X1) / (2 * u) - (Y - Xx) / (2 * u * u) + G1 / 2; al2 = X2 + B1; ta2 = 2 * (al1 - ta1) / u - 2 * (al - ta) / (u * u)
    ga = (ta - al) / u; gg1 = (ta1 - al1) / u - (ta - al) / u**2; gg2 = (ta2 - al2) / u - 2 * (ta1 - al1) / u**2 + 2 * (ta - al) / u**3
    aj = rad(al, al1, al2); gj = rad(ga, gg1, gg2); bj = rad(be, B, B1)
    s = [[aj * (c[i] * A[j] + c[j] * A[i]) + gj * z * (co[i] * A[j] + A[i] * co[j]) for j in R3] for i in R3]; b = [bj * z * A[i] for i in R3]
    nj, fj = rad(n, n1, n2), rad(f, f1, f2); out += [sum(s[i][j].g[i] for i in R3) for j in R3]
    # everything over exp(lam t); s is lam times the shape: s = lam S, so the shape's own change is s and lam^2 enters where the change changes
    tw = [[Jet(s[i][j].v - b[j].g[i] - b[i].g[j], [s[i][j].g[m] - b[j].h[i][m] - b[i].h[j][m] for m in R3]) for j in R3] for i in R3]
    qj = Jet(q, [q1 * 2 * X[i] for i in R3])
    out += [sum((qj * tw[i][j]).g[i] for i in R3) / 4 + th * be * z.v * A[j].v for j in R3]   # drift: matter's gait is be kap/(lam^2 + kap)
    dn, df = nj.g, fj.g; g = [dn[m] * f + n * df[m] for m in R3]; nfj = nj * fj; v2 = [[X[i] * X[j] / u for j in R3] for i in R3]
    def E(i, j):
        t = -L2 * q * tw[i][j].v / 8
        V = 8 * sum(s[i][m].v * (dn[m] * df[j] + dn[j] * df[m]) for m in R3) - 4 * s[i][j].v * sum(dn[m] * df[m] for m in R3) + sum(g[m] * (s[m][j].g[i] - s[i][j].g[m]) for m in R3)
        gj_ = [Jet(g[m], [nfj.h[m][k] for k in R3]) for m in R3]; D = Fr(0)
        for m in R3:                                                                       # minus the slope along m of what multiplies the slope along m of the change of s_ij
            sm = Jet(s[i][j].g[m], s[i][j].h[m]); si = Jet(s[m][j].g[i], s[m][j].h[i])
            D += (nfj * (sm * Fr(-1, 2) + si) + gj_[i] * s[m][j] - gj_[m] * s[i][j]).g[m]
        sv = [sum(s[i_][k].v * X[k] for k in R3) for i_ in R3]                             # times r
        st = f**5 * n * (-W * s[i][j].v / 2 + sl * ld * (-X[i] * sv[j] / u + s[i][j].v / 2))
        return t + (V - D) / 4 - st
    EE = [[(E(i, j) + E(j, i)) / 2 for j in R3] for i in R3]
    nu = -om / 16 + e1 * ta / 4; nu1 = -om1 / 16 + (e2 * ta + e1 * ta1) / 4
    out += [EE[i][j] - (nu * (c[i] * A[j].v + c[j] * A[i].v) + 2 * nu1 * z.v * (X[i] * A[j].v + A[i].v * X[j])) for i in R3 for j in R3]
    # matter j: gait' = -kap way, way' = gait - drift, for way = -lam be/(lam^2+kap), gait = be kap/(lam^2+kap), over lam
    for j in (0, 1): way = -be / (L2 + kap[j]); out += [L2 * way - (be * kap[j] / (L2 + kap[j]) - be), be * kap[j] / (L2 + kap[j]) + kap[j] * way]
    # what the clock's rate, the size and the push's potential ask: ways across the pull with no slopes that add up
    for w_ in (dn, df): out.append(sum((s[i][j] * Jet(w_[j], [(nj if w_ is dn else fj).h[j][m] for m in R3])).g[i] for i in R3 for j in R3))
    pj = rad(F(), F(), F()); out.append(sum((pj * sum((s[i][j] * co[j] for j in R3), Jet(Fr(0)))).g[i] for i in R3))
    return out
res = [part_a(k) for k in range(4)]
line("(a) the action's equations at 4 places, exact fractions", all(t == 0 for o in res for t in o), f"{sum(t != 0 for o in res for t in o)} of {sum(map(len, res))} are not zero")

# ---------- the galaxy of LCC16
D0, eps = .0741, .003; RE = 3.4
flux = lambda E: np.maximum(D0, E / (1 + E)) + eps * E
def slope(p, a0):
    lo, hi = np.zeros_like(p), np.full_like(p, 10.)
    for _ in range(60):
        m = (lo + hi) / 2; b = flux(m) < p / a0; lo, hi = np.where(b, m, lo), np.where(b, hi, m)
    return np.where(p / a0 <= D0, 0, a0 * hi)
class Ball:
    """the galaxy; deep: so many times as deep as LCC16's"""
    def __init__(s, r, deep=1.):
        a0 = 5e-7 * deep; ga = a0 / 10; CC = ga * RE**3; s.r = r; u = s.u = r * r
        phi = np.where(r <= RE, ga * (u - 3 * RE**2) / 2, -CC / r); p1 = np.where(r <= RE, ga / 2, CC / (2 * u * r)); p2 = np.where(r <= RE, 0, -3 * CC / (4 * u * u * r))
        s.n, s.f = 1 + phi / 2, 1 - phi / 2; s.n1, s.f1, s.n2, s.f2 = p1 / 2, -p1 / 2, p2 / 2, -p2 / 2; n, f = s.n, s.f
        rc = np.clip(r, 1, 2); nc, fc = 1 + ga * (rc**2 - 3 * RE**2) / 4, 1 - ga * (rc**2 - 3 * RE**2) / 4; E = rc / (10 * nc * fc**3); s.pp = ga * fc / nc * (1 / (1 + E) + eps) * 8 / np.maximum(r, 2)**3
        s.P0 = s.pp * r / f**4; s.sl = slope(s.P0, a0); xs = np.linspace(0, .22 * a0, 3001); ss = slope(xs, a0); s.W = np.interp(s.P0, xs, np.concatenate([[0], np.cumsum((ss[1:] + ss[:-1]) / 2) * (xs[1] - xs[0])]))
        d = lambda F: np.gradient(F, r)
        s.mc = np.where(r < 1, 3 * s.pp, np.where(r < 2, d(r**3 * s.pp) / u, 0)); s.mo = np.where(r < RE, f * (3 * ga - f**5 * s.W) - s.mc, 0)
        s.q = f**7 / n; s.e = n * f; s.q1 = s.q * (7 * s.f1 / f - s.n1 / n); s.e1 = -phi * p1 / 2; s.e2 = -(p1**2 + phi * p2) / 2
        s.mt = -2 * s.e1 - 8 * u * s.n1 * s.f1 - f**5 * n * s.W; W1 = s.sl * d(s.P0) / (2 * r)
        s.mt1 = -2 * s.e2 - 8 * s.n1 * s.f1 - 8 * u * (s.n2 * s.f1 + s.n1 * s.f2) - (5 * f**4 * s.f1 * n + f**5 * s.n1) * s.W - f**5 * n * W1
        s.de = -8 * s.e2 + 64 * s.n1 * s.f1 + 4 * f**5 * n * s.sl * s.P0 / u; Ph = (s.n1 * f - n * s.f1) / f**2; Yy = -n * f * s.sl / (2 * r)
        s.M = [s.mo, s.mc]; s.Kp = [2 * Ph, 2 * (Ph + Yy)]; s.kap = [k * n / f**5 for k in s.Kp]
        s.v = n / f**3; v1 = (s.n1 * f - 3 * n * s.f1) / f**4; s.R = r * f * f; s.Rx = s.v * (1 / r + 4 * r * s.f1 / f)
        Rr = 2 * r * v1 * (1 / r + 4 * r * s.f1 / f) + s.v * (-1 / u + 4 * s.f1 / f + 8 * u * (s.f2 / f - (s.f1 / f)**2)); s.Up = 4 * s.v**2 / u + s.Rx**2 - s.v * Rr
Sf = lambda z: np.where(z < .05, z**3 / 15, (3 / z**2 - 1) * np.sin(z) - 3 * np.cos(z) / z); Sd = lambda z: np.where(z < .05, z**2 / 5, np.sin(z) * (-6 / z**3 + 3 / z) + np.cos(z) * (6 / z**2 - 1))
Cf = lambda z: (3 / z**2 - 1) * np.cos(z) + 3 * np.sin(z) / z; Cd = lambda z: -np.cos(z) * (6 / z**3 - 3 / z) - np.sin(z) * (6 / z**2 - 1)
def cum(F, r): return np.concatenate([[0], np.cumsum((F[..., 1:] + F[..., :-1]) / 2 * np.diff(r))])
class Swing:
    """one swing q in the ball b: A, B, be, eta, Om, w by sums over r"""
    def rows(s, F):
        b, q, r, u = s.b, s.q, s.b.r, s.b.u; A, B, be, eta, Om, w = F; k = 1 / (1 + r); kd = -k * k
        psi = A * s.S + B * s.C; ze = q * (A * s.S1 + B * s.C1); s1 = (b.v / b.R) * (2 * r**5 * s.th * be + (r**4 * Om * k + w * kd) / q**2)
        s.P = b.R * psi + w * k / q**2; s.Y = 2 * s.P / (b.q * u * u); s.X = (ze + b.Rx * psi) / (2 * b.R * r); s.ta = s.Y + be + eta / r**5; s.al = s.X + be
        E2 = 2 * w * k / (b.q * u * u * q**2) + w * (1 / r - k) / (2 * b.e * u) - u * Om / (8 * b.e) + u * b.mt * s.ta / b.e; F2 = (b.Up - (0 if MUT else 6 / s.x**2)) * psi + 2 * b.R * b.v * E2 + b.Rx * s1
        return [(s1 * s.C1 + s.C * F2 / q) / b.v, -(s.S * F2 / q + s1 * s.S1) / b.v, eta / r**6, r**5 * (2 * r * b.q1 / b.q) * s.Y + 4 * r**6 * s.th * be / b.q, 8 * r * (-b.de * s.al + 2 * b.mt1 * s.ta - s.vp * be), r**4 * Om]
    def __init__(s, b, q, rounds=40):
        s.b, s.q = b, q; r = b.r; s.x = cum(1 / b.v, r) + r[0] / b.v[0]; z = q * s.x; s.S, s.S1, s.C, s.C1 = Sf(z), Sd(z), Cf(z), Cd(z)
        s.th = -sum(M * K / (q * q - k) for M, K, k in zip(b.M, b.Kp, b.kap)); s.vp = -q * q * s.th; O = np.zeros_like(r); F = [O + 1, O, O, O, O, O]; s.steps = []
        t = r / (1 + r); p = [O + 1, t**5, (1 + r)**-4., 2 * r**6 / (1 + r)**5, 2e-3 * (1 + r)**-6., 1e-3 * t**5]; m = r > .05
        for _ in range(rounds):
            d = s.rows(F); c = [cum(x, r) for x in d]; N = [1 + c[0], c[1], c[2] - c[2][-1], c[3], c[4] - c[4][-1], c[5]]
            s.steps.append(max((abs(a - b_) / w)[m].max() for a, b_, w in zip(N, F, p))); F = N
            if s.steps[-1] < 1e-15: break
        s.rows(F); s.F = F; s.xi = [-q * q * F[2] / (q * q - k) for k in b.kap]
def grid(n, rm): return np.concatenate([np.linspace(1e-3, 5, n, endpoint=False), np.linspace(5, rm, int(n * (rm - 5) / 5 / 3))])
b = Ball(grid(4000, 60.)); sw = [Swing(b, q) for q in (1., 1.5, 2.)]
rate = max(y / x for s in sw for x, y in zip(s.steps[1:], s.steps[2:]) if x > 1e-9 and y > 0)
line("(b) going round and round settles", max(s.steps[-1] for s in sw) < 1e-9 and rate < .6, f"each round leaves at most {rate:.0e} of the last change; last change {max(s.steps[-1] for s in sw):.0e}; B, w at most {max(abs(s.F[1]).max() for s in sw):.1e}, {max(abs(s.F[5]).max() for s in sw):.1e}; drift over shape {max(abs(s.F[2]).max() / abs(s.ta).max() for s in sw):.1e}")
def off(s):
    """the first equations again, by slopes on the even part of the grid (five points), off the places where something sets in"""
    r, u, B = s.b.r, s.b.u, s.b; h = r[1] - r[0]; d = lambda F: (8 * (np.roll(F, -1) - np.roll(F, 1)) - np.roll(F, -2) + np.roll(F, 2)) / (12 * h); be, w = s.F[2], s.F[5]; J = 2 * r**6 * s.th * be; chi = s.ta - s.al - r * d(s.al)
    sm = (abs(r - 1) > .02) & (abs(r - 2) > .02) & (abs(r - RE) > .02) & (r > .3) & (r < 4.9)
    e1 = 2 * B.q * u * u * s.X - r * d(s.P) - J; e2 = -s.q**2 * s.P + 2 * B.e * u * chi + 2 * u * u * B.mt * s.ta + w / r - d(w) / 4; e3 = s.ta + r * d(s.ta) / 4 - s.al
    return max(abs(e1[sm]).max() / abs(s.P[sm]).max(), abs(e2[sm]).max() / abs(s.P[sm]).max(), abs(e3[sm]).max() / abs(s.al[sm]).max())
o = max(off(s) for s in sw); line("(b) and solves the equations it came from", o < 5e-6, f"by slopes on the grid, r from 0.3 to 4.9, they miss by {o:.1e} of the wave")
def six(s):
    """(a)'s equations for the slopes of Y, X, B, om, with every term of the galaxy"""
    r, u, B = s.b.r, s.b.u, s.b; h = r[1] - r[0]; d = lambda F: (8 * (np.roll(F, -1) - np.roll(F, 1)) - np.roll(F, -2) + np.roll(F, 2)) / (24 * h * r); be, eta, Om, w = s.F[2:]; b = eta / (2 * r**7); om = w / r**5
    sm = (r > .6) & (r < 4.9)                                                              # nearer the middle the sums' own steps show
    for a in [1, 2, RE] + [r[i] for i in range(1, len(r)) if (B.sl[i] > 0) != (B.sl[i - 1] > 0)]: sm &= abs(r - a) > .02   # and off the places where the push sets in and ends
    G = (-s.q**2 * B.q * s.Y / 2 + 2 * B.mt * s.ta - Om / 4 + om) / (2 * B.e)
    es = [d(s.Y) - (2 * (B.q * s.X - u * s.th * be) / (u * B.q) - 2 * s.Y / u - B.q1 * s.Y / B.q), d(s.X) - ((s.Y - s.X) / (2 * u) + G / 2), d(b) - (B.q1 * s.Y / (2 * B.q) + s.th * be / B.q - 3.5 * b) / u, d(om) - (Om / 2 - 2.5 * om) / u]
    return max(abs(e[sm]).max() for e in es) / abs(s.Y[sm]).max()
bd = Ball(grid(4000, 60.), 1e5); sd = Swing(bd, 1.5); right = six(sd)
bw = Ball(grid(4000, 60.), 1e5); bw.de = bw.de * -5; bw.mt = bw.mt * -3; bw.mt1 = bw.mt1 * -3; sx = Swing(bw, 1.5); sx.b = bd; wrong = six(sx)
line("(b) in a galaxy 100,000 times as deep, where the galaxy's own terms can be seen", right < 1e-6 and wrong > 1e2 * right, f"(a)'s equations are missed by {right:.0e}, r from 0.6 to 4.9; with two of those terms wrong in the sums, by {wrong:.0e}")
b0 = Ball(grid(4000, 60.), 1e-9); s0 = Swing(b0, 1.5); s1_ = sw[1]; rr_ = b.r; hit = [abs((s1_.ta - s0.ta) * rr_**3)[m_].max() / abs(s0.ta * rr_**3)[m_].max() for m_ in ((rr_ > .1) & (rr_ < 4), rr_ > 20)]
line("(b) how much the galaxy changes the wave", max(hit) < 1e-4, f"against empty space, swing 1.5: {hit[0]:.1e} of the wave within r = 4, {hit[1]:.1e} beyond r = 20")

# ---------- (c) the sum over the swings
NQ = 160; hs = (np.arange(NQ) + .5) / NQ + 1; wt = (hs - 1) * (2 - hs) / NQ
b2 = Ball(grid(1200, 60.)); al = [Swing(b2, q, 8) for q in hs]; r = b2.r
H = {k: np.array([getattr(s, k) for s in al]) for k in ("ta", "al", "X", "Y")}; H["be"] = np.array([s.F[2] for s in al]); H["xi0"] = np.array([s.xi[0] for s in al]); H["xi1"] = np.array([s.xi[1] for s in al])
co = lambda k, t: (wt * np.cos(hs * t)) @ H[k]; si = lambda k, t: (-wt * hs * np.sin(hs * t)) @ H[k]
shell = (r > 1) & (r < 2); lo = co("ta", 0.)[shell].min(); line("(c) at t = 0 it stands in the shell", lo > 0, f"ta there from {lo:.4f} to {co('ta', 0.)[shell].max():.4f}")
near = r <= 4; ts = [5., 10., 20., 40.]; fade = [abs(co("ta", t)[near]).max() * (1 + t) for t in ts]
line("(c) it fades within r = 4", max(fade) < 1.2 * fade[0] + 1e-9 and abs(co("ta", 40.)[near]).max() < .02 * co("ta", 0.)[0], "ta times 1 + t at t = 5, 10, 20, 40: " + ", ".join(f"{x:.4f}" for x in fade))
far = [abs(r**4 * co("ta", 3.))[(r > a) & (r <= 2 * a)].max() for a in (7, 14, 28)]; one = [abs(r**4 * al[80].ta)[(r > a) & (r <= 2 * a)].max() for a in (7, 14, 28)]
line("(c) far out it fades as 1/r^4, one swing alone only as 1/r^3", far[2] < far[0] * 1.2 and one[2] > 3 * one[0], "r^4 ta beyond 7, 14, 28: " + ", ".join(f"{x:.3f}" for x in far) + "; one swing " + ", ".join(f"{x:.2f}" for x in one))
# ---------- (d) the store, by its radial form (over 16 pi/15 times 1/(16 pi G))
def store(t):
    u, r4 = b2.u, b2.u**2; X, Y, T, A = si("X", t), si("Y", t), co("ta", t), co("al", t); chi = -(r * r / 4) * np.gradient(r**6 * np.gradient(T, r), r) / r**6
    chi = T - A - r * np.gradient(A, r); mt = r4 * b2.mt; ma = r4 * (4 * b2.mt + b2.u * b2.de); w = [r**6 * M for M in b2.M]
    mot = b2.q * r4 * (X**2 + Y**2 / 4); st = sum(w[j] * b2.f**5 / b2.n * (si(f"xi{j}", t) + si("be", t))**2 for j in (0, 1)); hold = b2.e * u * chi**2 + ma * A**2 + mt * T**2 + sum(w[j] * b2.Kp[j] * co(f"xi{j}", t)**2 for j in (0, 1))
    I = lambda F: ((F[1:] + F[:-1]) / 2 * np.diff(r)).sum(); return I(mot + st + hold), I(st), I((mot + st + abs(hold)) * near)
Es = {t: store(t) for t in (0., 4., 9., 17., 30.)}; tot = [x[0] for x in Es.values()]
line("(d) the store is above zero and the same at all times", min(tot) > 0 and max(tot) / min(tot) - 1 < 2e-3, "at t = 0, 4, 9, 17, 30: " + ", ".join(f"{x:.5f}" for x in tot))
line("(d) none of it stays within r = 4", Es[30.][2] < 1e-3 * tot[0], "share within r = 4: " + ", ".join(f"{x[2] / x[0]:.1e}" for x in Es.values()))
line("(d) matter's part of the motion", max(x[1] for x in Es.values()) < 1e-6 * tot[0], f"at most {max(x[1] for x in Es.values()) / tot[0]:.1e} of the store")
# ---------- (e) forward in time from the same start
def forward(T, N=1100, rm=16.):
    h = rm / N; rr = (np.arange(N) + .5) * h; B = Ball(rr); u = rr**2; rf = np.arange(N + 1) * h; cI = lambda F: np.concatenate([[0], np.cumsum(F) * h]); g = lambda k: np.interp(rr, r, co(k, 0.))
    t = g("ta"); xi = [g("xi0"), g("xi1")]; ga_ = [0 * t, 0 * t]; P = 0 * t; mt = u * u * B.mt; ma = u * u * (4 * B.mt + u * B.de); mtp = np.gradient(mt, h); r5, r6 = rr**5, rr**6
    def push(t, xi):
        tp = np.zeros(N + 1); tp[1:-1] = (t[1:] - t[:-1]) / h; tp[-1] = tp[-2]; c = -np.diff(rf**6 * tp) / h / (4 * u * u); rt = rr * (tp[1:] + tp[:-1]) / 2; a = t + rt / 4
        S = -2 * ma * a - 2 * mt * t + 2 * rr * mtp * t + 2 * mt * (t + rt) + 2 * r6 * sum(B.M[j] * B.Kp[j] * xi[j] for j in (0, 1)); G = cI(4 * S / r5); wp = rf**4 * (G - G[-1]); w = cI((wp[1:] + wp[:-1]) / 2)
        return -2 * B.e * u * c - 2 * mt * t - (w[1:] + w[:-1]) / 2 / rr + (wp[1:] + wp[:-1]) / 8
    dt = .1 * h; n = int(round(T / dt)); dt = T / n; P = P + dt / 2 * push(t, xi)
    for i in range(n):
        Y = 2 * P / (B.q * u * u); F = cI(u * u * (2 * u * B.q1 / B.q) * Y + 4 * r6 * (B.f**5 / B.n / B.q) * (B.M[0] * ga_[0] + B.M[1] * ga_[1])); bp = np.zeros(N + 1); bp[1:] = F[1:] / rf[1:]**6
        be = -np.concatenate([np.cumsum((bp[1:-1] * h)[::-1])[::-1], [0]]) - bp[-1] * h / 2 - F[-1] / (5 * rm**5); t = t + dt * (Y + be + rr * (bp[1:] + bp[:-1]) / 2)
        xi = [xi[j] + dt * (ga_[j] - be) for j in (0, 1)]; P = P + dt * push(t, xi); ga_ = [ga_[j] - dt * B.kap[j] * xi[j] for j in (0, 1)]
    return rr, t
rr, t3 = forward(3.); want = np.interp(rr, r, co("ta", 3.)); m = (rr < 8) & (rr > .2); miss = abs((t3 - want) * rr**3)[m].max() / abs(want * rr**3)[m].max()
line("(e) run forward in time it is the same wave at t = 3", miss < .01, f"they differ by {miss:.1e} of the wave, r from 0.2 to 8")
print(f"{good} pass, {bad} fail" + ("   (wrong formulas put in on purpose)" if MUT else ""))
print(f"secs {time.time() - T0:.0f}", file=sys.stderr)
