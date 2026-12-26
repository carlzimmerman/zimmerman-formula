#!/usr/bin/env python3
"""OWH16: the slice's conditions as written in OWH16_Statement.lean, held against numbers got by other ways. Usage: python3 -B owh16_check.py [known|nature|boxes|rivals] [n]
known   York's way of telling a slice: curvature, bending, clock's equation (exact fractions / jets)       nature  where W4 and Mild stand for the two footings
boxes   whole states solved in two-dimensional boxes from starts far apart: how many answers               rivals  slices with a ring of flux added: is their volume larger (W2)
No data are read. Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import sys, itertools
from fractions import Fraction
import numpy as np
np.seterr(all="ignore")
what = sys.argv[1] if len(sys.argv) > 1 else "known"
bad = []
def say(ok, line):
    print(("ok   " if ok else "FAIL ") + line)
    if not ok: bad.append(line)

# ---------------------------------------------------------------- known
class Jet:
    """a function near one point: value, slopes, second slopes, in exact fractions"""
    def __init__(s, v, g=None, H=None): s.v = Fraction(v); s.g = g or [Fraction(0)] * 3; s.H = H or [[Fraction(0)] * 3 for _ in range(3)]
    def __add__(s, o): o = o if isinstance(o, Jet) else Jet(o); return Jet(s.v + o.v, [x + y for x, y in zip(s.g, o.g)], [[x + y for x, y in zip(p, q)] for p, q in zip(s.H, o.H)])
    __radd__ = __add__
    def __mul__(s, o):
        o = o if isinstance(o, Jet) else Jet(o)
        return Jet(s.v * o.v, [s.v * y + o.v * x for x, y in zip(s.g, o.g)], [[s.v * o.H[i][j] + o.v * s.H[i][j] + s.g[i] * o.g[j] + s.g[j] * o.g[i] for j in range(3)] for i in range(3)])
    __rmul__ = __mul__
    def __neg__(s): return s * -1
    def __sub__(s, o): return s + (-1) * o
    def inv(s): w = 1 / s.v; return Jet(w, [-w * w * x for x in s.g], [[2 * w ** 3 * s.g[i] * s.g[j] - w * w * s.H[i][j] for j in range(3)] for i in range(3)])
    def __pow__(s, n):
        r, b = Jet(1), s if n >= 0 else s.inv()
        for _ in range(abs(n)): r = r * b
        return r
    def d(s, i): return Jet(s.g[i], list(s.H[i]))                    # good to one slope less
def known():
    import sympy as sp
    rng = np.random.default_rng(16); r3 = range(3)
    r = lambda k=9: Fraction(int(rng.integers(-k, k + 1)), 20)
    def quad(c0): H = [[r() for _ in r3] for _ in r3]; return Jet(c0, [r() for _ in r3], [[H[min(i, j)][max(i, j)] for j in r3] for i in r3])
    sym = lambda l: [[l[[[0, 1, 2], [1, 3, 4], [2, 4, 5]][i][j]] for j in r3] for i in r3]
    def inverse(h):
        c = [[h[(j + 1) % 3][(i + 1) % 3] * h[(j + 2) % 3][(i + 2) % 3] - h[(j + 1) % 3][(i + 2) % 3] * h[(j + 2) % 3][(i + 1) % 3] for j in r3] for i in r3]
        w = sum(h[0][k] * c[k][0] for k in r3).inv(); return [[c[i][j] * w for j in r3] for i in r3]
    def christoffel(h):
        hi = inverse(h); return hi, [[[sum(hi[l][m] * (h[m][i].d(j) + h[m][j].d(i) - h[i][j].d(m)) for m in r3) * Fraction(1, 2) for j in r3] for i in r3] for l in r3]
    def curvature(h):
        hi, G = christoffel(h)
        ric = lambda i, j: sum(G[l][i][j].g[l] - G[l][i][l].g[j] for l in r3) + sum(G[l][l][m].v * G[m][i][j].v - G[l][j][m].v * G[m][i][l].v for l in r3 for m in r3)
        return sum(hi[i][j].v * ric(i, j) for i in r3 for j in r3)
    def lap(h, f):
        hi, G = christoffel(h); return sum(hi[i][j].v * (f.H[i][j] - sum(G[l][i][j].v * f.g[l] for l in r3)) for i in r3 for j in r3)
    for t in range(3):
        h = sym([quad(int(k in (0, 3, 5)) + r() / 3) for k in range(6)]); phi = quad(Fraction(3, 2)); f0 = phi.v; H = [[h[i][j] * phi ** 4 for j in r3] for i in r3]
        left = curvature(H); right = f0 ** -5 * (-8 * lap(h, phi) + curvature(h) * f0)
        say(left == right, f"curvature of phi^4 (shape) is phi^-5 (-8 D^2 phi + R phi), exactly, metric {t + 1} with all slopes and second slopes: {float(left):.8g}")
        # bending: D_j of (phi^-10 B^ij) in the slice = phi^-10 D_j B^ij in the shape, for B without trace
        hi, G = christoffel(h); Hi, GH = christoffel(H); B = sym([quad(r()) for _ in range(6)]); tr = sum(h[i][j] * B[i][j] for i in r3 for j in r3)
        B = [[B[i][j] - hi[i][j] * tr * Fraction(1, 3) for j in r3] for i in r3]; K = [[B[i][j] * phi ** -10 for j in r3] for i in r3]
        div = lambda T, C: [sum(T[i][j].g[j] + sum(C[i][j][l].v * T[l][j].v + C[j][j][l].v * T[i][l].v for l in r3) for j in r3) for i in r3]
        say(div(K, GH) == [f0 ** -10 * v for v in div(B, G)], f"momentum: D_j k^ij of the slice is phi^-10 D_j B^ij of the shape, exactly, metric {t + 1}")
        sq = lambda g, T: sum(g[i][k].v * g[j][l].v * T[i][j].v * T[k][l].v for i, j, k, l in itertools.product(r3, repeat=4))
        say(sq(H, K) == sq(h, B) / f0 ** 12, f"and its square is |B|^2/phi^12, exactly, metric {t + 1}")
    # the clock's equation is the energy condition's change with the size, read the other way round
    A2, be, a, n, m, p, D, e, w, nu, u, W2 = sp.symbols("A2 be a n m p D e w nu u W2", positive=True)
    rho = lambda f: n / f ** 6 * sp.sqrt(m ** 2 + p ** 2 / f ** 4); st = n * p ** 2 / sp.sqrt(m ** 2 + p ** 2)
    # per volume at size 1, R from the energy condition at size 1; flux of coordinate surfaces fixed: D -> D/f^4, W' = e
    en = D * e - w; f = sp.exp(u)
    Wf = en + e * (D / f ** 4 - D)                                  # to first order in the change of the flux's size
    R = A2 - be + 4 * a ** 2 * en + 2 * rho(1)
    E = f ** -1 * (R * f - A2 * f ** -7 + be * f ** 5 - (4 * a ** 2 * Wf + 2 * rho(f)) * f ** 5)
    got = sp.simplify(sp.diff(E, u).subs(u, 0)); want = 4 * (2 * A2 + be + rho(1) + st + 4 * a ** 2 * w)
    say(sp.simplify(got - want) == 0, "the clock's equation: change of the energy condition with the size = 4 (2 k_ij k^ij - 2 Lambda + 8 pi G (rho + S) + 4 a^2 wt), k_ij k^ij = A2 + k^2/3")
    k, L = sp.symbols("k Lambda", positive=True)
    owh15 = 2 * ((A2 + k ** 2 / 3 - L + (rho(1) + st) / 2) + 2 * a ** 2 * w)
    say(sp.simplify(owh15 - want.subs(be, 2 * k ** 2 / 3 - 2 * L) / 4) == 0, "it is OWH15's clock condition times two, with b = 3: 2 x 3 a nu Y = 6 a nu Y")
    say(sp.simplify(sp.diff(-(-4 * a) * nu * f ** 6, u).subs(u, 0) - 4 * 6 * a * nu) == 0, "and the potential's term too: 4 a Y (change of nu phi^6) = 4 x 6 a nu Y")
    # tangent line of matter's energy
    rng = np.random.default_rng(5); worst = 1
    for _ in range(200000):
        mm, pp, uu = rng.random(), rng.random() * 3, rng.normal() * 2
        r0 = np.sqrt(mm ** 2 + pp ** 2); worst = min(worst, (np.exp(4 * uu) * np.exp(-6 * uu) * np.sqrt(mm ** 2 + pp ** 2 * np.exp(-4 * uu)) - r0 + 2 * (r0 + pp ** 2 / r0) * uu) / r0)
    say(worst > -1e-12, f"matter's energy at another size lies above its tangent: least {worst:.1e} in 200000 draws")

# ---------------------------------------------------------------- nature
G, c = 6.6743e-11, 2.99792458e8
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
H0, Om, Oc = 67.4e3 / 3.0857e22, 0.315, 0.265
def nature():
    toll = lambda q, tau: 1 + 2 * tau * q ** 3
    rng = np.random.default_rng(1); thr = lambda m: .0741 * np.sqrt(Om * m + 1 - Om); m1 = 10 ** rng.uniform(-6, 9, 400000); m2 = m1 * 10 ** rng.uniform(0, 6, 400000)
    share = ((thr(m2) - thr(m1)) * m1 / ((m2 - m1) * thr(m1))).max()
    say(share <= .5, f"the threshold on record, 0.0741 H/H0 told by the mean charge, moves as Slow asks: share {share:.4f} at most in 400000 pairs, tau = 1/2 allowed; it is 1 at 1+z = {((1 / .0741 ** 2 - 1 + Om) / Om) ** (1 / 3):.2f}")
    for name, a0 in FOOT.items():
        a = a0 / c ** 2; D1 = 3 * H0 ** 2 * Om / c ** 2; anu = Oc / Om / 2                # a nu = 4 pi G rho_calm/c^2 in units of D
        print(f"-- {name}: a0/c^2 = {a:.4e} per m, 8 pi G rho/c^2 today = {D1:.4e} per m^2 = {D1 / a ** 2:.1f} a^2")
        aD = lambda A: a ** 2 * .0741 ** 2 * (Om * A ** -3 + 1 - Om) / (D1 * A ** -3)      # a^2 D0^2 over D when space is A times today's
        say(max(aD(A) for A in np.logspace(-3, 0, 400)) <= 1e-3, f"a^2 D0^2 is at most {aD(1):.1e} D from 1+z = 1000 to today, 1e-3 allowed in W4")
        def left(A, y, m, M, q, tau): k = toll(q, tau); return 64 * y ** 2 * q ** 2 * k / m ** 2, (2 * (M - m) + (6 + 8 * k) * anu * y + 64 * aD(A) * y ** 2 * q ** 2 * k ** 2 / m) / m
        for y, m, M, q, tau in [(1e-4, .95, 1.05, 10, .5), (4e-5, .99, 1.01, 15, .5), (1e-4, .99, 1.01, 1000, 0), (1e-4, .95, 1.05, 2, .5)]:
            u, v = left(1, y, m, M, q, tau)
            say(u <= 1 and v < 1, f"flat even universe today, depth {y:g}, clock {m} to {M}, lengths up to {q} times{'' if tau else ', threshold held'}: shallow {u:.3f}, dense {v:.3f} of what is allowed")
        big = max(q for q in np.arange(2, 40, .1) if max(left(1, 1e-4, .95, 1.05, q, .5)) < 1); far = max(A for A in np.logspace(0, 3, 3000) if max(left(A, 1e-4, .95, 1.05, 10, .5)) < 1)
        print(f"     largest factor between lengths at depth 1e-4 and clock 0.95 to 1.05: {big:.1f}; with a factor 10 the conditions hold until space has grown {far:.1f} times")

# ---------------------------------------------------------------- boxes
def tools(n):
    k = np.fft.fftfreq(n, 1 / n); I = np.eye(n)
    d = np.real(np.fft.ifft(1j * k[:, None] * np.fft.fft(I, axis=0), axis=0)); d = (d - d.T) / 2          # n odd: exact, antisymmetric
    return np.kron(d, I), np.kron(I, d)
t64, w64 = np.polynomial.legendre.leggauss(32); t64 = (t64 + 1) / 2; w64 = w64 / 2
class Law:
    """the law with its corners rounded, so that Newton's way works: D = (D0^8 + (e/(1+e))^8)^(1/8) e/sqrt(e^2 + d^2) + eps e. It is convex and steep too"""
    def __init__(s, eps, d=.03): s.eps, s.d = eps, d
    def disp(s, e, D0): return (D0 ** 8 + (e / (1 + e)) ** 8) ** .125 * e / np.sqrt(e ** 2 + s.d ** 2) + s.eps * e
    def wt(s, e, D0): return e * sum(w * s.disp(e * t, D0) for w, t in zip(w64, t64))
class Box:
    def __init__(b, n, seed, a, lumps, Rh=0., moving=0., dense=0.):
        b.n = n; b.Dx, b.Dy = tools(n); b.N = n * n; rng = np.random.default_rng(seed); x = 2 * np.pi * np.arange(n) / n; X, Y = np.meshgrid(x, x, indexing="ij")
        def lump():
            f = sum(rng.normal() * np.cos(i * X + j * Y + rng.uniform(0, 7)) / (1 + i * i + j * j) for i in range(0, 3) for j in range(-2, 3) if (i, j) != (0, 0)); return (f / np.abs(f).max()).ravel()
        b.a, b.eps = a, .003; b.law = Law(b.eps); b.thr = lambda V: .0741 * np.sqrt(dense / V + .685)      # dense: Om (1+z)^3 at size 1
        b.num = .12 * (1 + lumps * lump()); b.p = moving * (1 + .5 * lump()); b.s = b.num * .84 / (2 * a) * (1 + .3 * lumps * lump())     # 8 pi G rho; a nu = half of the calm part
        b.R = Rh * lump(); b.B2 = .02 * (1 + lump()) ** 2 * moving; b.be = .24
    def rho(b, f): return b.num / f ** 6 * np.sqrt(1 + b.p ** 2 / f ** 4)
    def st(b, f): return b.num / f ** 6 * (b.p ** 2 / f ** 4) / np.sqrt(1 + b.p ** 2 / f ** 4)
    def push(b, phi, N, Y, D0):
        gx, gy = b.Dx @ Y, b.Dy @ Y; h = -1 / (b.a * N * phi ** 2); Fx, Fy = h * gx, h * gy; e = np.sqrt(Fx ** 2 + Fy ** 2 + 1e-30); return Fx, Fy, e, b.law.disp(e, D0)
    def left(b, z):
        N0 = b.N; phi, N, Y, c1 = z[:N0], z[N0:2 * N0], z[2 * N0:3 * N0], z[3 * N0]
        up = (lambda v: v[:, None]) if z.ndim > 1 else (lambda v: v); num, p, s, R, B2 = map(up, (b.num, b.p, b.s, b.R, b.B2))
        V = np.sum(phi ** 6, axis=0); D0 = b.thr(V / N0); Fx, Fy, e, D = b.push(phi, N, Y, D0); P = [phi ** 4 * D / e * F for F in (Fx, Fy)]; nu = b.s.sum() / V; wt = b.law.wt(e, D0); root = np.sqrt(1 + p ** 2 / phi ** 4); rho = num / phi ** 6 * root; st = num / phi ** 6 * p ** 2 / phi ** 4 / root
        g = b.Dx @ P[0] + b.Dy @ P[1] - (s - nu * phi ** 6)
        E = -8 * (b.Dx @ (b.Dx @ phi) + b.Dy @ (b.Dy @ phi)) + R * phi - B2 / phi ** 7 + b.be * phi ** 5 - (4 * b.a ** 2 * (D * e - wt) + 2 * rho) * phi ** 5
        C = -2 * (b.Dx @ (phi ** 2 * (b.Dx @ N)) + b.Dy @ (phi ** 2 * (b.Dy @ N))) + phi ** 6 * ((2 * B2 / phi ** 12 + b.be + rho + st + 4 * b.a ** 2 * wt) * N + 6 * b.a * nu * Y - c1)
        return np.concatenate([E, C, g + np.mean(Y, axis=0), (np.sum(phi ** 6 * (N - 1), axis=0) / N0)[None]])
    def solve(b, z, steps=60):
        m = len(z); why = "no answer in 60 steps"
        for it in range(steps):
            r = b.left(z); size = np.abs(r).max()
            if size < 1e-10: return z, "answer"
            J = np.imag(b.left(z[:, None] + 1e-30j * np.eye(m))) / 1e-30
            dz = np.linalg.solve(J, -r); t = 1.
            while t > 1e-6:
                y = z + t * dz
                if (y[:2 * b.N] > 0).all() and np.isfinite(rr := b.left(y)).all() and np.linalg.norm(rr) < (1 - .1 * t) * np.linalg.norm(r): break
                t /= 2
            else: return None, "stuck"
            z = y
        return None, why
    def start(b, seed, rough):
        rng = np.random.default_rng(seed); lump = lambda s: s * np.array([rng.normal() for _ in range(b.N)]) if s else 0
        x = 2 * np.pi * np.arange(b.n) / b.n; X, Y = np.meshgrid(x, x, indexing="ij"); w = lambda s: (s * np.cos(rng.integers(1, 3) * X + rng.integers(-2, 3) * Y + rng.uniform(0, 7))).ravel()
        size = [1., .55, 1.7, 1.][seed % 4]
        return np.concatenate([size * np.exp(w(rough)), np.exp(w(rough)), .02 * b.a * w(1.) * (1 + rough), [.3]])

def boxes(n):
    tot = 0
    for seed, a, lumps, Rh, mv, de in [(1, .05, .5, 0., 0., .315), (2, .05, .9, .1, .3, .315), (3, .15, .5, .1, .3, .315), (4, .01, .5, 0., 0., 100.), (5, .005, .5, .1, .5, 400.), (6, .4, .9, .2, 1., .315)]:
        if only and seed != only: continue
        b = Box(n, seed, a, lumps, Rh, mv, de); got = []; words = []
        for k in range(4):
            z, w = b.solve(b.start(k, [0., .2, .3, .4][k])); words.append(w)
            if z is not None: got.append(z)
        if not got: print(f"     box {seed}, a = {a}: {words}"); continue
        ref = got[0]; far = max(np.abs(z[:2 * b.N] - ref[:2 * b.N]).max() for z in got); N0 = b.N; phi, N, Y = ref[:N0], ref[N0:2 * N0], ref[2 * N0:3 * N0]; V = np.mean(phi ** 6); D0 = b.thr(V); e = b.push(phi, N, Y, D0)[2]; mean = np.mean(phi ** 6 * b.rho(phi)) / V; nu = b.s.mean() / V; y = np.ptp(Y); m, M = N.min(), N.max(); q = 1.2; k = 1 + q ** 3
        dense = (b.be * (M - m) + (6 + 8 * k) * a * nu * y + 64 * a ** 2 * y ** 2 * q ** 2 * k ** 2 * D0 ** 2 / m) / (m * mean); shal = 8 * y * q * np.sqrt(k) / m
        say(far < 1e-7, f"box {seed}, a = {a:4}: {len(got)} of 4 starts end, all on one answer (they differ by {far:.0e}); threshold {D0:.2f}, push up to {e.max():.2f} a0, size {phi.min():.3f} to {phi.max():.3f}, clock {m:.3f} to {M:.3f}, depth {y:.1e}; W2's conditions for lengths 1.2 times longer or shorter {'met' if dense < 1 and shal <= 1 else 'NOT met'} (shallow {shal ** 2:.2f}, dense {dense:.2f})")
        tot += len(got)
    print(f"     {tot} answers of {4 if only else 24} starts")

def rivals(n):
    for seed, a, lumps, Rh, mv, de in [(1, .05, .5, 0., 0., .315), (2, .05, .9, .1, .3, .315), (4, .01, .5, 0., 0., 100.), (5, .005, .5, .1, .5, 400.)]:
        b = Box(n, seed, a, lumps, Rh, mv, de); z, w = b.solve(b.start(0, 0.))
        if z is None: print("     box", seed, w); continue
        phi, N, Y = z[:b.N], z[b.N:2 * b.N], z[2 * b.N:3 * b.N]; V1 = np.sum(phi ** 6); Fx, Fy, e, D = b.push(phi, N, Y, b.thr(V1 / b.N)); P0 = [phi ** 4 * D / e * F for F in (Fx, Fy)]; out = []
        L = b.Dx @ b.Dx + b.Dy @ b.Dy; Li = np.linalg.pinv(L); rng = np.random.default_rng(seed); x = 2 * np.pi * np.arange(n) / n; X, Yy = np.meshgrid(x, x, indexing="ij")
        inv = lambda D, D0: solve_law(b.law, D, D0)
        for amp in (.0, .01, .1, .1, 1., 1.):
            psi = amp * sum(rng.normal() * np.cos(i * X + j * Yy + rng.uniform(0, 7)) for i in range(3) for j in range(-2, 3)).ravel(); ring = [b.Dy @ psi + amp * rng.normal(), -b.Dx @ psi]; f = phi.copy()
            for it in range(40):                                     # energy and charge conditions for the size alone, the flux P0 + ring + what the even charge asks
                def flux(f): nu = b.s.sum() / np.sum(f ** 6); chi = Li @ (b.s - nu * f ** 6 - (b.Dx @ P0[0] + b.Dy @ P0[1])); return [P0[0] + ring[0] + b.Dx @ chi, P0[1] + ring[1] + b.Dy @ chi]
                def E(f):
                    P = flux(f); d = np.sqrt(P[0] ** 2 + P[1] ** 2) / f ** 4; D0 = b.thr(np.mean(f ** 6)); ee = inv(d, D0); return -8 * (L @ f) + b.R * f - b.B2 / f ** 7 + b.be * f ** 5 - (4 * b.a ** 2 * (d * ee - b.law.wt(ee, D0)) + 2 * b.rho(f)) * f ** 5
                r = E(f)
                if np.abs(r).max() < 1e-10: break
                h = 1e-6; J = np.array([(E(f + h * np.eye(1, b.N, i).ravel()) - E(f - h * np.eye(1, b.N, i).ravel())) / (2 * h) for i in range(b.N)]).T; f = f - np.linalg.solve(J, r)
            out.append((np.sum(f ** 6) / V1 - 1, np.abs(E(f)).max()))
        say(all(v > -1e-9 and r < 1e-7 for v, r in out), f"box {seed}, a = {a}: rings of flux 0, .01, .1, .1, 1, 1: volume larger by " + ", ".join(f"{v:.1e}" for v, _ in out))
def solve_law(law, D, D0):
    lo, hi = np.zeros_like(D), np.full_like(D, D.max() / law.eps + 1)
    for _ in range(90):
        mid = (lo + hi) / 2; up = law.disp(mid, D0) < D; lo, hi = np.where(up, mid, lo), np.where(up, hi, mid)
    return (lo + hi) / 2

n = int(sys.argv[2]) if len(sys.argv) > 2 else (9 if what == "boxes" else 7)
only = int(sys.argv[3]) if len(sys.argv) > 3 else 0        # one box alone
{"known": known, "nature": nature, "boxes": lambda: boxes(n), "rivals": lambda: rivals(n)}[what]()
print("ALL AS WANTED" if not bad else f"{len(bad)} NOT AS WANTED"); sys.exit(1 if bad else 0)
