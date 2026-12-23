"""NOGO checks, plain Python, no arrays. python3 -B nogo_check.py > nogo_check.out ; NOGO_MUTATE=1 python3 -B nogo_check.py > nogo_check_MUTATE.out (must exit 1)
kappa = 1/2 is FITTED; the values of kappa below are inputs of a test, none is proposed."""
import math, os, sys
MUT = os.environ.get("NOGO_MUTATE") == "1"; bad = 0
def ck(name, x, line):
    global bad; ok = x <= line; bad += not ok; print(("PASS " if ok else "FAIL ") + f"{name}: {x:.2e} (line {line:.0e})")
# A. current of the clock for a free function F(X, X'), one space direction: d/d eps of the action against -(n_t + (n v)_x)
phi = lambda x, t: .3 * math.sin(x) * math.cos(.7 * t); chi0 = lambda x, t: .2 * math.sin(1.3 * x + .4) * math.sin(t + .2) + .1 * x * t
F = lambda X, Y: -.5 * X * X + .4 * Y ** 3 / 3 + X * X * Y * Y / 7 + .1 * X ** 3
FX = lambda X, Y: -X + 2 * X * Y * Y / 7 + .3 * X * X
FY = lambda X, Y: .4 * Y * Y + 2 * X * X * Y / 7
h = 1e-3; dx = lambda f: (lambda x, t: (f(x + h, t) - f(x - h, t)) / 2 / h); dt = lambda f: (lambda x, t: (f(x, t + h) - f(x, t - h)) / 2 / h)
def Xof(c): cx, ct = dx(c), dt(c); return lambda x, t: phi(x, t) + ct(x, t) + .5 * cx(x, t) ** 2
X = Xof(chi0); XY = dx(X); v = dx(chi0); G2 = dx(lambda x, t: FY(X(x, t), XY(x, t))); n = lambda x, t: -(FX(X(x, t), XY(x, t)) - G2(x, t))
bump = lambda x, t: (max(0., 1 - ((x - .5) / .4) ** 2) * max(0., 1 - ((t - .3) / .4) ** 2)) ** 4
N = 48; pts = [(.1 + .8 * (i + .5) / N, -.1 + .8 * (j + .5) / N) for i in range(N) for j in range(N)]; w = (.8 / N) ** 2; e = 1e-3
S = lambda s: sum(F(Y(x, t), dx(Y)(x, t)) for Y in [Xof(lambda x, t: chi0(x, t) + s * bump(x, t))] for x, t in pts) * w
lhs = (S(e) - S(-e)) / 2 / e; nt, nvx = dt(n), dx(lambda x, t: n(x, t) * v(x, t)); rhs = sum(bump(x, t) * (nt(x, t) + nvx(x, t)) for x, t in pts) * w
ck("A  current n v for a free F, relative difference", abs(lhs / rhs - 1), 1e-3)
# B. slope of X = gravity + acceleration of the flow
Dv = lambda x, t: dt(v)(x, t) + v(x, t) * dx(v)(x, t); ck("B  X' = phi' + Dv/Dt", max(abs(XY(x, t) - dx(phi)(x, t) - Dv(x, t)) for x, t in pts[::97]), 1e-5)
# C. force of an even clock push p on a charge M for a strongly nonlinear law N = |grad X| grad X (its weak end): p M, through a far sphere
p = .7
def grad(x, y, z): q = (x * x / 2 + y * y + z * z) ** -1.5; return -.5 * x * q, -y * q, -z * q      # disturbance solving the law linearised about p
nm, na = 160, 48
def far(R):
    """full stress N_j d_x X - F n_x of the nonlinear law F = |grad X|^3/3, N = |grad X| grad X, over a sphere, the even push taken off; and the flux of N, which is the hung charge"""
    M = Fo = 0.; cf = .5 if MUT else 1 / 3                                      # MUTATE: wrong energy for the law
    for i in range(nm):
        c = -1 + 2 * (i + .5) / nm; s = math.sqrt(1 - c * c)
        for j in range(na):
            a = 2 * math.pi * (j + .5) / na; nx, ny, nz = c, s * math.cos(a), s * math.sin(a); g = grad(R * nx, R * ny, R * nz); dS = R * R * (2 / nm) * (2 * math.pi / na)
            Y = (p + g[0], g[1], g[2]); q = math.sqrt(Y[0] ** 2 + Y[1] ** 2 + Y[2] ** 2); f = q * (Y[0] * nx + Y[1] * ny + Y[2] * nz)
            M += (f - p * p * nx) * dS; Fo += (f * Y[0] - cf * q ** 3 * nx - (p ** 3 - cf * p ** 3) * nx) * dS
    return Fo / (p * M) - 1
u, w2 = far(6.), far(60.); print(f"   C  misfit of force = p M at radius 6 and 60: {u:.2e}, {w2:.2e}")
ck("C  force over p M minus 1 far out, full nonlinear stress", abs(w2), 1e-3)
# D. scaling of slow weak fields: a0 t, lengths t, masses t^3, mu/t, L t: every argument of the energy unchanged
for t in (.1, 3., 40.):
    a0, X0, r, mu, L = 1.2, .8, 2.3, .9, .4; arg = lambda a, X, r, mu, L: (X / r / a, mu * X / a, L * X / r / r / a)
    ck(f"D  arguments at t = {t}", max(abs(u / w_ - 1) for u, w_ in zip(arg(t * a0, t * t * X0, t * r, mu / t, t * L), arg(a0, X0, r, mu, L))), 1e-12)
# E. even expansion with an energy s a0^2/K at zero pull; units 2K = 1 for densities, matter 0.3, footing density 0.7
def age(rhoL, k=2000): return sum(1 / k / math.sqrt(.3 / ((i + .5) / k) + rhoL * ((i + .5) / k) ** 2) for i in range(k))
s = 5.; ref = age(.7); worst = 0.
for a0 in (.05, .2, .9):
    Lam = .7 if MUT else .7 - 2 * s * a0 ** 2                                   # MUTATE: Lambda locked, the same for every a0
    worst = max(worst, abs(age(Lam + 2 * s * a0 ** 2) / ref - 1))
ck("E  age of the even universe for three a0, Lambda free", worst, 1e-12)
# F. one scale only: 3 y^2 = 2 s with y = c H/a0 and kappa = sqrt(8 pi/3)/y give kappa = sqrt(4 pi/s)
ck("F  two ways to kappa(s)", max(abs(math.sqrt(8 * math.pi / 3) / math.sqrt(2 * s / 3) / math.sqrt(4 * math.pi / s) - 1) for s in (.5, 1, 4 * math.pi, 50, 500)), 1e-12)
# G. loops: a vertex with m legs carries a0^(2-m); a vacuum diagram with L loops carries a0^(2-2L)
import itertools
ok = all(sum(2 - m for m in vs) == 2 - 2 * (sum(vs) // 2 - len(vs) + 1) for k in range(1, 5) for vs in itertools.product(range(3, 7), repeat=k) if sum(vs) % 2 == 0); ck("G  loop count fails in", 0. if ok else 1., .5)
# H. numbers in SI
Gn, Ms, kpc, Gyr = 6.674e-11, 1.989e30, 3.0857e19, 3.15576e16
for r, m in ((100, 1e12), (300, 2e12), (500, 2e12)):
    q = math.sqrt((r * kpc) ** 3 / (Gn * m * Ms)) / Gyr; tf = math.pi / 2 / math.sqrt(2) * q; g = Gn * m * Ms / (r * kpc) ** 2; print(f"H  r {r} kpc, M {m:.0e} Msun: free fall from rest {tf:.2f} Gyr; moving share if fed evenly for 10 Gyr at most {tf / 10:.2f}; pull {g:.2e} m/s^2 = {g * Gyr / 1e3:.0f} km/s per Gyr")
mm = lambda x: math.log(1 + x) - x / (1 + x); print(f"H  ordinary halo, scale radius 30 kpc: mass inside 75, 100, 170 kpc over mass inside 300: {mm(2.5)/mm(10):.2f}, {mm(10/3)/mm(10):.2f}, {mm(17/3)/mm(10):.2f}")
print("H  fall over pull for halo/ordinary mass 1, 2.61, 10:", *(f"{1 / (1 + m):.2f}" for m in (1, 2.61, 10)))
print("ALL PASS" if not bad else f"{bad} FAIL"); sys.exit(1 if bad else 0)
