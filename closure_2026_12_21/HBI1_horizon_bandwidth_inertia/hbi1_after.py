#!/usr/bin/env python3
"""HBI1, three tests the frozen criteria left out (194c675fe2 does not contain them; every one was chosen after the results were known).
A  Has the universe lasted long enough? The memory of premise B2 is cut at the age of the universe.
B  Read as modified gravity (QUMOND) instead of inertia: the Galaxy's tide at Saturn, against Cassini.
C  Read as inertia, body by body: the Sun's own motion, against ranging to Mars (found by the audit; this is separate code).
Run: python3 hbi1_after.py > hbi1_after.out     Control: HBI1_MUTATE=1 (a universe 1000/H old, extra pull a thousand times weaker)
must fail exactly the three verdict checks A4, B3 and C2. Information only: no frozen word moves; kappa = 1/2 stays FITTED."""
import math, os, sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import digamma

MUT = os.environ.get("HBI1_MUTATE") == "1"
C, G, MS = 299792458.0, 6.67430e-11, 1.98892e30
H0, OL, GYR = 67.4 / 3.0856775814913673e19, 0.6847, 3.15576e16
H = H0 * math.sqrt(OL)
AGE = 2 / (3 * math.sqrt(OL)) * math.asinh(math.sqrt(OL / (1 - OL))) / H0
X = 1000.0 if MUT else H * AGE
WEAK = 1e-3 if MUT else 1.0
FAILS = []


def check(name, ok, note=""):
    print(("PASS  " if ok else "FAIL  ") + name + ("  " + note if note else ""))
    if not ok:
        FAILS.append(name)


# frequency grid (times in units of 1/H, so frequencies in units of H)
t = np.exp(np.linspace(math.log(1e-9), math.log(14), 60001))
w = np.gradient(np.log(t)) * t
w[[0, -1]] *= 0.5
b = 1 / np.expm1(2 * np.pi * t)
SP = {"scalar": t * b, "spinor": (t**2 + .25) / (np.exp(2 * np.pi * t) + 1),
      "light": t * (t**2 + 1) * b, "waves": t * (t**2 + 1) * (t**2 + 4) * b}
S0 = {"scalar": 1 / (2 * np.pi), "spinor": .125, "light": 1 / (2 * np.pi), "waves": 2 / np.pi}
AREA = {n: float((S * w).sum()) for n, S in SP.items()}
A = {n: AREA[n] / (math.pi / 2 * S0[n]) for n in SP}                       # a0 / (cH)
M2 = {n: float((t * t * SP[n] * w).sum()) / AREA[n] for n in SP}           # mean square frequency


def share(n, y, cut=None):
    """share of the noise power that survives the averaging; memory weight exp(-y x) on 0 < x < cut, adding up to one"""
    if cut is None:
        k = y * y / (y * y + t * t)
    else:
        norm = -np.expm1(-y * cut) / y if y * cut > 1e-9 else cut
        k = np.abs((1 - np.exp(-(y - 1j * t) * cut)) / (y - 1j * t))**2 / norm**2
    return float((SP[n] * k * w).sum()) / AREA[n]


print("HBI1: three tests the frozen criteria left out" + (" (CONTROL: universe 1000/H old, extra pull / 1000)" if MUT else ""))
print("\nA. Has there been enough time?")
print(f"age {AGE / GYR:.2f} Gyr; 1/H = {1 / H / GYR:.2f} Gyr for the dark energy alone; age x H = {H * AGE:.4f}")
law = lambda y: 12 * y * y * (math.log(y) - digamma(y)) - 6 * y
d = max(abs(share("scalar", y) - law(y)) for y in (.01, .1, 1 / 6, 1., 3.))
check("A1 without a cut the integral returns the lane's scalar law", d < 1e-6, f"largest difference {d:.1e}")
x = np.linspace(0, X, 400001)
y0, t0 = .1 * A["scalar"], .3
e = np.exp(-y0 * x)
num = abs(np.trapz(e * np.exp(1j * t0 * x), x) / np.trapz(e, x))**2 if hasattr(np, "trapz") else \
    abs(((e * np.exp(1j * t0 * x))[1:] + (e * np.exp(1j * t0 * x))[:-1]).sum() / (e[1:] + e[:-1]).sum())**2
z = abs((1 - np.exp(-(y0 - 1j * t0) * X)) / (y0 - 1j * t0))**2 / (-math.expm1(-y0 * X) / y0)**2
check("A2 the cut memory's closed form agrees with direct summation", abs(num - z) < 1e-6, f"{num:.8f} {z:.8f}")
PULLS = (.001, .1, 1., 10.)
print(f"share of Newton's pull, mu = g_N/g, at g/a0 = {PULLS}")
low = 1.
for n in SP:
    cut, free = [share(n, A[n] * p, X) for p in PULLS], [share(n, A[n] * p) for p in PULLS]
    floor = 1 - M2[n] * X * X / 4
    low = min(low, *cut)
    print(f"  {n:7s} memory cut at the age " + " ".join(f"{v:.4f}" for v in cut) + "   endless memory " +
          " ".join(f"{v:.4f}" for v in free) + f"   Lean floor {floor:.4f}")
    check(f"A3 {n}: never below the floor proved in Lean", min(cut) >= floor - 1e-9)
check("A4 THE MECHANISM HAS NO TIME: mu above 0.97 at every pull, for every field", low > .97, f"smallest {low:.4f}")
print("time needed before mu at g = 0.1 a0 is within 10 per cent of the endless law:")
for n in SP:
    y, lo, hi = .1 * A[n], 1., 3000.
    goal = 1.1 * share(n, y)
    for _ in range(60):
        m = math.sqrt(lo * hi)
        lo, hi = (m, hi) if share(n, y, m) > goal else (lo, m)
    print(f"  {n:7s} {lo:6.0f} / H = {lo / H / GYR:7.0f} Gyr = {lo / (H * AGE):5.0f} times the age")
print("if the missing past counts as silence instead (the weight then does not add up to one), mu at g = a0 is at most:")
print("  " + ", ".join(f"{n} {math.expm1(-A[n] * H * AGE)**2:.3f}" for n in SP) + "; the observed relation has about 0.5 to 0.6")
print("time a body needs to notice its own pull, c/g at g = a0: " +
      ", ".join(f"{n} {1 / (A[n] * H) / GYR:.0f} Gyr" for n in SP))

print("\nB. Read as modified gravity (QUMOND, nu = g/g_N): the Galaxy's tide at Saturn, Q2 in 1/s^2")
xi, wx = np.polynomial.legendre.leggauss(80)
v = np.exp(np.linspace(math.log(1e-4), math.log(3e2), 4001))
wv = np.gradient(np.log(v)) * v
V, XI = np.meshgrid(v, xi, indexing="ij")
UNIT = lambda a0: a0**1.5 / math.sqrt(G * MS)


def tide(nu, eta):
    """Q_zz in units a0^1.5/sqrt(GM) for a Galactic pull eta a0 (Milgrom 2009)"""
    lo, hi = 1e-6, 1e4
    for _ in range(200):
        m = math.sqrt(lo * hi)
        lo, hi = (m, hi) if m * float(nu(np.array(m))) < eta else (lo, m)
    e = math.sqrt(lo * hi)
    s = np.sqrt(np.maximum(e * e + V**4 + 2 * e * V**2 * XI, 1e-24))
    f = (nu(s) - 1) * (e * (3 * XI - 5 * XI**3) + V**2 * (1 - 3 * XI**2))
    return 1.5 * float((f * wx[None, :] * wv[:, None]).sum())


usual = lambda s: 1 / (-np.expm1(-np.sqrt(s)))
r1, r2 = tide(usual, 2.4785), tide(usual, 2.0509)
check("B1 returns the project's two values for the usual relation (ARA3, xr5a)", abs(r1 + .27484) < 2e-4 and abs(r2 + .22697) < 2e-4,
      f"{r1:.5f} (-0.27484), {r2:.5f} (-0.22697)")
pub = -1.5 * UNIT(1.02e-10) * tide(usual, 2.32e-10 / 1.02e-10)
check("B2 returns the published value 3.387e-26 (arXiv:2602.17884, usual relation, a0 = 1.02e-10)", abs(pub / 3.387e-26 - 1) < .01, f"{pub:.3e}")
LAWS = {}
yy = np.exp(np.linspace(-14, 14, 3001))
for n in SP:
    mu = np.array([share(n, A[n] * q) for q in yy])
    LAWS[n] = (np.log(yy * mu), -np.log(mu))
nuf = lambda n: (lambda s: 1 + WEAK * (np.exp(np.interp(np.log(s), *LAWS[n])) - 1))
print("measured: (1.6 +- 1.8)e-27 (arXiv:2602.17884); (3 +- 3)e-27 (Hees et al. 2014). Pull of the Galaxy at the Sun 2.32e-10 m/s^2")
worst = 99.
for foot, h in (("canonical", H), ("alt (information)", H0)):
    for n in SP:
        a0 = A[n] * C * h
        q2 = -1.5 * UNIT(a0) * tide(nuf(n), 2.32e-10 / a0)
        new, old = (q2 - 1.6e-27) / 1.8e-27, (q2 - 3e-27) / 3e-27
        worst = min(worst, new, old) if foot == "canonical" else worst
        print(f"  {foot:18s} {n:7s} a0 {a0:.3e}   Q2 {q2:.2e}   {new:+.1f} sigma (2026 value), {old:+.1f} (2014 value)")
check("B3 READ AS MODIFIED GRAVITY IT FAILS CASSINI by more than 5 sigma: every field, canonical, either value", worst > 5, f"smallest {worst:.1f}")

print("\nC. Read as inertia, body by body: the Sun's own motion")
AU, DAY = 1.495978707e11, 86400.0
GM = np.array([1.32712440018e20, 4.0350323563e14, 4.2828375816e13, 1.267127641e17, 3.79405848418e16])      # Sun, Earth + Moon, Mars, Jupiter, Saturn
ORB = [(1.00000261, .01671123, 100.46457166, 102.93768193), (1.52371034, .0933941, -4.55343205, -23.94362959),
       (5.202887, .04838624, 34.39644051, 14.72847983), (9.53667594, .05386179, 49.95424423, 92.59887831)]  # a, e, mean longitude, perihelion (J2000)
r, u = np.zeros((5, 2)), np.zeros((5, 2))
for k, (a, e, L, p) in enumerate(ORB, 1):
    a, L, p = a * AU, math.radians(L), math.radians(p)
    M = E = (L - p) % (2 * math.pi)
    for _ in range(60):
        E -= (E - e * math.sin(E) - M) / (1 - e * math.cos(E))
    n, q = math.sqrt((GM[0] + GM[k]) / a**3), math.sqrt(1 - e * e)
    c, s_ = math.cos(p), math.sin(p)
    for box, (x1, x2) in ((r, (a * (math.cos(E) - e), a * q * math.sin(E))), (u, (-math.sin(E) * n * a / (1 - e * math.cos(E)), q * math.cos(E) * n * a / (1 - e * math.cos(E))))):
        box[k] = c * x1 - s_ * x2, s_ * x1 + c * x2
r -= (GM[:, None] * r).sum(0) / GM.sum()
u -= (GM[:, None] * u).sum(0) / GM.sum()
T = np.arange(0, 30 * 365.25, 20.0) * DAY


def distances(z0, gm, tail):
    """Earth-Mars and Earth-Saturn distance over 30 years; the Sun gets the extra pull tail/g along its own pull g"""
    def f(_, z):
        p = z[:10].reshape(5, 2)
        d = p[None] - p[:, None]
        a = np.einsum("j,ij,ijk->ik", gm, ((d**2).sum(-1) + np.eye(5))**-1.5 * (1 - np.eye(5)), d)
        a[0] *= 1 + tail / (a[0]**2).sum()
        return np.concatenate([z[10:], a.ravel()])
    y = solve_ivp(f, (0, T[-1]), z0, method="DOP853", rtol=1e-13, atol=np.r_[np.full(10, 1e-4), np.full(10, 1e-12)], t_eval=T).y[:10].T.reshape(-1, 5, 2)
    return np.concatenate([np.linalg.norm(y[:, 2] - y[:, 1], axis=1), np.linalg.norm(y[:, 4] - y[:, 1], axis=1)])


z0 = np.concatenate([r.ravel(), u.ravel()])
base, N = distances(z0, GM, 0), len(T)
err = np.r_[np.full(N, 1.5), np.full(N, 25.0)]                     # ranging budgets in metres: the record's (agentE_solar_reflex.py)
resp = []
for i in range(20):                                                  # response to every starting position and speed
    h = 1e5 if i < 10 else 1e-2
    d = np.zeros(20)
    d[i] = h
    resp.append((distances(z0 + d, GM, 0) - distances(z0 - d, GM, 0)) / (2 * h) * (1e3 if i < 10 else 1e-4))
for i in (0, 3, 4):                                                  # and to the masses of the Sun, Jupiter and Saturn
    d = np.zeros(5)
    d[i] = 1e-6 * GM[i]
    resp.append((distances(z0, GM + d, 0) - distances(z0, GM - d, 0)) / 2e-6 * 1e-7)
R = np.array(resp).T


def left(tail):
    """rms error of the Earth-Mars distance, metres, before and after refitting everything above"""
    y = distances(z0, GM, tail) - base
    e = y - np.einsum("ij,j->i", R, np.linalg.lstsq(R / err[:, None], y / err, rcond=1e-12)[0])
    return tuple(float(np.sqrt(np.mean(x[:N]**2))) for x in (y, e))


ref = left((9.36e-11)**2 / 2)[1]
check("C1 the record's tail a0^2/(2g) leaves what earlier codes found (7.8 to 12.7 m)", 7 < ref < 13, f"{ref:.1f} m")
low = 99.
for foot, h in (("canonical", H), ("alt (information)", H0)):
    for n in SP:
        b4, af = left(WEAK * M2[n] * (C * h)**2)
        low = min(low, af / 1.5) if foot == "canonical" else low
        print(f"  {foot:18s} {n:7s} extra pull on the Sun {WEAK * M2[n] * (C * h)**2 / 2.06e-7:.1e} m/s^2; Earth-Mars distance off by {b4:.0f} m, after refitting {af:.1f} m = {af / 1.5:.1f} times the 1.5 m budget")
check("C2 READ AS INERTIA, WITH NO SCREEN, IT FAILS THE RANGING TO MARS: every field, canonical", low > 5, f"smallest {low:.1f} times over")
print("\nchecks failed: %d%s" % (len(FAILS), " " + str(FAILS) if FAILS else ""))
sys.exit(1 if FAILS else 0)
