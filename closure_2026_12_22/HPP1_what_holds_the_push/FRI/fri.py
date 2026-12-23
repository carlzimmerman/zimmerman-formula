"""FRI: friction on a light field x with V = m^2 x^2/2 and a0 = s m x/M.
FRI_MUTATE=1 gives friction the wrong sign; it must fail and exit 1."""
import os, sys, math
import numpy as np
trap = getattr(np, "trapezoid", None) or np.trapz
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq

MUT = os.environ.get("FRI_MUTATE") == "1"
FRIC = -3.0 if MUT else 3.0
bad = 0


def chk(name, ok):
    global bad
    bad += (not ok)
    print(("PASS " if ok else "FAIL ") + name)


Om, Ol, Or = 0.315, 0.685, 9.2e-5
G, c, Mpc, Msun = 6.6743e-11, 2.99792458e8, 3.0857e22, 1.98847e30
H0 = 67.4e3 / Mpc


# --- 1. history. H0 = 1, x in M: 3 H^2 = matter + light + p^2/2 + m^2 x^2/2
def run(m, xi):
    def f(N, s):
        x, p = s
        H = math.sqrt(Om * math.exp(-3 * N) + Or * math.exp(-4 * N) + (p * p + m * m * x * x) / 6)
        return [p / H, -FRIC * p - m * m * x / H]
    return solve_ivp(f, (math.log(1e-3), 0), [xi, 0], rtol=1e-9, atol=1e-11, dense_output=True).sol


def today(m, xi):
    x, p = run(m, xi)(0.0)
    return (p * p + (m * x) ** 2) / 6 - Ol


class Hist:
    def __init__(self, m):
        lo = 1e-6 / m
        hi = 0.01 * math.sqrt(6 * Ol) / m
        while today(m, hi) < 0:
            hi *= 1.2
            if hi > 1e3 / m:
                raise RuntimeError("no start value")
        xi = brentq(lambda v: today(m, v), lo, hi, xtol=1e-9)
        self.m, self.S = m, run(m, xi)
        self.x0 = self.S(0.0)[0]
        z = np.linspace(0, 1, 201)
        t = [1 / ((1 + u) * math.sqrt(Om * (1 + u) ** 3 + Ol * self.rho(u))) for u in z]
        w = [self.w(u) for u in z]
        self.wav = trap(np.multiply(w, t), z) / trap(t, z)

    def st(self, z):
        return self.S(-math.log(1 + z))

    def w(self, z):
        x, p = self.st(z)
        K, V = p * p / 2, (self.m * x) ** 2 / 2
        return (K - V) / (K + V)

    def rho(self, z):
        x, p = self.st(z)
        return (p * p + (self.m * x) ** 2) / 6 / Ol

    def a0(self, z):
        return self.st(z)[0] / self.x0


try:
    p5 = Hist(0.5)
    ok = abs(p5.a0(1) - 1) < 0.2
    print(f"a0(z=1)/a0(0) = {p5.a0(1):.4f} at m = 0.5 H0")
except (RuntimeError, ValueError):
    ok = False
chk("friction holds a0 to 20 per cent from z 1 to 0 at m = 0.5 H0", ok)
if not ok:
    print("stopped: nothing below means anything")
    sys.exit(1)

print("m/H0  1+w today  1+w mean z<1   a0(.5)  a0(1)   a0(2)  a0(999)  rho(1)/rho(0)  x/M")
for m in (0.1, 0.2, 0.3, 0.5, 0.7, 0.8, 1.0, 1.2):
    p = Hist(m)
    print(f"{m:4.2f}  {1+p.w(0):.4f}     {1+p.wav:.4f}        {p.a0(.5):.4f}  {p.a0(1):.4f}  {p.a0(2):.4f}  {p.a0(998):.4f}   {p.rho(1):.4f}        {p.x0:.2f}")


def edge(fn):
    return brentq(lambda m: fn(Hist(m)), 0.3, 1.5, xtol=1e-4)


m_a = edge(lambda p: p.a0(1) - 1.2)
m_w = edge(lambda p: p.wav + 0.9)
m_w0 = edge(lambda p: p.w(0) + 0.9)
m_d = edge(lambda p: p.w(0) + 0.803)
print(f"m/H0 where: a0 changes 20 per cent {m_a:.3f}; mean 1+w = 0.1 {m_w:.3f}; 1+w today = 0.1 {m_w0:.3f}; w today = -0.803 {m_d:.3f}")
mh = min(m_a, m_w)
ph = Hist(mh)
print(f"H1 edge m = {mh:.3f} H0: a0 at .5, 1, 2 =", [round(ph.a0(z), 4) for z in (.5, 1, 2)], f"w today {ph.w(0):.3f}, x = {ph.x0:.2f} M, slope {math.log10(ph.a0(1)):+.4f} dex to z 1")
p8 = Hist(0.8)
e = max(abs(p8.a0(z) ** 2 - p8.rho(z) * (1 - p8.w(z)) / (1 - p8.w(0))) for z in (.3, 1, 2, 5))
chk(f"link [a0(z)/a0]^2 = rho(z)(1-w(z)) / [rho(0)(1-w(0))], worst error {e:.1e}", e < 1e-8)
z = math.exp(.3) - 1
H = math.sqrt(Om * (1 + z) ** 3 + Or * (1 + z) ** 4 + Ol * p8.rho(z))
d = (math.log(p8.S(-.3 + 1e-4)[0]) - math.log(p8.S(-.3 - 1e-4)[0])) / 2e-4
r = -.8 / H * math.sqrt((1 + p8.w(z)) / (1 - p8.w(z)))
chk(f"link dln a0/dln a = -(m/H) sqrt[(1+w)/(1-w)]: {d:.5f} {r:.5f}", abs(d - r) < 1e-5)


def fD(z, w0, wa):
    return (1 + z) ** (3 * (1 + w0 + wa)) * math.exp(-3 * wa * z / (1 + z))


pd = Hist(m_d)
print("z .5, 1, 2. published fit (-0.803, -0.72): rho", [round(fD(z, -.803, -.72), 3) for z in (.5, 1, 2)], "w", [round(-.803 - .72 * z / (1 + z), 3) for z in (.5, 1, 2)])
print("            this field, same w today:      rho", [round(pd.rho(z), 3) for z in (.5, 1, 2)], "w", [round(pd.w(z), 3) for z in (.5, 1, 2)], "a0", [round(pd.a0(z), 3) for z in (.5, 1, 2)])
print(f"if a0 followed the critical density: a0(z=1)/a0(0) = {math.sqrt(Om*8+Ol):.3f}")


# --- 2. the law's pull on x. d = shift of a0 over a0: lap d - m^2 d = -(kap^2 m^2/8 pi) h(y)
def hh(y):
    return y + y / (1 + y) - 2 * math.log1p(y) if y > 1e-2 else y ** 3 / 3 - y ** 4 / 2 + 3 * y ** 5 / 5


def en(g, a):
    return g * g - 2 * g * a + 2 * a * a * math.log1p(g / a)


chk("h is minus half the slope of the law's energy in a0", abs((en(3, 1 + 1e-5) - en(3, 1 - 1e-5)) / 2e-5 + 2 * hh(3.0)) < 1e-6)
print("shift of a0 at the centre, m at the H1 edge")
KA = (("canonical", .5, 9.3603e-11), ("alt", .5 / math.sqrt(Ol), 1.1312e-10))   # alt: kappa on rho_DE alone
for lab, kap, a0 in KA:
    for nm, Mb, r1, r2 in (("galaxy 6e10 Msun, to 1 Mpc", 6e10, 1e-3, 1.0), ("cluster 1e14, to 5 Mpc", 1e14, .05, 5.0), ("Sun, no screen, to 1 Mpc", 1, 6.96e8 / Mpc, 1.0)):
        def g(u):
            rr = math.exp(u)
            b = G * Mb * Msun / (rr * Mpc) ** 2
            return hh((b + math.sqrt(b * b + 4 * b * a0)) / 2 / a0) * rr * rr
        I = quad(g, math.log(r1), math.log(r2), limit=400)[0] * Mpc ** 2
        d0 = kap ** 2 * (mh * H0 / c) ** 2 / (8 * math.pi) * I
        chk(f"{lab}, {nm}: {d0:.1e}, below 0.05", d0 < .05)
    print(f"  {lab}, any stiff holder (m r large): shift at .01, 1, 10, 30 a0:", [f"{kap**2*hh(v)/8/math.pi:.2g}" for v in (.01, 1, 10, 30)],
          "; 0.05 reached at", round(brentq(lambda v: kap ** 2 * hh(v) / 8 / math.pi - .05, .1, 100), 1), "a0")

# --- 3. self-tuning vacuum: swing^2 = (16 pi G/3)(1/chi)/p^2, p = dln(1/G)/dln q
rc = 3 * H0 ** 2 * c ** 2 / (8 * math.pi * G)
Epl = c ** 7 / (1.054572e-34 * G ** 2)
print(f"self-tuning vacuum: a swing at the edge needs 1/chi = {mh**2/2:.2f} p^2 critical densities; Planck density over critical {Epl/rc:.1e}")
print(f"  so 1/chi smaller than Planck by {mh**2/2*rc/Epl:.1e} (p = 1), or p = {math.sqrt(2*Epl/rc)/mh:.1e} with 1/chi at Planck")
hb, Mr = 1.054572e-34 / 1.602177e-19, 2.435e27
print(f"m = {mh*H0*hb:.1e} eV")
for lab, kap, a0 in KA:
    L = math.sqrt(Mr * hb * a0 / c)
    print(f"  {lab}: strong scale sqrt(M a0) = {L*1e3:.2f} meV, {hb*c/L*1e3:.2f} mm; own loops shift m^2 by order {kap**2/8/math.pi/16/math.pi**2:.0e}")

# --- 4. kappa = s sqrt(16 pi) canonical; times sqrt(0.685) alt
q, r = math.sqrt(16 * math.pi), math.sqrt(Ol)
print("kappa for the named choices, canonical / alt")
for n, s in (("A", 1), ("B", 1 / math.sqrt(8 * math.pi)), ("C", 1 / math.sqrt(6)), ("D", math.sqrt(2 / 3)), ("E", 1 / math.sqrt(6) / 2 / math.pi)):
    print(f"  {n} s = {s:.4f}: {s*q:.3f} / {s*q*r:.3f}")
for lab, mm in (("m at the edge", mh), ("m = H0", 1.0)):
    v = mm * math.sqrt(8 * math.pi / 3 / Ol)
    print(f"  F a0 = c m, {lab}: {v:.3f} / {v*r:.3f}")
print(f"s needed for 1/2: {.5/q:.4f} / {.5/q/r:.4f}; for the measured kappa {.456/q:.4f} +- {.053/q:.4f} / {.377/q/r:.4f} +- {.044/q/r:.4f}")
print("ALL PASS" if not bad else f"{bad} FAILED")
sys.exit(1 if bad else 0)
