"""HCM1, checks added AFTER the criteria were frozen (not covered by any frozen word): what a pull does to the sheet, a repair with loose grains, and how slow vacuum matter is.
Run: python3 hcm1_after.py      MUTATE=1 python3 hcm1_after.py   (the grains' own pull halved, shifted mass allowed to move twice as far: must exit 1)"""
import math, os, sys
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
MUT = os.environ.get("MUTATE") == "1"; OWN = 0.5 if MUT else 1.0; FAR = 0.5 if MUT else 1.0
pi = math.pi; bad = []; TOP = 0.5 * (4 / 3) ** 0.25
c, G, hbar = 2.99792458e8, 6.6743e-11, 1.054571817e-34; H0 = 67.4e3 / 3.0856775815e22; Gyr = 3.15576e16
def check(name, ok, info=""):
    if not ok: bad.append(name)
    print(f"  {'pass' if ok else 'FAIL'}  {name}{'   ' + info if info else ''}")

print("A. The sheet under a pull x = g/a0. P1 stiffens it by 1 + x, so sound gains sqrt(1 + x) and the ceiling loses it")
print("  ceiling if sound must stay below light at that pull: " + ", ".join(f"x = {x:g}: {TOP/math.sqrt(1+x):.4f}" for x in (0, 0.155, 1, 10, 100)))
for name, k in (("kappa 1/2", 0.5), ("SPARC, canonical 0.533", 0.533), ("five-set mean, canonical 0.456", 0.456), ("five-set mean, alt 0.377", 0.377)): print(f"  {name}: the rule holds only for x below {(TOP/k)**2 - 1:.3f}")
sun = 229e3 ** 2 / (8.2 * 3.0856775815e19); a_can = 0.5 * c * math.sqrt(G * 0.6847 * 3 * H0**2 / (8 * pi * G)); print(f"  for scale: the Galaxy's pull at the Sun is x = {sun/a_can:.1f}, the Sun's pull at the Earth x = {5.93e-3/a_can:.1e}")
check("at kappa 1/2 the largest pull is 2/sqrt 3 - 1 = 0.1547", abs((TOP / 0.5) ** 2 - 1 - (2 / math.sqrt(3) - 1)) < 1e-12)

print("  counting: n sites per cell raise the ceiling by sqrt n (2 sites: %.4f); motion out of the sheet counted as well: %.4f; motion energy counted as well: %.4f" % (TOP * math.sqrt(2), TOP * math.sqrt(1.5), TOP * math.sqrt(2)))
print(f"  alt, today's Hubble sphere: with the temperature of a changing horizon (Hayward-Kodama, factor 1 - 3/4 x matter share = {1-0.75*(1-0.6847):.3f}) the ceiling is {TOP*math.sqrt(1-0.75*(1-0.6847)):.3f}")
print("B. Is the sheet's heat classical? Fastest wave of a triangular spring sheet: omega = 2.309 c_sound/b")
K = 1.0; ks = np.linspace(-2 * pi, 2 * pi, 401); kx, ky = np.meshgrid(ks, ks); D = np.zeros(kx.shape + (2, 2))
for d in ((1, 0), (0.5, math.sqrt(3) / 2), (-0.5, math.sqrt(3) / 2)): D += (2 * K * (1 - np.cos(kx * d[0] + ky * d[1])))[..., None, None] * np.outer(d, d)
wmax = math.sqrt(np.linalg.eigvalsh(D).max()); cL = math.sqrt(9 / 8); check("2.309 from the full wave spectrum", abs(wmax / cL - 2.3094) < 2e-3, f"{wmax/cL:.4f}")
lP = math.sqrt(hbar * G / c**3); b = math.sqrt(4 * 16 * pi) * lP; RH = c / (H0 * math.sqrt(0.6847))
print(f"  sound at c, step {b/lP:.1f} Planck lengths: its quantum is {2.3094*2*pi*RH/b:.0e} times k T of the cosmic horizon, so that heat law fails there")
print(f"  even the longest wave on the horizon, at sound = c, has a quantum of about 2 pi sqrt(l(l+1)) k T: {2*pi*math.sqrt(2):.1f} for l = 1")
print(f"  only a sheet closer than {b/(2.3094*2*pi)/lP:.2f} Planck lengths to the horizon is hot enough for every wave (local temperature hbar c/(2 pi k distance))")

print("C. Loose grains on the sheet, pressed down by the pull (one height per grain)")
worst = 0
for x in (0.01, 0.3, 1.0, 10.0, 1e3):
    Z = lambda w: quad(lambda z: math.exp(-w * z), 0, 40 / w)[0]
    worst = max(worst, abs((-math.log(Z(1 + x)) + math.log(Z(1.0)) - x) - (math.log1p(x) - x)))
check("free energy per grain beyond first order is -(x - ln(1+x)) k T", worst < 1e-9, f"largest error {worst:.0e}")
def net(B, gN, C):                                         # net pull w on the grains: w = B + gN - C/w, the stable (larger) root
    s = B + gN; q = s * s - 4 * C; return (s + math.sqrt(q)) / 2 if q >= 0 else None
C0 = 1.0; C1 = C0 * OWN                                    # C = 4 pi G n k T, in units of a0^2
check("no balance is possible for a holding pull 1 % under 2 sqrt C", net(1.98, 0.0, C1) is None, "grains lift off")
err = max(abs((net(2.0, gN, C1) - 1.0) ** 2 / net(2.0, gN, C1) / gN - 1) for gN in (1e-4, 1e-2, 1.0, 1e2))
check("at the edge the pull law is form B, with a0 = half the holding pull", err < 1e-6, f"largest relative miss {err:.0e}")
w0 = net(2.02, 0.0, C0); boost = (net(2.02, 1e-7, C0) - w0) / 1e-7; print(f"  held 1 % above the edge instead: at very weak pulls plain Newton again, with G {boost:.1f} times larger")
halves = []
for n in (0.5, 1.0, 2.0, 4.0):                             # other media: raised mass falls as pull^(-n); edge, then the weak-pull scale from the solved balance
    f = lambda w: w + w ** (-n) / n; B = f(1.0); gN = 1e-8; w = brentq(lambda w: f(w) - B - gN, 1.0, 1.1, xtol=1e-15); halves.append(((w - 1) ** 2 / gN) / B)
print("  other media, raised mass falling as pull^(-n): a0 over holding pull " + ", ".join(f"n = {n:g}: {h:.4f}" for n, h in zip((0.5, 1, 2, 4), halves)))
check("this is 2n/(1+n)^2, largest at n = 1 where it is one half", all(abs(h - 2 * n / (1 + n) ** 2) < 1e-3 for n, h in zip((0.5, 1, 2, 4), halves)) and max(halves) == halves[1])
print("  so kappa = 1/2 means that the holding pull is c sqrt(G rho); measured, in that unit: 0.91 +- 0.11 canonical, 0.75 +- 0.09 alt (five-set means doubled)")

mean = {"canonical": (0.456, 0.053, 0.6847), "alt": (0.377, 0.044, 1.0)}
for foot, (m, e, om) in mean.items():                      # heat of the grains at the horizon's own temperature, kappa = 1/2
    H = H0 * math.sqrt(om); a = 0.5 * c * math.sqrt(G * 3 * H * H / (8 * pi * G)); print(f"  {foot:9s} holding pull / c sqrt(G rho) = {2*m:.2f} +- {2*e:.2f};  c H / a0 = {c*H/a:.2f};  k T / a0 in units of hbar/c: {c*H/a/(2*pi):.2f}")
    print(f"            heat beats the grain's own quantum energy (hbar^2 m a0^2/2)^(1/3) only for m c^2 < {(c*H/a)**2/(4*pi**3):.2f} hbar H; the grain is slow only for m c^2 well above {1/(2*pi):.2f} hbar H")
print("  so no mass makes the grains both slow and clearly classical; the miss is of order one, not 1e61")
eps = brentq(lambda e: (1 + e) + math.sqrt((1 + e) ** 2 - 1) - 1.01, 1e-9, 1e-2); print(f"  tuning: for the law to hold down to 0.01 a0 the holding pull must sit within {eps:.0e} of the edge")
xs = math.expm1((1 - (0.5 / TOP) ** 2) * 4 * pi / 0.25); print(f"  if the grains' own heat counts in T s, sound and melting clash at kappa = 1/2 above x = {xs:.0f}, and at the ceiling for any pull")
print("D. How long shifted mass needs. Bound: t >= sqrt(2 a0/((a0 + g) 4 pi G r)), for mass that starts at rest and shifts in flat layers")
rng = np.random.default_rng(3); m = 400000; h = rng.exponential(1.0, m); v = rng.normal(size=m)      # grains in heat on a floor, a0 = kT = mass = 1
def mean_height(x, t):                                     # exact flight with a mirror floor under pull 1 + x
    A = 1 + x; E = v * v / 2 + A * h; vm = np.sqrt(2 * E); P = 2 * vm / A; ph = np.mod((vm - v) / A + t, P); return (vm * ph - A * ph * ph / 2).mean()
rest = h.mean(); ratio = max((rest - mean_height(x, t)) / (x * t * t / 2) for x in (0.3, 1.0, 3.0) for t in (0.1, 0.2, 0.4, 0.8, 1.6, 3.2))
check("400000 simulated grains: mean height never drops by more than g t^2/2", ratio * (1 / FAR) < 1.02, f"largest drop is {ratio:.3f} of it")
for foot, om in (("canonical", 0.6847), ("alt", 1.0)):
    rho = om * 3 * H0**2 / (8 * pi * G); t = lambda x, r=rho: math.sqrt(2 / (1 + x) / (4 * pi * G * r)) / Gyr
    print(f"  {foot:9s} mass as dense as the vacuum ({rho:.2e} kg/m^3): " + ", ".join(f"g = {x:g} a0: {t(x):.1f} Gyr" for x in (0.01, 0.1, 1, 10)))
    need = 1 / (4 * pi * G * (0.1 * Gyr) ** 2); print(f"  {foot:9s} to answer in 0.1 Gyr at g = a0 it must be {need/rho:.0f} times denser ({need*1.4775e19:.4f} solar masses per cubic parsec)")
    a = 0.5 * c * math.sqrt(G * rho); print(f"  {foot:9s} flat layers only: the shift needed at g = a0 is {a/2/(4*pi*G*rho)/3.0856775815e22:.0f} Mpc")
    for M in (1e9, 5e10):                                  # round infall that sticks, full pull of form B from the start, from rest
        GM = G * M * 1.98847e30; g = lambda R: GM / R**2 / 2 + math.sqrt(GM**2 / R**4 / 4 + a * GM / R**2); R1 = math.sqrt(2 * GM / a); R0 = (3 * M * 1.98847e30 / (4 * pi * rho) + R1**3) ** (1 / 3)
        u = np.linspace(0, 1, 200001)[1:]; R = R0 - (R0 - R1) * u * u; gR = GM / R**2 / 2 + np.sqrt(GM**2 / R**4 / 4 + a * GM / R**2)     # u^2 spacing removes the root at the start
        dR = 2 * (R0 - R1) * u / 200000; v2 = 2 * np.cumsum(gR * dR); tf = (dR / np.sqrt(v2)).sum() / Gyr; orb = 2 * pi * math.sqrt(R1 / a) / Gyr
        print(f"            round infall that sticks, {M:.0e} solar masses, g = a0: from {R0/3.0856775815e19:.0f} to {R1/3.0856775815e19:.1f} kpc in {tf:.1f} Gyr; one orbit there takes {orb:.2f} Gyr")
print("exit", 1 if bad else 0, bad); sys.exit(1 if bad else 0)
