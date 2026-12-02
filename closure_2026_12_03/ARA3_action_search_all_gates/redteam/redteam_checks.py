#!/usr/bin/env python3
"""ARA3 red team: SI arithmetic behind LOCK_ESCAPES.md and REFEREE_ARA2.md (a reading, not a gate).

The Gaia DR4 wide-binary fit carried NO registered label when this was written; it is not used here.
kappa = 1/2 FITTED. Footings never pooled. Adopts nothing. Every number is plain arithmetic in SI from the record's
inputs (a0 footings, GM_sun, the Park 2026 ceiling, ARA2's |Q2|) or from textbook formulae; nothing is fitted.

Parts
  P1  the kernel: sign of 1 - d(x mu)/dx for Arm A's mu (the khronon's longitudinal time-kinetic coefficient in
      Flanagan 2023's slow-motion form, as the record's own theory_2026/routeB_khronon script reads it)
  P2  scales: r_M of the Sun and of 0.5-2.5 Msun pairs; s / r_M over 2-30 kAU
  P3  ARA2's Q2 as an anomalous acceleration at Earth, Mars, Saturn, against BOUNDS.md and against g_N at 1 AU
  P4  the Lambda step (0.742 Lambda inside accelerated regions) at 1 AU, as a fraction of g_N
  P5  khronon capture radius r_cap = 2 G M / V^2 and the hold speed sqrt(2 G M / r_M)
  P6  Flanagan's estimate pi-dot ~ V^2 against the potential at r_M
  P7  an unmodelled distant planet's tidal amplitude 3 G M / d^3 against ARA2's Q2
  P8  the Galactic field across the DR4 volume (vertical field at |z| <= 200 pc)
  P9  isotropic-response construction: the phantom of nu(sqrt(g_i^2 + g_e^2)) g_N has no l = 2 part (numerical)
Twin: --twin flips the sign test in P1 (must report the opposite verdict) -> exit 1.
"""
import math
import sys

import numpy as np

TWIN = "--twin" in sys.argv
c = 299792458.0
G = 6.67430e-11
GM = 1.32712440018e20
MSUN = GM / G
AU = 1.495978707e11
PC = 3.0856775814913673e22 / 1e6
MEARTH = 5.9722e24
H0 = 67.4e3 / (PC * 1e6)
RHO_CRIT = 3 * H0 ** 2 / (8 * math.pi * G)
RHO_DE = 0.6847 * RHO_CRIT
LAMBDA = 8 * math.pi * G * RHO_DE / c ** 2
A0 = {"canonical": 0.5 * c * math.sqrt(G * RHO_DE), "alt": 0.5 * c * math.sqrt(G * RHO_CRIT)}
PARK = 5.2e-27
Q2_ARA2 = {"canonical": 3.189e-26, "alt": 3.585e-26}   # q2_aqual_new.out, primary field 1.778e-10
ok = True


def nu(y):
    return 1.0 / (-math.expm1(-math.sqrt(y)))


def fprime(y):
    """d(y nu)/dy for nu = 1/(1 - e^-sqrt y)."""
    s = math.sqrt(y)
    e = math.exp(-s)
    return ((1 - e) - 0.5 * s * e) / (1 - e) ** 2


print("ARA3 red team checks -- the DR4 wide-binary fit carried no registered label; not used.")
for k, v in A0.items():
    print(f"  a0 {k:9s} = {v:.5e} m/s^2")

# ---------------------------------------------------------------- P1
print("\nP1  khronon longitudinal time-kinetic coefficient ~ 1 - d(x mu)/dx = 1 - 1/(d(y nu)/dy)")
ys = np.logspace(-4, 4, 200001)
h = np.array([1 - 1 / fprime(y) for y in ys])
if TWIN:
    h = -h
neg = ys[h < 0]
ystar = neg.min() if neg.size else float("nan")
imin = int(np.argmin(h))
xstar = ystar * nu(ystar)
print(f"  negative for y = g_N/a0 > {ystar:.3f}  (x = g/a0 > {xstar:.3f}); most negative {h[imin]:.4f} at y = {ys[imin]:.2f}"
      f" (x = {ys[imin]*nu(ys[imin]):.2f})")
for f, a0 in A0.items():
    rM = math.sqrt(GM / a0)
    print(f"  {f:9s}: isolated Sun, coefficient < 0 inside r = r_M / sqrt(y*) = {rM/math.sqrt(ystar)/AU:.0f} AU")
# exponential mu for calibration against the record's routeB script: 1 - d(x mu)/dx = e^-x (1 - x), flips at x = 1
xe = 1.0
print(f"  calibration: mu_exp gives 1 - d(x mu)/dx = e^-x (1 - x) -> flips at x = {xe:.1f} (the record's routeB 'RADIAL GHOST')")
p1 = (not TWIN) and 2.0 < ystar < 3.0
ok &= p1
print(f"  [{'PASS' if p1 else 'FAIL'}] P1 sign flip located between y = 2 and 3 for Arm A's kernel")

# ---------------------------------------------------------------- P2
print("\nP2  scales")
for f, a0 in A0.items():
    for m in (1.0, 0.5, 1.5, 2.5):
        rM = math.sqrt(G * m * MSUN / a0)
        print(f"  {f:9s} M = {m:3.1f} Msun: r_M = {rM/AU:7.0f} AU;  2 kAU = {2000*AU/rM:.2f} r_M,  30 kAU = {30000*AU/rM:.2f} r_M")

# ---------------------------------------------------------------- P3
print("\nP3  ARA2's Q2 as an anomalous acceleration (max radial component (2/3) Q2 r; full magnitude up to Q2 r)")
bounds = {"Mars": (1.5237, 1.4e-15), "Saturn": (9.5826, 7.0e-15)}
for f, q2 in Q2_ARA2.items():
    for p, (r_au, b) in bounds.items():
        r = r_au * AU
        a_r = 2 / 3 * q2 * r
        print(f"  {f:9s} {p:6s}: (2/3) Q2 r = {a_r:.2e} m/s^2 = {a_r/b:.1f} x the BOUNDS.md constant-radial bound {b:.1e}")
    r = AU
    print(f"  {f:9s} Earth : Q2 r / g_N(1 AU) = {q2*r/(GM/r**2):.1e}  (ARA2 page one: 'GR to one part in 10^3457')")

# ---------------------------------------------------------------- P4
lam_in = LAMBDA * (1 - 12.987879 / (16 * math.pi))
step = (LAMBDA - lam_in) * c ** 2 * AU / 3
print(f"\nP4  Lambda step at 1 AU: {step:.2e} m/s^2 = {step/(GM/AU**2):.1e} of g_N")

# ---------------------------------------------------------------- P5
print("\nP5  capture radius r_cap = 2 G M / V^2 (record H5) and hold speed V_hold = sqrt(2 G M / r_M)")
for V in (0.3, 1.0, 18.0, 30.0, 250.0, 370.0):
    rc = 2 * GM / (V * 1e3) ** 2
    print(f"  V = {V:6.1f} km/s: r_cap(Sun) = {rc/AU:10.3g} AU")
for f, a0 in A0.items():
    for m in (1.0, 1.5):
        rM = math.sqrt(G * m * MSUN / a0)
        print(f"  {f:9s} M = {m} Msun: V_hold = {math.sqrt(2*G*m*MSUN/rM)/1e3:.2f} km/s")

# ---------------------------------------------------------------- P6
print("\nP6  Flanagan's scaling pi-dot ~ V^2 against Phi(r_M) = G M / r_M")
for f, a0 in A0.items():
    rM = math.sqrt(GM / a0)
    phi = GM / rM
    for V in (0.3, 18.0, 250.0):
        print(f"  {f:9s} V = {V:5.1f} km/s: V^2 / Phi(r_M) = {(V*1e3)**2/phi:.2e}")
    s = 10000 * AU
    v_orb = math.sqrt(G * 1.5 * MSUN / s)
    print(f"  {f:9s} binary 1.5 Msun at 10 kAU: v_orb = {v_orb/1e3:.3f} km/s, v_orb^2 / (G M / s) = 1 (order-unity correction)")

# ---------------------------------------------------------------- P7
print("\nP7  distant unmodelled planet: tidal amplitude 3 G M / d^3")
for m_e in (5.0, 10.0):
    for d_au in (400.0, 500.0, 700.0):
        t = 3 * G * m_e * MEARTH / (d_au * AU) ** 3
        print(f"  M = {m_e:4.1f} M_earth, d = {d_au:5.0f} AU: {t:.2e} s^-2 = {t/Q2_ARA2['canonical']:.2f} of ARA2's canonical Q2"
              f" ({t/PARK:.2f} x Park)")
need = Q2_ARA2["canonical"] / (3 * G) * (500 * AU) ** 3 / MEARTH
print(f"  to cancel the canonical Q2 at d = 500 AU (if the sign were opposite and the alignment exact): {need:.1f} M_earth")

# ---------------------------------------------------------------- P8
rho0 = 0.1 * MSUN / PC ** 3
for z in (100.0, 200.0):
    kz = 4 * math.pi * G * rho0 * z * PC
    tot = math.hypot(1.778e-10, kz)
    print(f"\nP8  |z| = {z:.0f} pc: vertical field ~ {kz:.2e} m/s^2; |g_e| = {tot:.4e} ({(tot/1.778e-10-1)*100:.1f} %),"
          f" tilt {math.degrees(math.atan2(kz, 1.778e-10)):.0f} deg") if z == 100.0 else \
        print(f"P8  |z| = {z:.0f} pc: vertical field ~ {kz:.2e} m/s^2; |g_e| = {tot:.4e} ({(tot/1.778e-10-1)*100:.1f} %),"
              f" tilt {math.degrees(math.atan2(kz, 1.778e-10)):.0f} deg")

# ---------------------------------------------------------------- P9
print("\nP9  isotropic-response construction: rho_ph ~ div[(nu(sqrt(g_i^2+g_e^2)/a0) - 1) g_N], l = 2 moment at r = 0.3..3 r_M")
a0 = A0["canonical"]
rM = math.sqrt(GM / a0)
ge_N = 1.778e-10 / nu(1.29)       # Newtonian external field consistent with x_e = 1.8995 (Amendment 10's y_extN ~ 1.29)
ez = np.array([0.0, 0.0, 1.0])


def nu_field(gvec_int, mode):
    gi = np.linalg.norm(gvec_int)
    if mode == "quadrature":
        arg = math.sqrt(gi ** 2 + ge_N ** 2)
    else:                              # QUMOND: magnitude of the vector sum
        arg = np.linalg.norm(gvec_int + ge_N * ez)
    return nu(arg / a0)


def rho_ph(x, mode, hstep):
    """Divergence of (nu - 1) g_N by central differences (units: s^-2)."""
    def F(p):
        r = np.linalg.norm(p)
        gi = -GM * p / r ** 3
        return (nu_field(gi, mode) - 1) * (gi + ge_N * ez)
    d = 0.0
    for i in range(3):
        e = np.zeros(3)
        e[i] = hstep
        d += (F(x + e)[i] - F(x - e)[i]) / (2 * hstep)
    return d


q = {}
for mode in ("quadrature", "qumond"):
    tot = 0.0
    nth = 64
    th = (np.arange(nth) + 0.5) * math.pi / nth
    for r in rM * np.array([0.3, 0.6, 1.0, 1.5, 2.0, 3.0]):
        hstep = 1e-4 * r
        vals = np.array([rho_ph(np.array([r * math.sin(t), 0.0, r * math.cos(t)]), mode, hstep) for t in th])
        p2 = 0.5 * (3 * np.cos(th) ** 2 - 1)
        m2 = np.sum(vals * p2 * np.sin(th)) * math.pi / nth
        m0 = np.sum(vals * np.sin(th)) * math.pi / nth
        tot = max(tot, abs(m2 / m0) if m0 != 0 else 0.0)
    q[mode] = tot
    print(f"  {mode:10s}: max over shells |l=2 moment / l=0 moment| = {tot:.2e}")
p9 = q["quadrature"] < 1e-3 * q["qumond"]
ok &= p9
print(f"  [{'PASS' if p9 else 'FAIL'}] P9 the quadrature form has no l = 2 phantom (QUMOND control has one)")

print("\nRESULT:", "all checks PASS" if ok else "a check FAILS")
sys.exit(0 if ok else 1)
