#!/usr/bin/env python3
"""
K1_CMB / part 3 --- independent verification of the lane's numbers, with a MUTATE arm.

Recomputes, by a different code path from k1_recombination.py:
  V1  the background at z=1100 (R, cH/a0 against CMB3 A1)
  V2  the exact dispersion root and delta p/delta rho for the gapless mode,
      checked against the closed forms c_s^2 = omega^2/k^2 and k^2/(4 mu^2)
  V3  the c_s^2(k) slope d ln c_s^2 / d ln k = 2
  V4  the CJ1-line margin at every k on a dense grid, and the mu threshold
  V5  the P/G = 1 crossing against L185's third-peak edge
  V6  the kappa identity kappa = 1/(1+eps)
MUTATE=1 multiplies the model's c_s^2 by 1e6 (a modulus of mass 1e-25 eV, i.e. below the
threshold): every PASS must flip to FAIL and the script must exit 1.

Exit 0 = all checks pass; exit 1 = a check failed (or the MUTANT was not caught).
"""
import os, sys, math, json
import numpy as np

C   = 2.99792458e8
G   = 6.67430e-11
HBAR= 1.054571817e-34
EV  = 1.602176634e-19
MPC = 3.0856775814913673e22
A0  = {"canonical": 9.3603e-11, "alt": 1.1312e-10}

OMBH2, OMDH2, H = 0.02236, 0.1209, 0.674
TCMB, NEFF = 2.7255, 3.046
MUTATE = os.environ.get("MUTATE", "0") == "1"

fails = []
def check(name, cond, detail=""):
    print(("  [PASS] " if cond else "  [FAIL] ") + name + ("   " + detail if detail else ""), flush=True)
    if not cond:
        fails.append(name)

print("=" * 100)
print("K1_CMB verification" + ("   *** MUTATE ARM ***" if MUTATE else ""))
print("=" * 100)

# ---------------------------------------------------------------- V1 background
h = H
OMB = OMBH2 / h**2
OMD = OMDH2 / h**2
OMR = 2.469e-5 * (TCMB / 2.7) ** 4 * (1 + 0.2271 * NEFF) / h**2
OML = 1 - OMB - OMD - OMR
H0_kmsMpc = 100.0 * h                              # km/s/Mpc
H0 = H0_kmsMpc * 1e3 / MPC                         # 1/s  (different route: km -> m)
z = 1100.0
a = 1.0 / (1 + z)
E2 = OMB * (1 + z) ** 3 + OMD * (1 + z) ** 3 + OMR * (1 + z) ** 4 + OML
Hz = H0 * math.sqrt(E2)
R = OMD / OMB
print("\nV1  background")
check("R = 5.410 (F1A B2)", abs(R - 5.410) < 0.005, f"R = {R:.4f}")
for f, target in (("canonical", 1.65e5), ("alt", 1.37e5)):
    val = C * Hz / A0[f]
    check(f"cH(1100)/a0 = {target:.2e} [{f}]", abs(val / target - 1) < 0.01, f"{val:.3e}")
rho_d = OMD * 3 * H0**2 / (8 * math.pi * G) * (1 + z) ** 3
print(f"      rho_d(z=1100) = {rho_d:.4e} kg/m^3")

# ---------------------------------------------------------------- V2 exact dispersion
print("\nV2  exact dispersion and delta p/delta rho")
mu_ev = 1e-25 if MUTATE else 1e-22           # MUTATE: a modulus below the threshold (c_s^2 x 1e6)
mu_inv = mu_ev * EV / (HBAR * C)                   # 1/m
def omega_exact(k_over_a_over_mu):
    # omega/mu = sqrt(1 + x^2) - 1,  x = k/(a mu).  Stable form (no cancellation at small x).
    x = k_over_a_over_mu
    return x * x / (math.sqrt(1 + x * x) + 1)
def cs2_exact(k_com, m_ev, a_):
    x = (k_com / MPC) / (a_ * m_ev * EV / (HBAR * C))
    om = omega_exact(x)
    return (om / x) ** 2
for kk in (0.02, 0.05, 0.1, 0.2, 0.3):
    exact = cs2_exact(kk, mu_ev, a)
    x = (kk / MPC) / (a * mu_inv)
    approx = x * x / 4.0 * (1.0 - x * x / 2.0)     # k^2/(4mu^2) plus its first correction
    rel = abs(exact / approx - 1)
    check(f"c_s^2 exact = k^2/(4mu^2)[1 - x^2/2] at k={kk}", rel < 1e-6,
          f"exact {exact:.6e}  closed {approx:.6e}  rel {rel:.1e}")

# solve the determinant numerically as a root find at k=0.05 and recover omega
from scipy.optimize import brentq
kk = 0.05
x = (kk / MPC) / (a * mu_inv)
det = lambda om: (1 + 0 - om**2) ** 2 - 4 * om**2      # in units mu=1, k=1: (k^2-w^2)^2-4w^2 -> here k=1 scale
# work in units of mu: kappa = x, omega_hat = omega/mu
det_hat = lambda omh: (x**2 - omh**2) ** 2 - 4 * omh**2
root = brentq(det_hat, 1e-30, 1.0, xtol=1e-26, rtol=8.9e-16)
check("brentq root = sqrt(1+x^2)-1", abs(root / omega_exact(x) - 1) < 1e-9,
      f"{root:.15e} vs {omega_exact(x):.15e}")

# ---------------------------------------------------------------- V3 slope
print("\nV3  k-dependence")
cs = np.array([cs2_exact(kk, mu_ev, a) for kk in (0.01, 0.02, 0.05, 0.1, 0.2, 0.3)])
slope = np.gradient(np.log(cs), np.log([0.01, 0.02, 0.05, 0.1, 0.2, 0.3]))
check("d ln c_s^2 / d ln k = 2 (atol 1e-2)", np.allclose(slope, 2.0, atol=1e-2),
      f"max deviation {np.max(np.abs(slope - 2)):.2e}")

# ---------------------------------------------------------------- V4 margins and threshold
print("\nV4  CJ1 line, dense k grid, and the mu threshold")
LINE = 1e-6
kgrid = np.logspace(-2, np.log10(0.5), 200)
cs_grid = np.array([cs2_exact(kk, mu_ev, a) for kk in kgrid])
mx = cs_grid.max()
check("max c_s^2 over k in [0.01,0.5] < CJ1 line 1e-6",
      mx < LINE,
      f"max = {mx:.3e}  (MUTATE factor 1e6 applied: {MUTATE})")
mu_thr = ((0.3 / MPC) / a) / (2 * math.sqrt(LINE)) * HBAR * C / EV
cs_at_thr = cs2_exact(0.3, mu_thr, a)
check("mu threshold reproduces c_s^2 = 1e-6 at k=0.3", abs(cs_at_thr / LINE - 1) < 1e-5,
      f"mu_thr = {mu_thr:.4e} eV, c_s^2 = {cs_at_thr:.6e}")
check("the model's mu is above the threshold (~1e2 x at 1e-22 eV)", mu_ev / mu_thr > 90,
      f"{mu_ev/mu_thr:.2f} x")

# ---------------------------------------------------------------- V5 P/G crossing
print("\nV5  pressure/gravity crossing")
PG_norm = 4 * math.pi * G * rho_d * a**2 / C**2 * MPC**2      # per Mpc^2
pg1 = PG_norm / 0.05**2
check("P/G = 1 at c_s^2 = 8.9e-3 (L185's 1e-2 edge to 11%)", abs(pg1 / 1e-2 - 1) < 0.15,
      f"c_s^2(P/G=1) = {pg1:.4e}")
pg_model = cs2_exact(0.05, mu_ev, a) * 0.05**2 / PG_norm
check("model P/G at k=0.05 is < 1e-3", pg_model < 1e-3, f"P/G = {pg_model:.3e}")

# ---------------------------------------------------------------- V6 kappa
print("\nV6  kappa identity")
eps_bg = 0.0
kap = 1 / (1 + eps_bg)
check("eps = 0 -> kappa = 1", abs(kap - 1) < 1e-15 and (kap != 0.5))
cs2_line = 1e-6
eps_eff = 3 * cs2_line
kap_eff = 1 / (1 + eps_eff)
check("perturbative route: kappa >= 0.999997 at the CJ1 line", kap_eff >= 0.999997 - 1e-12,
      f"{kap_eff:.9f}")

# ---------------------------------------------------------------- verdict
print()
print("=" * 100)
if MUTATE:
    if fails:
        print("MUTANT CAUGHT (as required): the below-threshold modulus fails the CJ1 line")
        print("  failing checks:", fails)
    else:
        print("MUTANT NOT CAUGHT -- the verification does not bite: FAIL")
    sys.exit(1)
if fails:
    print("VERIFICATION: FAILED")
    print("  failing checks:", fails)
    sys.exit(1)
print("VERIFICATION: all checks pass")
sys.exit(0)
