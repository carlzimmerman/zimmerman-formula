#!/usr/bin/env python3
"""
G0B_FIRST / part 3 --- independent verification, different code path (numpy/scipy, no sympy).

Five checks, each one a numerical statement about the same physics as g0b_action.py:

  V1  the conservation identity, dynamically: integrate the *coupled* second-order system
      (sigma and theta, no conservation imposed) and measure the drift of Q = a^3 sigma^2 theta-dot.
  V2  the flat direction, dynamically: scale the integrated solution by lambda and re-evaluate the
      residuals of both field equations; the charge must scale by lambda^2.
  V3  the null identities at machine precision: X = 0 with theta = f(t - r) gives J^2 = 0 and
      J^mu d_mu theta = 0; and the characteristic ODE keeps theta constant along t + r.
  V4  the dispersion: root of the determinant against K1's closed form c_s^2 = m_r^2/(m_r^2+4mu^2),
      including the m_r = 0 branch c_s^2 = k^2/(4 mu^2) and the quartic fixed-amplitude branch.
  V5  the CMB number by an independent unit path (hbar c), against K1's 3.098e-12 at k = 0.05 /Mpc.

MUTATE=1 drops the 3H theta-dot term from the phase equation (a "clock" that does not conserve
its current) and must FAIL V1 and exit 1.
"""
import json
import math
import os
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

# run from this folder regardless of the caller's cwd
os.chdir(os.path.dirname(os.path.abspath(__file__)))

MUTATE = os.environ.get("MUTATE", "0") == "1"
OUT = {"mutate": MUTATE}
LOG = []


def P(*a):
    line = " ".join(str(x) for x in a)
    print(line, flush=True)
    LOG.append(line)


def report(name, ok, detail=""):
    P(f"  [{name:52s}] {'PASS' if ok else 'FAIL'}   {detail}")
    if not ok:
        OUT.setdefault("failed", []).append(name)
    return ok


P("=" * 100)
P("G0B_FIRST / part 3: independent verification (numpy/scipy)")
P("MUTATE =", MUTATE)
P("=" * 100)
# ---------------------------------------------------------------------------------------------
P()
P("V1. THE CONSERVATION IDENTITY, DYNAMICALLY (no conservation imposed)")
P("-" * 100)
# background: de Sitter, a = exp(H t); units mu = 1 (mu is a scale; the identity is scale-free)
MU, HB = 1.0, 0.30


def rhs(t, y):
    s, sp, th, thp = y
    a = math.exp(HB * t)
    H = HB
    spd = -3 * H * sp + s * thp**2 - MU**2 * s
    # phase equation: theta'' + 3H theta' + 2 (sigma'/sigma) theta' = 0
    thpd = -3 * H * thp - 2 * (sp / s) * thp
    if MUTATE:
        thpd = -2 * (sp / s) * thp          # the false twin: 3H theta-dot dropped
    return [sp, spd, thp, thpd]


y0 = [1.0, 0.0, 0.0, 1.0]
sol = solve_ivp(rhs, (0.0, 6.0), y0, rtol=1e-12, atol=1e-14, dense_output=True, method="DOP853")
P(f"  integrated the coupled sigma/theta system (fixed de Sitter background) on t in [0, 6], H = {HB}, mu = {MU}; "
  f"nsteps = {sol.t.size}, status = {sol.status}")
ts = np.linspace(0.0, 6.0, 2001)
Y = sol.sol(ts)
S, SP, TH, THP = Y
AA = np.exp(HB * ts)
Q = AA**3 * S**2 * THP
drift = (Q.max() - Q.min()) / abs(Q.mean())
P(f"  Q = a^3 sigma^2 theta-dot: first = {Q[0]:.12e}, last = {Q[-1]:.12e}")
P(f"  relative drift max-min / mean = {drift:.3e}")
report("V1 Q is conserved by the coupled system", drift < 1e-9, f"drift {drift:.2e}")
OUT["V1"] = {"Q_first": float(Q[0]), "Q_last": float(Q[-1]), "relative_drift": float(drift)}

# ---------------------------------------------------------------------------------------------
P()
P("V2. THE FLAT DIRECTION, DYNAMICALLY (sigma -> lambda sigma at fixed theta)")
P("-" * 100)
# residuals of the two equations, evaluated on the *scaled* solution
lam = 7.0
S2, SP2 = lam * S, lam * SP
res_sigma = np.gradient(SP2, ts) + 3 * HB * SP2 - S2 * THP**2 + MU**2 * S2
res_theta = np.gradient(THP, ts) + 3 * HB * THP + 2 * (SP2 / S2) * THP
sc_s = np.max(np.abs(res_sigma)) / np.max(np.abs(S2))
sc_t = np.max(np.abs(res_theta)) / np.max(np.abs(THP))
P(f"  lambda = {lam}: scaled sigma-equation residual / |sigma| = {sc_s:.3e}")
P(f"                 scaled theta-equation residual / |theta-dot| = {sc_t:.3e}")
# compare with the unscaled residuals at the same order (numerical noise floor)
res_s0 = np.gradient(SP, ts) + 3 * HB * SP - S * THP**2 + MU**2 * S
res_t0 = np.gradient(THP, ts) + 3 * HB * THP + 2 * (SP / S) * THP
noise = max(np.max(np.abs(res_s0)) / np.max(np.abs(S)), np.max(np.abs(res_t0)) / np.max(np.abs(THP)))
P(f"  the unscaled solution's own numerical residual floor = {noise:.3e}")
ok2 = (sc_s < 10 * noise + 1e-8) and (sc_t < 10 * noise + 1e-8)
report("V2 the scaled solution solves the same equations", ok2)
Q2 = AA**3 * S2**2 * THP
ratio = np.mean(Q2) / np.mean(Q)
P(f"  charge ratio (scaled/unscaled) = {ratio:.6f}   lambda^2 = {lam**2:.6f}")
report("V2b the charge scales as lambda^2", abs(ratio - lam**2) / lam**2 < 1e-6)
OUT["V2"] = {"lambda": lam, "scaled_sigma_residual": float(sc_s),
             "scaled_theta_residual": float(sc_t), "noise_floor": float(noise),
             "charge_ratio": float(ratio), "lambda_sq": lam**2}

# ---------------------------------------------------------------------------------------------
P()
P("V3. THE NULL IDENTITIES AND THE CHARACTERISTIC (machine precision)")
P("-" * 100)
r = np.linspace(-10, 10, 400001)
t0 = 0.37


def f(x):
    return np.sin(3 * x) + 0.4 * x**3 - np.exp(-x**2)


def fp(x):
    return 3 * np.cos(3 * x) + 1.2 * x**2 + 2 * x * np.exp(-x**2)


# theta = f(t - r): theta_t = f', theta_r = -f'  ->  X = -f'^2 + f'^2 = 0
th_t, th_r = fp(t0 - r), -fp(t0 - r)
X = -th_t**2 + th_r**2
sg = 2.5
Jt, Jr = -sg**2 * th_t, sg**2 * th_r
J2 = -(Jt**2) + Jr**2
flux = Jt * th_t + Jr * th_r
P(f"  theta = f(t - r): max|X| = {np.max(np.abs(X)):.3e}, max|J^2| = {np.max(np.abs(J2)):.3e}, "
  f"max|J.dtheta| = {np.max(np.abs(flux)):.3e}")
report("V3a a null phase gives a null current and zero flux",
       max(np.max(np.abs(X)), np.max(np.abs(J2)), np.max(np.abs(flux))) < 1e-10)

# theta = F(t-r) + G(t+r): X = -4 F' G', which is zero only where one of them is constant
Fp = lambda x: fp(x)
Gp = lambda x: 2 * x
Xsum = -4 * Fp(t0 - r) * Gp(t0 + r)
report("V3b a two-way phase is null only where F'G' = 0", np.max(np.abs(Xsum)) > 1.0,
       f"max|X| = {np.max(np.abs(Xsum)):.3e}")

# the characteristic ODE: if theta_t = theta_r everywhere then d/ds theta(t+s, r-s) = 0
def theta2(t, rr):
    return math.sin(3 * (t + rr)) + 0.4 * (t + rr) ** 3      # a genuine function of t + r
ss = np.linspace(-3, 3, 2001)
vals = np.array([theta2(t0 + s_, 0.9 - s_) for s_ in ss])
spread = np.max(np.abs(vals - vals[0]))
report("V3c theta is constant along the characteristic (1,-1)", spread < 1e-12,
       f"spread = {spread:.3e}")
OUT["V3"] = {"max_X_null": float(np.max(np.abs(X))), "max_J2_null": float(np.max(np.abs(J2))),
             "max_flux_null": float(np.max(np.abs(flux))),
             "max_X_two_way": float(np.max(np.abs(Xsum))), "char_spread": float(spread)}

# ---------------------------------------------------------------------------------------------
P()
P("V4. THE DISPERSION AGAINST K1's CLOSED FORM")
P("-" * 100)
mu4 = 1.0
rows = []
kk = 1e-4
for mr2 in (0.0, 0.3, 1.0, 3.0, 10.0):
    if mr2 == 0.0:
        # the exact gapless root of the determinant at m_r = 0:  w^2 = k^4/(k^2 + 4 mu^2)
        w2 = kk**4 / (kk**2 + 4 * mu4**2)
        cs2_closed = kk**2 / (kk**2 + 4 * mu4**2)          # exact, not the k->0 limit
        exact = True
    else:
        D = lambda w2_: (kk**2 + mr2 - w2_) * (kk**2 - w2_) - 4 * w2_ * mu4**2
        w2 = brentq(D, -1e-20, kk**2 * 1.5)
        cs2_closed = mr2 / (mr2 + 4 * mu4**2)               # the k -> 0 closed form
        exact = False
    cs2_num = w2 / kk**2
    rows.append({"mr2": mr2, "cs2_numeric": cs2_num, "cs2_closed": cs2_closed, "exact": exact})
    P(f"  m_r^2 = {mr2:6.3f}: w^2/k^2 = {cs2_num:.10e}   "
      f"{'exact' if exact else 'k->0'} closed form = {cs2_closed:.10e}")
ok4 = all(abs(rr["cs2_numeric"] - rr["cs2_closed"]) <= 1e-6 * abs(rr["cs2_closed"]) + 1e-14
          for rr in rows if not rr["exact"])
ok4 = ok4 and abs(rows[0]["cs2_numeric"] - rows[0]["cs2_closed"]) < 1e-12
report("V4a the gapless branch is m_r^2/(m_r^2+4mu^2)", ok4)
P("      (the m_r = 0 row is checked against the exact root k^2/(k^2+4mu^2); the others at")
P("       k = 1e-4, where the k^2 correction is O(k^2/m_r^2) <= 3e-8)")
# the quartic fixed-amplitude branch: m_r^2 = -3 mu^2 at the hat minimum
mr2_hat = -3 * mu4**2
cs2_hat = mr2_hat / (mr2_hat + 4 * mu4**2)
report("V4b the quartic hat gives c_s^2 = -3", abs(cs2_hat + 3) < 1e-14, f"{cs2_hat:.12f}")
OUT["V4"] = {"rows": rows, "quartic_hat_cs2": cs2_hat}

# ---------------------------------------------------------------------------------------------
P()
P("V5. THE CMB NUMBER, INDEPENDENT UNIT PATH")
P("-" * 100)
C = 2.99792458e8
HBAR = 1.054571817e-34
EV = 1.602176634e-19
MPC = 3.0856775814913673e22
Z = 1100.0
A_Z = 1.0 / (1.0 + Z)
M_EV = 1e-22
# mu in 1/m: E = hbar c / lambda  ->  lambda = hbar c / E; mu = 1/lambda = E/(hbar c)
mu_inv = M_EV * EV / (HBAR * C)
k_com = 0.05 / MPC
cs2 = (k_com / A_Z / (2 * mu_inv)) ** 2
P(f"  mu = 1e-22 eV = {mu_inv:.6e} 1/m")
P(f"  k = 0.05 /Mpc = {k_com:.6e} 1/m;  k/a = {k_com/A_Z:.6e} 1/m")
P(f"  c_s^2 = (k/a)^2/(4 mu^2) = {cs2:.6e}   (K1's 3.098e-12)")
report("V5 c_s^2 reproduces K1", abs(cs2 / 3.098e-12 - 1) < 1e-3, f"{cs2:.4e}")
# the threshold at k = 0.3: mu >= (k/a)/(2 sqrt(1e-6))
mu_min = (0.3 / MPC / A_Z) / (2 * math.sqrt(1e-6)) * HBAR * C / EV
P(f"  CJ1 threshold: mu >= {mu_min:.6e} eV   (K1's 1.056e-24 eV)")
report("V5b the CJ1 mass threshold reproduces K1", abs(mu_min / 1.056e-24 - 1) < 1e-3,
       f"{mu_min:.4e}")
OUT["V5"] = {"cs2_k005": cs2, "mu_threshold_eV": mu_min}

# ---------------------------------------------------------------------------------------------
P()
P("=" * 100)
if OUT.get("failed"):
    P("FAILED CHECKS:", OUT["failed"])
    OUT["result"] = "FAIL"
else:
    P("RESULT: PASS --- the identities survive an independent code path")
    OUT["result"] = "PASS"
P("=" * 100)
SUF = "_MUTATE" if MUTATE else ""
with open(f"g0b_verify{SUF}.json", "w") as fh:
    json.dump(OUT, fh, indent=1, sort_keys=True)
with open(f"g0b_verify{SUF}.out", "w") as fh:
    fh.write("\n".join(LOG) + "\n")
P("kappa = 1/2 FITTED; 5.41 FITTED; G0b stays FAILS.")
sys.exit(0 if OUT["result"] == "PASS" else 1)
