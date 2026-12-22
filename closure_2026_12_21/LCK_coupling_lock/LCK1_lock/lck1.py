#!/usr/bin/env python3
"""LCK1: lock rates of the SHO33 cases that forget their start, from the actions as SHO33 states them (CANDIDATES.md,
CANDIDATES_R2.md). Nothing of SHO33 is rerun. Criteria ../FROZEN_CRITERIA.md section 1. Information only; kappa = 1/2 FITTED.
Units 8 pi G = c = 1. r = (dark energy)/a^2. Rates are per unit time (H) or per e-fold N = ln(scale factor).
Run: nice -n 15 python3 -B lck1.py            (MUTATE=1: D1 friction 3H replaced by H; the D1 check must fail)
"""
import os, sys
sys.dont_write_bytecode = True
MUT = os.environ.pop("MUTATE", "").strip() == "1"
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT, CHECKS = [], []


def P(*a):
    s = " ".join(str(x) for x in a); OUT.append(s); print(s, flush=True)


def check(name, ok, detail=""):
    CHECKS.append((name, bool(ok))); P(("PASS " if ok else "FAIL ") + name + (": " + detail if detail else ""))


H, M, t, mu, lam, K, n, N, tau, Om, OL = sp.symbols("H M t mu lambda K n N tau Omega_m Omega_L", positive=True)
lmb = sp.symbols("l")
fr = H if MUT else 3 * H

# D1 (and D5 after release): phi'' + 3 H phi' + M^2 (phi - p0) = 0 at constant H. Eigenvalues of the deviation.
ev = sp.solve(lmb ** 2 + fr * lmb + M ** 2, lmb)
P("D1 deviation eigenvalues:", ev)
slow = -sp.Rational(3, 2) * H + sp.sqrt(sp.Rational(9, 4) * H ** 2 - M ** 2)     # the slower root when M < 3H/2
check("D1 eigenvalues are -3H/2 +- sqrt(9H^2/4 - M^2)", any(sp.simplify(e - slow) == 0 for e in ev))
ser = sp.series(-slow, M, 0, 5).removeO()
P("D1 lock rate for M << H:", sp.simplify(ser), "  (leading M^2/(3H))")
check("D1 slow lock rate is M^2/(3H) at leading order", sp.simplify(sp.series(-slow, M, 0, 3).removeO() - M ** 2 / (3 * H)) == 0)
P("D1 for M > 3H/2: both roots have real part -3H/2: the deviation falls as exp(-3Ht/2) = a^(-3/2), whatever M")

# D5: potential U0 - mu^2 phi^2/2 + lam phi^4/4; curvature at the minimum
ph = sp.symbols("phi", positive=True)
U = -mu ** 2 * ph ** 2 / 2 + lam * ph ** 4 / 4
pmin = sp.solve(sp.diff(U, ph), ph)[0]
m2 = sp.simplify(sp.diff(U, ph, 2).subs(ph, pmin))
P("D5 minimum phi^2 =", sp.simplify(pmin ** 2), "; mass^2 there =", m2)
check("D5 mass^2 at the minimum is 2 mu^2 (then as D1 with M = sqrt(2) mu)", sp.simplify(m2 - 2 * mu ** 2) == 0)

# D6: P(Q) = -V0 + K (Q-1)^2, a^3 P_Q = n  ->  Q - 1 = n e^(-3N)/(2K)
Q1 = n * sp.exp(-3 * N) / (2 * K)
check("D6 charge equation solved by Q - 1 = n e^(-3N)/(2K)", sp.simplify(sp.exp(3 * N) * 2 * K * Q1 - n) == 0)
P("D6 law scale a = a1 [1 + nu (Q - 1)]: deviation of r from V0/a1^2 falls as e^(-3N); rate 3 per e-fold, every charge (basin: all n)")

# E6: density^2 = tau^2 a^4 + n^2 e^(-6N)  ->  r = density/a^2 = tau sqrt(1 + n^2 e^(-6N)/(tau^2 a^4))
x = sp.symbols("x", positive=True)  # x = n^2 e^(-6N)/(tau^2 a^4)
rE6 = tau * sp.sqrt(1 + x)
dE6 = sp.series(rE6 - tau, x, 0, 2).removeO()
P("E6 r - tau to first order:", dE6, "with x = n^2 e^(-6N)/(tau^2 a^4): rate 6 per e-fold")
check("E6 r - tau = tau x/2 at first order", sp.simplify(dE6 - tau * x / 2) == 0)

# D3: a = alpha theta = 3 alpha H; r = V0/a^2 with 3 H^2 = V0 + matter
al = sp.symbols("alpha", positive=True)
z = sp.symbols("z", nonnegative=True)
H2 = OL * (1 + (Om / OL) * (1 + z) ** 3)   # in units of H0^2 / ... with V0 = 3 OL
rD3 = 3 * OL / (9 * al ** 2 * H2)
rend = 1 / (3 * al ** 2)
P("D3 r / r_end =", sp.simplify(rD3 / rend), "= 1/(1 + (Om/OL)(1+z)^3): approaches 1 as (1+z)^3, rate 3 per e-fold")
check("D3 r/r_end today equals Omega_L (not yet locked)", sp.simplify((rD3 / rend).subs(z, 0) - 1 / (1 + Om / OL)) == 0)
P("   today: r/r_end =", float((rD3 / rend).subs({z: 0, Om: 0.3153, OL: 0.6847})))

P("")
P(f"{sum(ok for _, ok in CHECKS)} of {len(CHECKS)} checks pass")
tag = "lck1" + ("_MUTATE" if MUT else "")
open(os.path.join(HERE, tag + ".out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if all(ok for _, ok in CHECKS) else 1)
