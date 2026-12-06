"""TKB1 B3: screen stiffness / induced coefficients. d-dim one-loop measures, convergent 2-D integrals I_n, the
proper-time induced tension and R-term in 2-D and 4-D, Gauss-Bonnet on a closed screen, and the 2-D/4-D ratio rule.
FROZEN_CRITERIA.md section 3, B3.

Run: python3 verify_b3_induced.py   (--mutate plants an error and must exit non-zero)
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import math
import sympy as sp
from tkb1_common import pi, MUTATE, check, finish, pi_weight, known_answers

known_answers()
k, m, s, delta, d, a, theta, phi = sp.symbols("k m s delta d a theta phi", positive=True)

print("\nB3.1 one-loop measure: int d^dk/(2 pi)^d f(k^2) = [1/((4 pi)^(d/2) Gamma(d/2))] int dk^2 (k^2)^(d/2-1) f")
meas = {}
for dd in range(1, 7):
    pref = sp.simplify(1 / ((4 * pi) ** sp.Rational(dd, 2) * sp.gamma(sp.Rational(dd, 2))))
    meas[dd] = pref
    print(f"  d={dd}: {str(pref):22s} weight {pi_weight(pref)[0]}")
check("d=2 measure 1/(4 pi), d=4 measure 1/(16 pi^2)", meas[2] == 1 / (4 * pi) and meas[4] == 1 / (16 * pi**2))
check("weights -1,-1,-2,-2,-3,-3 (= -ceil(d/2))", [pi_weight(meas[dd])[0] for dd in range(1, 7)] == [-1, -1, -2, -2, -3, -3])
ratio = sp.simplify(meas[2] / meas[4])
check("2-D / 4-D measure ratio = 4 pi (weight +1)", ratio == 4 * pi, str(ratio))

print("\nB3.2 convergent 2-D integrals I_n = int d^2k/(2 pi)^2 (k^2+m^2)^(-n)")
In = {}
for n in range(2, 10):
    expo = n if not (MUTATE and n == 3) else n + 1   # mutation: wrong power in I_3
    val = sp.integrate(2 * pi * k / (2 * pi) ** 2 * (k**2 + m**2) ** (-expo), (k, 0, sp.oo))
    In[n] = sp.simplify(val * m ** (2 * n - 2))
    print(f"  n={n}: I_n m^(2n-2) = {In[n]}")
check("I_n = 1/(4 pi (n-1) m^(2n-2)) for n = 2..9", all(sp.simplify(In[n] - 1 / (4 * pi * (n - 1))) == 0 for n in In))
check("coefficient 1/8 of 1/(4 pi) is the ninth diagram (n = 9): an index, not an equation", In[9] == 1 / (32 * pi))

print("\nB3.3 proper-time induced terms, scalar xi = 0, heat-kernel a1 = R/6: Gamma = -(1/2) int_delta ds/s (4 pi s)^(-d/2) e^(-m^2 s)(1 + s R/6)")
import mpmath as mp
# closed forms (x = m^2 delta): int_delta e^(-m^2 s) s^-1 ds = E1(x) = -EulerGamma - ln x + O(x)
#                               int_delta e^(-m^2 s) s^-2 ds = 1/delta + m^2 (ln x + EulerGamma - 1) + O(x)
xv = mp.mpf("1e-6")
E1 = mp.expint(1, xv)
E2d = mp.quad(lambda u: mp.e ** (-u) / u**2, [xv, 1, mp.inf])   # m = 1, delta = xv
print(f"  E1(1e-6) = {mp.nstr(E1, 12)} vs -gamma - ln x = {mp.nstr(-mp.euler - mp.log(xv), 12)}")
print(f"  int s^-2 e^-s from 1e-6 = {mp.nstr(E2d, 14)} vs 1/x + ln x + gamma - 1 = {mp.nstr(1/xv + mp.log(xv) + mp.euler - 1, 14)}")
check("2-D R-term coefficient (1/(48 pi)) E1(m^2 delta) = (1/(48 pi))(ln(1/(m^2 delta)) - EulerGamma): logarithmic",
      abs(E1 - (-mp.euler - mp.log(xv))) < 1e-5)
check("2-D tension (1/(8 pi))[1/delta + m^2(ln(m^2 delta) + EulerGamma - 1)]; 4-D R-term has the same integral over 192 pi^2",
      abs(E2d - (1 / xv + mp.log(xv) + mp.euler - 1)) < 1e-4)
print("  MS-bar 2-D tension x 8 pi = m^2 (ln(m^2/mu^2) - 1); proper time gives the constant EulerGamma - 1 instead:"
      " the number beside the 1/(4 pi) depends on the regulator")
print("  4-D R-term x 192 pi^2 = 1/delta + ...: Sakharov's quadratic cutoff (a dimensionful free number)")

print("\nB3.4 Gauss-Bonnet on a closed screen: int sqrt(g) R over a round sphere of radius a")
Rsc = 2 / a**2
gb = sp.integrate(sp.integrate(Rsc * a**2 * sp.sin(theta), (theta, 0, pi)), (phi, 0, 2 * pi))
check("int sqrt(g) R = 8 pi = 4 pi chi (chi = 2)", sp.simplify(gb - 8 * pi) == 0, str(gb))
ind = sp.simplify(1 / (48 * pi) * gb)
check("2-D induced R-term on a closed screen: (1/(48 pi)) 4 pi chi = chi/12, weight 0 (the 1/(4 pi) cancels)", pi_weight(ind)[0] == 0, str(ind))

print("\nB3.5 ratio rule: 2-D induced tension at m^2 = a0^2/c^4 over 4-D induced vacuum at m^2 = Lambda, times 1/Lambda")
# leading finite (log) pieces: tau2 = hbar c m_a^2 l2/(8 pi), rho4 = hbar c m_L^4 l4/(64 pi^2)  (MS-bar-type log terms)
l2, l4, hb, c = sp.symbols("l2 l4 hbar c", positive=True)
Xs = sp.Symbol("X", positive=True)
tau2 = hb * c * Xs * l2 / (8 * pi)          # Lambda = 1 units: m_a^2 = X
rho4 = hb * c * 1 * l4 / (64 * pi**2)
Xsol = sp.solve(sp.Eq(tau2, rho4), Xs)[0]
print("  rule tau2 = rho4 x (1/sqrt(Lambda))^0 -> X =", Xsol, "; weight", pi_weight(Xsol.subs({l2: 1, l4: 1}))[0])
check("ratio rule: hbar cancels, X = l4/(8 pi l2): weight -1 times a ratio of regulator logs", sp.simplify(Xsol - l4 / (8 * pi * l2)) == 0 and not Xsol.has(hb))
check("1/2 needs l4/l2 = 1/4 exactly: a cutoff choice", sp.simplify(sp.sqrt(8 * pi * Xsol).subs(l4, l2 / 4) - sp.Rational(1, 2)) == 0)
finish()
