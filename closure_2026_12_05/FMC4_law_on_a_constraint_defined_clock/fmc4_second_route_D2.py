#!/usr/bin/env python3
"""FMC4 DEPARTURES D2 diagnostic (information only): the linear C1 clock in a pure matter era, H terms off / on.
Same equations as fmc4_numbers.py clock_linear (H0 = c = 1 units). Usage: fmc4_second_route_D2.py OUT.json"""
import json, sys, math
from scipy.integrate import solve_ivp, quad
h = 0.674; c = 2.99792458e8; Mpc = 3.0856775814913673e22; H0 = 100 * h * 1e3 / Mpc
eps = 0.067 / 1.067
def kH(k): return k * (c / H0 / Mpc) / h
def run(k, hterms, a_i=1e-4):
    kk = kH(k)
    Hz = lambda a: a**-1.5
    Hd = lambda a: 1.5 * a**-3
    def parts(a, y):
        Krho = 1.5 * (1 - eps) / a**3
        PhiN = -Krho * y[0] * a * a / kk**2
        return PhiN, PhiN + y[3] / (a * kk**2)
    def rhs(lna, y):
        a = math.exp(lna); Hh = Hz(a); PhiN, Phi = parts(a, y)
        dlnH = -1.5
        KM = eps * Hd(a)
        ht = a * a * (3 * Hh * Phi - 3 * Hd(a) * y[2]) if hterms else 0.0
        return [y[1], -(2 + dlnH) * y[1] - (kk / a)**2 * Phi / Hh**2, PhiN / Hh, a * KM * (kk**2 * y[2] - ht) / Hh]
    t_i = quad(lambda aa: 1 / (aa * Hz(aa)), 0, a_i)[0]
    PhiN = -1.5 * (1 - eps) / a_i**3 * a_i * a_i * a_i / kk**2
    sol = solve_ivp(rhs, [math.log(a_i), 0.0], [a_i, a_i, PhiN * t_i, 0.0], rtol=1e-11, atol=1e-30, method='DOP853')
    y = sol.y[:, -1]; PhiN, Phi = parts(1.0, y)
    r = (Phi - PhiN) / PhiN
    return r, abs(r / eps - 1)
out = {}
r, d = run(0.1, False)
out['H_terms_off_k0.1'] = dict(A_over_gN=r, rel_diff=d, line=1e-3, passes=d <= 1e-3)
print(f"H terms off, k 0.1: A/g_N {r:.7f} vs eps {eps:.7f}: rel diff {d:.2e} ({'PASS' if d <= 1e-3 else 'FAIL'})")
for k in [0.1, 1.0, 10.0]:
    r, d = run(k, True)
    out[f'H_terms_on_k{k}'] = dict(A_over_gN=r, rel_diff=d, aH_over_k_sq_today=(1 / kH(k))**2)
    print(f"H terms on, k {k}: A/g_N {r:.7f}: rel diff {d:.2e}; (aH/k)^2 today {(1/kH(k))**2:.2e}")
json.dump(out, open(sys.argv[1], 'w'), indent=1, default=str)
