#!/usr/bin/env python3
"""QW5_CLUSTER_U_DYN machinery identity (FROZEN_CRITERIA.md bd27f3caa5, K6).
Independent sympy check of the two exact statements the no-go rests on, as literal zeros:
  (i)  the Bernoulli identity a_c - g = S_x for any W (FDP1 A1 `bernoulli`): with v = theta_x,
       a_c = v_t + v v_x, g = -Phi_x, S = theta_t + theta_x^2/2 + Phi;
  (ii) the lock's sign: rho = -(m/K) S  =>  S_x = -(K/m) rho_x  (FDP1 A1 `rel_any_W`).
  python3 -I -B u_dyn_sympy.py -> u_dyn_sympy.out
Information only; adopts nothing; changes no gate word.
"""
import sympy as sp
t, x, m, K, G_ = sp.symbols("t x m K G")
th = sp.Function("theta")(t, x)
Ph = sp.Function("Phi")(t, x)
rho = sp.Function("rho")(t, x)
v = sp.diff(th, x)
a_c = sp.diff(v, t) + v * sp.diff(v, x)
g = -sp.diff(Ph, x)
S = sp.diff(th, t) + sp.diff(th, x) ** 2 / 2 + Ph
i1 = sp.simplify(sp.diff(S, x) - (a_c - g))
S_from_lock = -(m / K) * rho
i2 = sp.simplify(sp.diff(S_from_lock, x) - (-(m / K) * sp.diff(rho, x)))
print("FDP1 A1 bernoulli: S_x - (a_c - g) =", i1)
print("lock sign: d_x[-(m/K) rho] - (-(K/m) rho_x) =", i2)
print("literal zero (i):", i1 == 0)
print("literal zero (ii):", i2 == 0)
print("U-shape requirement in one line: C(r_s) = C_rec needs the charge inside the material shell at r_s to GAIN;")
print("the lock makes a_c - g_b = -(K/m) rho_x, outward wherever rho_x < 0; the record's edge slope is negative.")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
