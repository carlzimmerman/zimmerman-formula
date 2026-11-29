#!/usr/bin/env python3
"""ATR1 step 0: an independent check of the record's closure of the held-state attractor (no graded number).

Question checked: at fixed total held charge Q, is the law's profile out to r_L (X(r_L / r_M) = Q) the minimum of the
held energy, so that a dissipative held state would come to rest on it?

Reduced (Gauss-slaved) held energy, Newtonian, spherical, point-mass baryons (ACT2's set-up), units G = a0 = M_b = 1
(r in r_M, energies in M_b v_f^2):
    E[Q] = Int r^2 w(Q / r^2) dr  (over the region where P != 0)  -  Int (M_b Q + Q^2 / 2) / r^2 dr,
    w(s) = -s - ln(1 - s)   (ACT2's W(P) = (a0^2 / K) w(s), s = K P / a0 = G Q(<r) / (r^2 a0)).
Two edge readings:
  (T) tail: P = Q / (4 pi r^2) continues beyond the outermost held charge (the GLR1 / STP1 / SKE1 shell harness);
  (S) stiff exterior: P is killed within ACT2's 0.11 pc skin beyond the outermost held charge (the action as written;
      HRE1 E1(b), HRE2 section 2).
Family at fixed Q: the law inside R, the remainder Q - Q_law(R) as a thin held layer at R, nothing held beyond R.
Known answers reproduced: ACT2 E3 (law = pointwise minimum, second variation (1/(1-s)^2 - 1)/r^2 >= 0); HRE2 KA-D
(edge force R_e^2 w(s_X), inward, in reading S); RRG1 row (x_k, demand) as DRQ1 KA2.
The illustration uses Q = the law's demand X(x_k) (canonical / alt, log M_b 9.4 and 10.45, z 0, k 2); these are
illustrations of the algebra, not graded numbers.
  nice -n 19 python3 -I -B atr1_step0_check.py > atr1_step0_check.out
Cold dark energy is a gravitating field component, never a particle. Footings never pooled. Adopts nothing.
kappa = 1/2 FITTED; not theory closed."""
import os, json, math
import numpy as np
import sympy as sp
from scipy.integrate import quad

HERE = os.path.dirname(os.path.abspath(__file__))
RRG = json.load(open(os.path.join(HERE, "..", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]

# ---------------- 1. sympy: pointwise minimum and second variation (ACT2 E3)
s, y, r, Q = sp.symbols("s y r Q", positive=True)
w = -s - sp.log(1 - s)
f = r ** 2 * w.subs(s, Q / r ** 2) - (Q + Q ** 2 / 2) / r ** 2          # point mass: M_b(r) = 1, y = 1 / r^2
d1 = sp.simplify(sp.diff(f, Q).subs(Q, s * r ** 2) - (s / (1 - s) - 1 / r ** 2 - s))
d2 = sp.simplify(sp.diff(f, Q, 2).subs(Q, s * r ** 2) - (1 / (1 - s) ** 2 - 1) / r ** 2)
law = sp.simplify((s / (1 - s) - y - s) * (1 - s) - (s ** 2 + s * y - y))
print("1. sympy (residuals must be 0):")
print(f"   dE/dQ(r) - [w'(s) - (y + s)]                      = {d1}")
print(f"   d2E/dQ(r)^2 - (1/(1-s)^2 - 1)/r^2                 = {d2}   (>= 0 for 0 <= s < 1: ACT2 E3)")
print(f"   (1 - s)[w'(s) - (y + s)] - (s^2 + s y - y)      = {law}   (balance <=> the law)")

# ---------------- 2. numbers on the fixed-charge family
def s_law(x):  # law's held s at x (point mass, y = 1/x^2)
    yy = 1.0 / x ** 2
    return (-yy + math.sqrt(yy * yy + 4 * yy)) / 2
def Q_law(x): return x * x * s_law(x)
def wf(sv): return -sv - math.log1p(-sv)
def f_num(q, x): return x * x * wf(q / (x * x)) - (q + q * q / 2) / (x * x)
def E_inner(R):
    return quad(lambda x: f_num(Q_law(x), x), 1e-9, R, limit=400)[0]
def E_S(R, Qt):  # stiff exterior: no held energy beyond R
    return E_inner(R) - (Qt + Qt * Qt / 2) / R
def E_T(R, Qt):  # field-line tail beyond R
    tail = quad(lambda x: x * x * wf(Qt / (x * x)), R, np.inf, limit=400)[0]
    return E_inner(R) + tail - (Qt + Qt * Qt / 2) / R

print("\n2. fixed-charge family (law inside R, remainder as a thin held layer at R), Q = the law's demand X(x_k):")
for ft in ("canonical", "alt"):
    for lmb in ("9.4", "10.45"):
        row = RRG[f"{ft}|z0.0|k2|{lmb}"]; Qt = row["demand"]; xk = row["x_k"]
        Xk = (math.sqrt(1 + 4 * xk * xk) - 1) / 2
        rL = math.sqrt(Qt * Qt + Qt); Rmin = math.sqrt(Qt)        # X(r_L) = Q; layer solvable iff Q / R^2 < 1
        sL = Qt / rL ** 2; force = rL ** 2 * wf(sL)
        h = 1e-4 * rL
        dS = (E_S(rL, Qt) - E_S(rL - h, Qt)) / h
        dT_lo = (E_T(rL, Qt) - E_T(rL - h, Qt)) / h
        grid = [rL * fr for fr in (1.0, 0.9, 0.75, 0.5, 0.3)] + [1.001 * Rmin]
        ES = [E_S(R, Qt) for R in grid]; ET = [E_T(R, Qt) for R in grid]
        mono_S = all(a > b for a, b in zip(ES, ES[1:]))
        min_T = all(ET[0] < v for v in ET[1:])
        print(f" [{ft}] log M_b {lmb}, z 0, k 2: demand {Qt:.3f} (X(x_k) {Xk:.3f}); x_k {xk:.2f}; r_L {rL:.2f} r_M (= x_k: "
              f"{abs(rL - xk) < 1e-9}); s at r_L {sL:.4f}; solvability floor R_min {Rmin:.2f} r_M")
        print(f"   reading S: dE/dR at r_L {dS:.5f} vs r_L^2 w(s_L) {force:.5f} (HRE2 KA-D edge force, inward); "
              f"E_S(R) - E_S(r_L) at R/r_L 0.9 / 0.75 / 0.5 / 0.3 / floor: "
              + " / ".join(f"{v - ES[0]:+.2f}" for v in ES[1:]) + f" M_b v_f^2; falls monotonically toward the floor: {mono_S}")
        print(f"   reading T: dE/dR just inside r_L {dT_lo:+.2e} (0 at a minimum); E_T(R) - E_T(r_L) at the same R: "
              + " / ".join(f"{v - ET[0]:+.2f}" for v in ET[1:]) + f"; r_L is the family minimum: {min_T}; "
              f"tail energy beyond r_L {E_T(rL, Qt) - E_S(rL, Qt):.2f} M_b v_f^2")
print("\nReading: in the action as written (S) the truncated law is not a critical point of the held energy at fixed"
      "\ncharge (the edge force R_e^2 w(s_X) is inward), and the energy keeps falling as the held region contracts, down"
      "\nto the solvability floor; a dissipative held state descends it (HRE2 collapse). Only the tail reading (T) has its"
      "\nminimum at the law out to r_L, and its exterior is not a static solution of the action (HRE1 E4).")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
