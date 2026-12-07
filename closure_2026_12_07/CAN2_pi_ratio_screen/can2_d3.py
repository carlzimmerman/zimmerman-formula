#!/usr/bin/env python3
"""CAN2 D3 rows (post-result, DEPARTURES.md D3, committed alone before this script): D3a C5 v4 check (scalar speed),
D3b Neon's void UV rate (information), D3c convexity in P of the static integrand (information). No frozen word moves.
kappa = 1/2 FITTED. Adopts nothing.
Run from the repo root: OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/CAN2_pi_ratio_screen/can2_d3.py
"""
import os, sys, json, math
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
OUT, RES = [], {"lane": "CAN2", "rows": "D3"}


def log(s=""):
    print(s, flush=True); OUT.append(str(s))


# CAN1's disp, verbatim (as can2_symbolic 4b)
k, om = sp.symbols("k omega", positive=True)
r0 = sp.Symbol("rho0", real=True)
thv = sp.Symbol("theta", real=True)
ML, MT = sp.symbols("M_L M_T", positive=True)
K, gL, muK = sp.symbols("K gamma_L mu_K", positive=True)
W2 = sp.Symbol("W2"); Mth = sp.Symbol("M_theta", positive=True)
TH = sp.Symbol("Theta", nonnegative=True)
src = open(os.path.join(REPO, "closure_2026_12_07", "CAN1_candidate_covariant_action", "can1_symbolic.py")).read().splitlines()
i0 = next(i for i, l in enumerate(src) if l.startswith("def disp("))
i3 = next(i for i, l in enumerate(src) if l.startswith("w2_0 = "))
exec("\n".join(src[i0:i3]), globals())
w2T = sp.simplify(disp(TH))

# ---------------------------------------------------------------- D3a
log("D3a: C5 v4 check -- large-k limit of omega^2 / k^2 (CAN1's copy of X14's disp)")
cs2 = sp.simplify(sp.limit(w2T / k ** 2, k, sp.oo))
log(f"  general background (M_L, M_T, theta_P, Theta, mu_K): lim omega^2/k^2 = {cs2}")
mink = sp.simplify(cs2.subs(r0, 0))
cs2_M1 = sp.simplify(cs2.subs({ML: 1, MT: 1}))
log(f"  (i) Minkowski rho0 = 0: {mink};  (ii) P0 = 0 (M = 1): {cs2_M1}")
u = sp.Symbol("u", positive=True)
fpp = (30 * u ** 4 + 2 * u ** 12) / (1 + u ** 4) ** 3
us = np.logspace(-3, 3, 60001)
fv = (30 * us ** 4 + 2 * us ** 12) / (1 + us ** 4) ** 3
fmax = float(np.max(fv)); umax = float(us[np.argmax(fv)])
log(f"  (iii) static radial (WKB): Theta = f''(u), sup_u f'' = {fmax:.4f} at u = {umax:.3f} (finite; -> 2 at large u)")
f_cs = sp.lambdify((r0, ML, MT, thv, muK, TH, gL, K), cs2, "numpy")
finite = True; mx = 0.0
for mlv, mtv in ((1, 1), (2, 1.5), (10, 5), (100, 50)):
    for th_ in (0, math.pi / 4, math.pi / 2):
        for m_ in (0.0, 1.0):
            for T_ in (0.0, 1.0, 2.0, fmax):
                v = float(np.real(f_cs(1.0, mlv, mtv, th_, m_, T_, 0.5, 1.0)))
                finite &= np.isfinite(v); mx = max(mx, v)
log(f"  scan rho0 = 1, K = 1, L* = 1 (gamma_L 1/2): all finite {finite}, max omega^2/k^2 = {mx:.4f} (K rho0 L*^2 units)")
word = "NO UNBOUNDED SCALAR SPEED" if (finite and mink == 0) else "UNBOUNDED SCALAR SPEED (C5 v4 DEFECT)"
# numbers
G = 6.67430e-11; PC = 3.0856775814913673e16; MSUN = 1.98892e30; MPC = 1e6 * PC
LST = 25 * PC; MU9 = 1e9 / MPC
rho_c = 0.26 * 8.5e-27; rho_g = 0.01 * MSUN / PC ** 3
for nm, rho_ in (("cosmic Omega_c rho_crit", rho_c), ("galactic 0.01 Msun/pc^3", rho_g)):
    for mlab, m_ in (("mu_K 0", 0.0), ("P9", MU9)):
        for T_ in (2.0, fmax):
            c2 = 4 * math.pi * G * rho_ * LST ** 2 * (T_ / 2) / (1 + (T_ / 2) * LST ** 2 * m_ ** 2)
            log(f"    {nm}, {mlab}, Theta {T_:.3f}: c_s = {math.sqrt(c2):.3e} m/s")
log(f"  -> D3a: {word} (omega^2 grows as k^2, not k^4: Pi enters disp only through the P_L Poisson factor)")
RES["D3a"] = dict(word=word, cs2_general=str(cs2), minkowski=str(mink), cs2_P0=str(cs2_M1), fpp_max=fmax, u_at_max=umax)

# ---------------------------------------------------------------- D3b
log("\nD3b (information): Neon's void UV rate")
lim_b = sp.simplify(sp.limit(w2T.subs({ML: 1, MT: 1, TH: 2, gL: K * sp.Symbol("L", positive=True) ** 2 / 2}) / k ** 2, k, sp.oo))
L = sp.Symbol("L", positive=True)
neon = -K * sp.Abs(r0) / (muK ** 2 + L ** -2)
match = sp.simplify(lim_b.subs(r0, -sp.Symbol("a", positive=True)) - neon.subs(r0, -sp.Symbol("a", positive=True))) == 0
log(f"  4b at M = 1, Theta -> 2, gamma_L = K L*^2/2: omega^2/k^2 -> {lim_b}; Neon: -K|rho0|/(mu_K^2 + L*^-2) -> "
    f"{'MATCHES' if match else 'DIFFERS'}")
RES["D3b"] = dict(limit=str(lim_b), word="MATCHES" if match else "DIFFERS")

# ---------------------------------------------------------------- D3c
log("\nD3c (information): convexity in (D, p) of e = K W(p) + (p^2/2) f(L* D/p), a0 = 1, L* = 1")
D_, p_ = sp.symbols("D p", positive=True)
fexpr = lambda x: x ** 6 / (1 + x ** 4)
e = (-p_ - sp.log(1 - p_)) + p_ ** 2 / 2 * fexpr(D_ / p_)          # K W(p) = a0^2 [-p/a0 - ln(1 - p/a0)]
H = sp.hessian(e, (D_, p_))
fH = sp.lambdify((D_, p_), [H[0, 0], H[0, 1], H[1, 1]], "numpy")
Up = sp.simplify(sp.diff(p_ ** 2 / 2 * fexpr(D_ / p_), p_))
log(f"  U_p = {sp.factor(Up)}  (= -2 u^6 p/(1+u^4)^2)")
uu = 3 ** 0.25
log(f"  U_p / p at u^4 = 3: {-2 * uu ** 6 / (1 + uu ** 4) ** 2:.4f}; K W'(p)/p = 1/(1 - p) >= 1, so h(p) + U_p > 0: "
    f"min over u of 1 - 2u^6/(1+u^4)^2 = {np.min(1 - 2 * us ** 6 / (1 + us ** 4) ** 2):.4f}")
ug = np.logspace(-3, 3, 241); pg = np.concatenate([np.logspace(-4, -0.3, 120), np.linspace(0.51, 0.999, 60)])
UU, PP = np.meshgrid(ug, pg)
a, b, c = fH(UU * PP, PP)
lmin = 0.5 * (a + c) - np.sqrt(0.25 * (a - c) ** 2 + b ** 2)
# separate the U-only Hessian (homogeneous degree 2) to say where non-convexity comes from
eU = p_ ** 2 / 2 * fexpr(D_ / p_); HU = sp.hessian(eU, (D_, p_)); detU = sp.factor(sp.simplify(HU.det()))
log(f"  U alone: det Hessian = {detU} (degree-2 homogeneous U is convex iff det >= 0 and U_DD >= 0)")
neg = lmin < -1e-12
word_c = "CONVEX" if not np.any(neg) else "NON-CONVEX"
if np.any(neg):
    iu = np.where(neg)
    log(f"  total e: min eigenvalue {np.min(lmin):.3e}; negative at {int(np.sum(neg))} of {lmin.size} grid points; u range "
        f"{np.min(UU[iu]):.3g}-{np.max(UU[iu]):.3g}, p/a0 range {np.min(PP[iu]):.3g}-{np.max(PP[iu]):.3g}")
else:
    log(f"  total e: min eigenvalue {np.min(lmin):.3e} over the grid")
log(f"  -> D3c: {word_c}")
RES["D3c"] = dict(word=word_c, min_eig=float(np.min(lmin)), detU=str(detU), n_neg=int(np.sum(neg)))
log("\nScope: CAN2 addresses form B's rules 1-4 only; it claims nothing about rule 6 (or rule 5).")
json.dump(RES, open(os.path.join(HERE, "can2_d3.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, "can2_d3.out"), "w").write("\n".join(OUT) + "\n")
