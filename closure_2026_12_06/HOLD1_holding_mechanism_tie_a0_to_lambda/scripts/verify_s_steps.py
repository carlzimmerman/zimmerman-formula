"""HOLD1 S1 / S2: checks of the coordinating session's steps 1 and 2 (FROZEN_CRITERIA.md section 3, S).

S1: which mass-free dimensionless groups contain a0, and what coefficient each needs.
S2: the radius c^2/a0 at which a law-regime (|g| <= a0) system can move at c, against the horizon.
--mutate plants c -> 1e3 c in S1's coefficient and a0 -> 10 a0 in S2; both CHECK lines must then fail.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import math
import sympy as sp
from hold1_common import Checker, C, G, MPC
from hold1_common import A0, RHO_DE, H0, H_L, OMEGA_L

ck = Checker("verify_s_steps")
PC = 3.0856775814913673e16
LSTAR = 25 * PC
LMU = 3.0856775814913673e22 / 1e9  # 1/mu_K at P9 (mu_K = 1e9 per Mpc)
c_used = C * (1e3 if ck.mutate else 1.0)

# known answers: footing densities and H0 reproduce v*(0) = 668.5 / 807.9 km/s (CJ1)
for fo, target in (("canonical", 668.5), ("alt", 807.9)):
    vs = A0[fo] / (10 * 6.41 * H0) / 1e3
    ck.check(f"KA v*(0) {fo}", abs(vs - target) < 0.5, f"{vs:.2f} km/s vs {target}")
ck.check("KA Omega_Lambda", 0.68 < OMEGA_L < 0.69, f"{OMEGA_L:.4f}; H0 = {H0 * MPC / 1e3:.3f} km/s/Mpc")

# S1: dimension matrix (M, L, T)
names = ["a0", "G", "rho", "H", "Lstar", "Lmu", "c", "Mb"]
dims = {"a0": (0, 1, -2), "G": (-1, 3, -2), "rho": (1, -3, 0), "H": (0, 0, -1), "Lstar": (0, 1, 0),
        "Lmu": (0, 1, 0), "c": (0, 1, -1), "Mb": (1, 0, 0)}
Mtx = sp.Matrix([[dims[n][i] for n in names] for i in range(3)])
ns = Mtx.nullspace()
ck.say(f"S1 dimension matrix rank {Mtx.rank()}, {len(ns)} independent groups over {names}")
# mass-free groups linear in a0 built with exactly one extra length/speed: a0 / (sqrt(G rho) * V) or a0 / (G rho * L)
groups = {
    "a0/(c sqrt(G rho_DE))": A0["canonical"] / (c_used * math.sqrt(G * RHO_DE)),
    "a0/(G rho_DE L*)": A0["canonical"] / (G * RHO_DE * LSTAR),
    "a0/(G rho_DE / mu_K)": A0["canonical"] / (G * RHO_DE * LMU),
    "a0/(c H0)": A0["canonical"] / (c_used * H0),
    "a0/(H0^2 L*)": A0["canonical"] / (H0 ** 2 * LSTAR),
}
for g, v in groups.items():
    ck.say(f"   canonical {g} = {v:.4g}")
# every group above is dimensionless (sympy check)
a0s, Gs, rhos, Hs, Ls, cs = sp.symbols("a0 G rho H L c", positive=True)
Ms, Ls_, Ts = sp.symbols("M Lu T", positive=True)
sub = {a0s: Ls_ / Ts ** 2, Gs: Ls_ ** 3 / (Ms * Ts ** 2), rhos: Ms / Ls_ ** 3, Hs: 1 / Ts, Ls: Ls_, cs: Ls_ / Ts}
for expr in (a0s / (cs * sp.sqrt(Gs * rhos)), a0s / (Gs * rhos * Ls), a0s / (cs * Hs), a0s / (Hs ** 2 * Ls)):
    ck.check(f"S1 dimensionless {expr}", sp.simplify(expr.subs(sub)) == 1)
# no mass-free c-free group exists without a length: a0^a G^b rho^d H^e dimensionless => a = 0
a, b, d, e = sp.symbols("a b d e")
sol = sp.solve([-b + d, a + 3 * b - 3 * d, -2 * a - 2 * b - e], [a, b, d], dict=True)
ck.check("S1 no c-free, length-free, mass-free group contains a0", sol and sp.simplify(sol[0][a]) == 0, str(sol))
o1 = [g for g, v in groups.items() if 1e-2 <= v <= 1e2]
ck.check("S1 CHECK: the only O(1) mass-free group is a0/(c sqrt(G rho)) (or its H0 twin)",
         set(o1) <= {"a0/(c sqrt(G rho_DE))", "a0/(c H0)"} and "a0/(c sqrt(G rho_DE))" in o1, f"O(1): {o1}")

# S2: law regime v^2 = g r <= a0 r; v = c needs r >= c^2/a0
fac = 10.0 if ck.mutate else 1.0
for fo, H in (("canonical vs H_Lambda", H_L), ("canonical vs H0", H0), ("alt vs H0", H0)):
    a0 = A0[fo.split()[0]] * fac
    Z = (C ** 2 / a0) / (C / H)
    vmax = math.sqrt(1 / Z) if Z > 1 else float("nan")
    ck.check(f"S2 CHECK {fo}: c^2/a0 > c/H", Z > 1, f"c^2/a0 = {Z:.4f} c/H; max law-regime v/c inside c/H = {vmax:.4f}")
k = sp.symbols("kappa", positive=True)
Zsym = sp.sqrt(sp.Rational(8, 3) * sp.pi) / k  # c H_rho / a0 with a0 = kappa c sqrt(G rho), H_rho^2 = 8 pi G rho/3
ck.check("S2 symbolic Z(1/2) = sqrt(32 pi/3)", sp.simplify(Zsym.subs(k, sp.Rational(1, 2)) - sp.sqrt(32 * sp.pi / 3)) == 0,
         "S2 holds for every kappa < sqrt(8 pi/3) = 2.894 (the a0 = cH decoy is the edge)")
ck.finish()
