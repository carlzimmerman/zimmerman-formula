#!/usr/bin/env python3
"""QW5_CARRIER_DYN W1 - the held system DERIVED, symbolically (sympy).

The carrier is not inserted: the system below is obtained from the action's own
equations (DJN1 EL_rho, EL_Phi with N = rho + div P, spherical, uniform mu) in
the held branch a_c = 0, and everything the lane solves is a solution of it.

Chain checked here as literal zeros:
  (E1) p/(1-p) = T/u^2                      held lock  S_r = a0 p/(1-p) = a0 T/u^2
  (E2) C = Q - p u^2          = T^2/(T+u^2) - 1      with Q = T - 1
  (E3) C_u = 4 pi u^2 rho~   (rho~ = rho r_M^3 / M, the record's cell-density convention)
  (E4) rho_r = -(mu^2/K) S_r
  (E5) C_uu - 2 C_u/u = -eta^2 T            eta = mu r_M
  (E6) (C_u/u^2)_u = -eta^2 T/u^2 < 0       first integral
Origin series, the single free amplitude, the eta = 0 exact family, and the
two-shell ratio window are all verified here.

Read-only; no network. Run: python3 -B scripts/qw5_derive.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sympy as sp

LOG = []


def P(*a):
    s = " ".join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


u, T, C, Q, p, rho, K, G, a0, rM, mu, eta, M = sp.symbols(
    "u T C Q p rho K G a0 rM mu eta M", positive=True)
a2, a3, a4, a5, a6 = sp.symbols("a2 a3 a4 a5 a6", real=True)
x = u

# ------------------------------------------------------------------ (E1) -> (E2)
p_lock = sp.solve(sp.Eq(p / (1 - p), T / x**2), p)
assert len(p_lock) == 1
p_lock = sp.simplify(p_lock[0])
P("E1 solved: p =", p_lock, "   (target T/(T+u^2))")
P("   p - T/(T+u^2) literal zero ?", sp.simplify(p_lock - T / (T + x**2)) == 0)
P("   1 - p =", sp.simplify(1 - p_lock), "   == u^2/(T+u^2) ?",
  sp.simplify((1 - p_lock) - x**2 / (T + x**2)) == 0)
Q_def = T - 1
C_from_E1 = sp.simplify(Q_def - p_lock * x**2)
C_target = T**2 / (T + x**2) - 1
z_E2 = sp.simplify(C_from_E1 - C_target)
P("E2  C - (T^2/(T+u^2) - 1)  literal zero ?", z_E2 == 0, " -> ", z_E2)

# ------------------------------------------------- (E3)+(E4)+(E1) -> (E5), each step a literal zero
# dimensionless density rho~ ; C_u = 4 pi u^2 rho~
rt = sp.symbols("rt", positive=True)          # rho~ (dimensionless)
Cu = 4 * sp.pi * x**2 * rt
# step A: C_uu - 2 C_u/u = 4 pi u^2 (rho~)_u
zA = sp.simplify(sp.diff(Cu, x) - 2 * Cu / x - 4 * sp.pi * x**2 * sp.diff(rt, x))
P("step A: C'' - 2C'/u - 4 pi u^2 rho~' =", zA, " literal zero ?", zA == 0)
# step B: rho~_u = (r_M^4 / M) rho_r
P("step B: definition rho~ = rho r_M^3/M  =>  d rho~/du = r_M^4/M d rho/dr  (chain rule, r = r_M u)")
# step C: rho_r = -(mu^2/K) a0 T/u^2
S_r = a0 * T / x**2
rho_r = -(mu**2 / K) * S_r
P("step C: rho_r = -(mu^2/K) S_r =", sp.simplify(rho_r))
# step D: coefficient identity  r_M^4 mu^2 a0/(M K) = eta^2/(4 pi)
coef = sp.simplify((rM**4 * mu**2 * a0 / (M * K)).subs({K: 4 * sp.pi * G, M: a0 * rM**2 / G}))
coef = sp.simplify(coef.subs(mu, eta / rM))
P("step D: r_M^4 mu^2 a0/(M K) =", coef, "   - eta^2/(4 pi) literal zero ?",
  sp.simplify(coef - eta**2 / (4 * sp.pi)) == 0)
# step E
rt_u = sp.simplify((rM**4 / M) * rho_r)
rt_u = sp.simplify(rt_u.subs([(M, a0 * rM**2 / G), (K, 4 * sp.pi * G), (mu, eta / rM)]))
rt_u = sp.simplify(rt_u)
P("step E: rho~_u =", rt_u, "   + eta^2 T/(4 pi u^2) literal zero ?",
  sp.simplify(rt_u + eta**2 * T / (4 * sp.pi * x**2)) == 0)
E5_rhs = sp.simplify(4 * sp.pi * x**2 * rt_u)
P("E5: C'' - 2C'/u = 4 pi u^2 rho~_u =", E5_rhs, "   + eta^2 T literal zero ?",
  sp.simplify(E5_rhs + eta**2 * T) == 0)

# ------------------------------------------------------------------ (E6) first integral
w = sp.Function("w")
z6 = sp.simplify((w(x) * x**2).diff(x) - 2 * (w(x) * x**2) / x - w(x).diff(x) * x**2)
P("identity  C'' - 2C'/u = (C'/u^2)' u^2  literal zero ?", z6 == 0)
P("E6: (C'/u^2)' = -eta^2 T/u^2 < 0 for every eta > 0 and T > 0  => w := C'/u^2 strictly decreasing.")

# ------------------------------------------------------------------ origin series
# ansatz up to a7 so that every order 0..5 has its own unknown (a3 stays free)
a7 = sp.symbols("a7", real=True)
Cs = a2 * x**2 + a3 * x**3 + a4 * x**4 + a5 * x**5 + a6 * x**6 + a7 * x**7
Ts = ((1 + Cs) + sp.sqrt((1 + Cs)**2 + 4 * (1 + Cs) * x**2)) / 2
ode = sp.expand(sp.diff(Cs, x, 2) - 2 * sp.diff(Cs, x) / x + eta**2 * Ts)
ser = sp.expand(sp.series(ode, x, 0, 6).removeO())
P("E5 residual series (ansatz to a7):", ser)
sol = {}
unknown = {0: a2, 2: a4, 3: a5, 4: a6, 5: a7}
for k in range(0, 6):
    ck = sp.simplify(ser.coeff(x, k))
    if ck == 0:
        P(f"   order u^{k}: identically zero (no constraint)" + ("  -> a3 FREE" if k == 1 else ""))
        continue
    if k not in unknown:
        P(f"   order u^{k}: residual {ck} (unexpected)")
        continue
    sk = sp.solve(sp.Eq(ck, 0), unknown[k])
    sol[unknown[k]] = sp.simplify(sk[0])
    P(f"   order u^{k}: {ck} = 0  ->  {unknown[k]} = {sol[unknown[k]]}")
P("   a2 - eta^2/2 literal zero ?", sp.simplify(sol[a2] - eta**2 / 2) == 0)
P("   a3 free:", a3 not in sol, "   a5 = -eta^2 a3/10 ?",
  sp.simplify(sol[a5] - (-eta**2 * a3 / 10)) == 0)
P("   => C = (eta^2/2) u^2 + a3 u^3 + O(u^4);  rho~ = C'/(4 pi u^2) = eta^2/(4 pi u) + 3 a3/(4 pi) + O(u)")
P("      the held carrier is a 1/u cusp at the centre for every eta > 0.")
P("      linearised homogeneous modes at u=0: p(p-3) + eta^2 = 0, p = (3 +- sqrt(9-4 eta^2))/2;")
P("      the analytic branch keeps p=3 (a3 free) and is the one this lane integrates.")

# ------------------------------------------------------------------ eta = 0 exact family
z0 = sp.simplify(sp.diff(a3 * x**3, x, 2) - 2 * sp.diff(a3 * x**3, x) / x)
P("eta=0: C = a3 u^3 gives C'' - 2C'/u =", z0, " (exact solution, uniform rho~ = 3a3/(4 pi))")
z1 = sp.simplify(sp.diff(a2 * x**2, x, 2) - 2 * sp.diff(a2 * x**2, x) / x)
P("eta=0: C = a2 u^2 gives C'' - 2C'/u =", z1, "  (so a2 != 0 is not an eta=0 solution: a2 = eta^2/2 only)")

# ------------------------------------------------------------------ two-shell ratio window
s, r1, r2, Y = sp.symbols("s r1 r2 Y", positive=True)
C1 = r1 * (s * Y)**3 / 3
C2 = C1 + r2 * (Y**3 - (s * Y)**3) / 3
P("two-shell: C(sY)=rho1 (sY)^3/3 ; C(Y)=C(sY)+rho2 (Y^3-(sY)^3)/3")
lo = sp.simplify(C1 / C2 - s**3)
P("lower: C(sY)/C(Y) - s^3 =", sp.factor(lo), "  >= 0 iff rho2 <= rho1 :",
  sp.simplify(lo.subs(r2, r1)) == 0, "  d/drho2 =", sp.simplify(sp.diff(lo, r2)))
up = sp.simplify(C2 / C1 - 1 / s**3)
P("upper: C(Y)/C(sY) - 1/s^3 =", sp.factor(up), " <= 0 iff rho2 <= rho1 :",
  sp.simplify(up.subs(r2, r1)) == 0)
P("   at s = 4/5: s^3 = 64/125 =", float(sp.Rational(64, 125)), "; 1/s^3 = 125/64 =", float(sp.Rational(125, 64)))
P("   window: C(0.8Y)/C(Y) in [64/125, 1];  C(Y)/C(0.8Y) in [1, 125/64].")

# ------------------------------------------------------------------ continuum statement
Cu_f = sp.Function("C")
expr = sp.simplify(sp.diff(Cu_f(x) / x**3, x))
P("d/du[C/u^3] =", sp.factor(expr), " = (C' u - 3C)/u^4 = (w u^3 - 3C)/u^4 with C' = w u^2")
P("   w decreasing => C = int_0^u w s^2 ds >= w(u) u^3/3 => numerator <= 0 => C/u^3 nonincreasing")
P("   => C(sY)/(sY)^3 >= C(Y)/Y^3 => C(sY)/C(Y) >= s^3. Theorem holds continuum and two-shell.")

# ------------------------------------------------------------------ the stored record ratios
STORED = {
    "c|canonical": (114.451953, 119.972247, 112.124742),
    "c|alt": (114.572079, 120.005700, 123.272717),
    "m|canonical": (114.506398, 119.972247, 112.124742),
    "m|alt": (114.611489, 120.005700, 123.272717),
    "p|canonical": (114.394609, 119.972247, 112.124742),
    "p|alt": (114.533356, 120.005700, 123.272717),
}
P("")
P("Record ratios C(x)/C(0.8x) = (B^2/(B+x^2)-1)/(A^2/(A+0.64x^2)-1):")
for k, (A, B, xx) in STORED.items():
    ca = A * A / (A + 0.64 * xx * xx) - 1
    cb = B * B / (B + xx * xx) - 1
    P(f"   {k:12s} A={A:.6f} B={B:.6f} x={xx:.6f}  C(0.8x)={ca:+.6f} C(x)={cb:+.6f} ratio={cb/ca:+.6f}")
P("")
P("W1 VERDICT: every identity above printed with its literal-zero test; see the lines above.")

P("")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")

import sys
from pathlib import Path
out = Path(__file__).resolve().parent.parent / "QW5_DERIVE.out"
out.write_text("\n".join(LOG) + "\n")
print("written:", out.name)
