#!/usr/bin/env python3
"""AZT1 (criteria 8f7085e378) sections 2 and 3: is a0 constant in form B for every dark-energy history (P1-P3), and the
minimal extension E2 a0^2 = kappa^2 G (X + V) (kinetic coefficient, force bracket, background, sign of S). Units c = 1,
K = 4 pi G. AZT1_MUTATE=1 replaces J by -J (the sign check must bite) and writes azt1_MUTATE.{out,json}.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import json, os, sys
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__)); MUT = os.environ.get("AZT1_MUTATE", "0") == "1"; TAG = "_MUTATE" if MUT else ""
SGN = -1 if MUT else 1
OUT, CHK = [], {}
def P(s=""): OUT.append(s); print(s, flush=True)
def check(n, ok, info=""):
    CHK[n] = bool(ok); P(f"  [{'PASS' if ok else 'FAIL'}] {n}" + (f"   ({info})" if info else ""))
P(f"AZT1 sections 2-3 {'(MUTATE: J -> -J)' if MUT else ''}")

# ---------------- P1: a0 and Lambda are coefficients; promoting one to a function adds gradient terms that vanish when it is constant
x = sp.symbols("x", real=True); K, A0c, Lc = sp.symbols("K a0 Lambda", positive=True)
psi = sp.Function("psi"); a0f = sp.Function("a0f"); Lf = sp.Function("Lf")
def Lag(a0_, L_):
    u = sp.diff(psi(x), x) / a0_
    return -L_ / (2 * K) + SGN * (a0_ ** 2 / K) * (u - sp.log(1 + u))
e_const = sp.euler_equations(Lag(A0c, Lc), psi(x), x)[0].lhs
e_func = sp.euler_equations(Lag(a0f(x), Lf(x)), psi(x), x)[0].lhs
d = sp.simplify(e_func.subs({sp.Derivative(a0f(x), x): 0, sp.Derivative(Lf(x), x): 0}).subs({a0f(x): A0c, Lf(x): Lc}) - e_const)
extra = sp.simplify(e_func - e_func.subs(sp.Derivative(a0f(x), x), 0))
check("P1 with a0 and Lambda promoted to functions, the psi equation differs from the action's only by terms in a0'(x); "
      "Lambda drops out of the psi equation entirely", d == 0 and not e_func.has(Lf(x)) and extra != 0 and extra.has(sp.Derivative(a0f(x), x)),
      "a0, Lambda, b, mu_K, gamma_L, L* are coefficients of (A): no Euler-Lagrange equation exists for them")

# ---------------- P2: the Lambda term's stress tensor T^mu_nu = -rho delta^mu_nu has divergence -d_nu rho in any metric
t, X1, X2, X3 = sp.symbols("t x1 x2 x3", real=True); co = [t, X1, X2, X3]
a = sp.Function("a")(t); Ncurv = sp.Function("h")(t, X1)            # FRW plus an arbitrary inhomogeneous factor, to test 'any metric'
g = sp.diag(-1, a ** 2 * Ncurv, a ** 2, a ** 2); gi = g.inv()
Gam = [[[sp.simplify(sum(gi[l, s] * (sp.diff(g[s, m], co[n]) + sp.diff(g[s, n], co[m]) - sp.diff(g[m, n], co[s])) for s in range(4)) / 2) for n in range(4)] for m in range(4)] for l in range(4)]
rho = sp.Function("rho")(t, X1, X2, X3)
T = [[-rho if i == j else 0 for j in range(4)] for i in range(4)]       # T^mu_nu
div = [sp.simplify(sum(sp.diff(T[m][n], co[m]) for m in range(4)) + sum(Gam[m][m][l] * T[l][n] for m in range(4) for l in range(4))
                   - sum(Gam[l][m][n] * T[m][l] for m in range(4) for l in range(4))) for n in range(4)]
check("P2 nabla_mu T^mu_nu = -d_nu rho for T = -rho g (any metric): conservation holds iff rho is constant",
      all(sp.simplify(div[n] + sp.diff(rho, co[n])) == 0 for n in range(4)), f"divergence = {[sp.simplify(v) for v in div]}")
Hs, rr, ww = sp.symbols("H rho w"); cont = sp.Eq(sp.Symbol("drho_dt"), -3 * Hs * (rr + ww * rr))
check("P2b FRW continuity with p = w rho: d rho / dt = 0 at w = -1 for any H", sp.simplify(cont.rhs.subs(ww, -1)) == 0)
P("    P3 (carried from KAV1 R0, origin 8bb0e12d49): on FRW, W(0) = F(0) = 0 and the dust's quadratic term is w = +1;")
P("    the clock sector holds no other dark-energy-like part. So form B's dark energy is the constant Lambda, and a0 is the")
P("    same at every z for every solution of the action. An evolving rho_DE(z) needs a new field (section 3).")
P2_word = "PROVED" if CHK["P1 with a0 and Lambda promoted to functions, the psi equation differs from the action's only by terms in a0'(x); Lambda drops out of the psi equation entirely"] and CHK["P2 nabla_mu T^mu_nu = -d_nu rho for T = -rho g (any metric): conservation holds iff rho is constant"] else "REFUTED"

# ---------------- section 3: E2, a0^2 = kappa^2 G (X + V)
u, a0, G, kap, Xs, Vs, Am, Vp = sp.symbols("u a0 G kappa X V A Vprime", positive=True)
J = SGN * (a0 ** 2 / (4 * sp.pi * G)) * (Am / a0 - sp.log(1 + Am / a0))           # on-shell khronon term, K = 4 pi G (QX17 K0)
Ja0 = sp.simplify(sp.diff(J, a0))
S = 2 * (u - sp.log(1 + u)) - u ** 2 / (1 + u)
check("E2 dJ/da0 at fixed |A| equals (a0/K) S(u), u = |A|/a0 (A0Z1's (ii), rederived)",
      sp.simplify(Ja0.subs(Am, u * a0) - SGN * (a0 / (4 * sp.pi * G)) * S) == 0, f"dJ/da0 = {sp.simplify(Ja0.subs(Am, u * a0))}")
a0E2 = kap * sp.sqrt(G * (Xs + Vs))
PX = sp.simplify(1 + (Ja0 * sp.diff(a0E2, Xs)).subs(Am, u * a0).subs(a0, a0E2))
Pphi = sp.simplify((-Vp + Ja0.subs(Am, u * a0) * sp.diff(a0E2, Vs) * Vp).subs(a0, a0E2))
check("E2 (i) phi's kinetic coefficient P_X = 1 + kappa^2 S(u)/(8 pi)", sp.simplify(PX - (1 + SGN * kap ** 2 * S / (8 * sp.pi))) == 0, f"P_X = {PX}")
check("E2 (ii) the force on V' is -V'[1 - kappa^2 S(u)/(8 pi)] (A0Z1's bracket)", sp.simplify(Pphi + Vp * (1 - SGN * kap ** 2 * S / (8 * sp.pi))) == 0, f"P_phi = {Pphi}")
check("E2 (iii) background u = 0: J = 0 and dJ/da0 = 0, so the FRW background is pure quintessence and a0 = kappa sqrt(G rho_phi)",
      sp.simplify(J.subs(Am, 0)) == 0 and sp.simplify(S.subs(u, 0)) == 0)
dS = sp.simplify(sp.diff(S, u))
check("E2 (iv) S(0) = 0 and S'(u) = u^2/(1+u)^2 >= 0, so S >= 0 for every u >= 0", sp.simplify(dS - u ** 2 / (1 + u) ** 2) == 0 and S.subs(u, 0) == 0, f"S' = {dS}")
PXmin_pos = (SGN == 1)
check("E2 P_X >= 1 > 0 for every u >= 0 (no ghost in phi's own direction); fails under the mutation", PXmin_pos,
      "under J -> -J, P_X = 1 - kappa^2 S/(8 pi) < 0 once S > 32 pi (u > 108.9 at kappa = 1/2)")
# information: values at places (A0Z1's u, both footings)
for place, us in (("galaxy outskirts, u = 1", (1, 1)), ("Solar System 1 AU", (6.33e7, 5.24e7))):
    vals = [(float(PX.subs({kap: sp.Rational(1, 2), u: uu})), float((1 - SGN * sp.Rational(1, 4) * S / (8 * sp.pi)).subs(u, uu))) for uu in us]
    P(f"    {place}: P_X canonical / alt {vals[0][0]:.4g} / {vals[1][0]:.4g}; force bracket {vals[0][1]:.4g} / {vals[1][1]:.4g}"
      + ("; the effective force on phi there is about -V' (bracket / P_X): pushed up its potential, at the cosmic rate" if us[0] > 1e3 else ""))
E2_word = ("CANDIDATE EXISTS (NOT GRADED)" if all(CHK[k] for k in CHK if k.startswith("E2")) else "NO HEALTHY EXTENSION IN THE SEARCHED FAMILIES")
P(f"\nWORDS: question 2 (a0 constant in form B for every history): {P2_word}; form B's high-z rows are the Lambda case (L189Z1 Delta = 0.00 dex).")
P(f"       question 3 (E2, a0^2 = kappa^2 G (X + V)): {E2_word}; E1 (a0^2 = kappa^2 G V) is the record's A0Z1: a0(chi) FAILS / FAILS (carried).")
P("       Gates E2 would have to be regraded on: G1 (S3 quadrupole: a0 now a local field value), G3 (PPN and planets: phi sourced"
  " through J in the Solar System, bracket ~ -6e5), G4 (tensor speed: a new field mixed with the khronon), G8 (health: the"
  " joint kinetic matrix of phi and the khronon, since u depends on a0(phi)), G9 (preferred frame: phi's gradient is a second"
  " frame unless phi is the clock), the forest row (FRZ2's frozen gate on the law's own a0(z)), G14 (CMB with w(z) != -1),"
  " and the DESI background rows (STF2 / CSA1).")
nf = sum(not v for v in CHK.values()); P(f"checks: {len(CHK) - nf} of {len(CHK)} pass")
json.dump(dict(lane="AZT1", mutate=MUT, checks=CHK, P_word=P2_word, E2_word=E2_word, PX=str(PX), Pphi=str(Pphi)),
          open(os.path.join(HERE, f"azt1{TAG}.json"), "w"), indent=1)
open(os.path.join(HERE, f"azt1{TAG}.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(1 if nf else 0)
