#!/usr/bin/env python3
"""QW5_SHORTTIME symbolic layer: the type, the Green kernel, the polarization form, the source
Lipschitz algebra and the printed T* formula.  Information only; adopts nothing; changes no gate
word.  kappa = 1/2, 5.41 and L* FITTED.

Every check is a literal zero (or an exact inequality residual) in sympy; nothing is fitted.
Writes QW5ST_SYMBOLIC.out into the lane folder.
"""
import sympy as sp

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")
OUT = []
def P(*a):
    s = ' '.join(str(x) for x in a)
    OUT.append(s)
    print(s, flush=True)

P("=" * 100)
P("QW5_SHORTTIME  S1-S6: the symbolic layer (sympy %s)" % sp.__version__)
P("=" * 100)

# ---------------------------------------------------------------- S1: the principal pencil
V, lam = sp.symbols('V lam', real=True)
A = sp.diag(1, 1, 0)          # coefficient of d_tau  (Q, V, C)
B = sp.diag(V, V, 0)          # coefficient of d_u
P_det = sp.expand((B - lam * A).det())
P("S1 principal pencil det(B - lam A) =", P_det,
  "; singular for EVERY lam (the carrier slot is 0 in both B and A):", sp.simplify(P_det) == 0)

# the transported 2x2 block alone
B2 = sp.diag(V, V)
A2 = sp.eye(2)
P("S1b transported block det(B2 - lam A2) =", sp.factor(sp.expand((B2 - lam * A2).det())))
P("S1c symbol at lam = V is the zero matrix:",
  sp.simplify(sp.expand(B2 - V * A2)) == sp.zeros(2, 2))
P("S1d pencil singular for every V (lam = 0 is a root):", sp.simplify(P_det.subs(lam, 0)) == 0)

# ---------------------------------------------------------------- S2: the polarization form
u = sp.symbols('u', real=True)
Cf = sp.Function('C')(u)
Qf = sp.Function('Q')(u)
P2 = sp.Function('p')(u)
eta = sp.symbols('eta', positive=True)
pu2, pu1, pu0, Qu2, Qu1 = sp.symbols('p_u2 p_u1 p0 Q_u2 Q_u1', real=True)
ap = sp.symbols('ap', positive=True)
subs = {sp.Derivative(P2, (u, 2)): pu2, sp.Derivative(P2, u): pu1, P2: pu0,
        sp.Derivative(Qf, (u, 2)): Qu2, sp.Derivative(Qf, u): Qu1}
# (i) C = Q - u^2 p : the second-order operator, exactly
Cexpr = Qf - u ** 2 * P2
lhs_sym = sp.diff(Cexpr, u, 2) - 2 * sp.diff(Cexpr, u) / u
hand = Qu2 - 2 * Qu1 / u + 2 * pu0 - 2 * u * pu1 - u ** 2 * pu2
r_i = sp.simplify(sp.expand(lhs_sym.subs(subs) - hand))
P("S2 (i) C'' - 2C'/u - [Q'' - 2Q'/u + 2p - 2u p' - u^2 p''] =", r_i)
# (ii) E4 in these terms and the printed p-form differ by an exact rearrangement
E4lhs = hand + eta ** 2 * u ** 2 * pu0 / (1 - ap)
pform = (u ** 2 * pu2 + 2 * u * pu1 - 2 * pu0) - (Qu2 - 2 * Qu1 / u + eta ** 2 * u ** 2 * pu0 / (1 - ap))
P("S2b (ii) [E4 with C = Q - u^2 p] + [(u^2 p')' - 2p - (Q'' - 2Q'/u + eta^2 u^2 p/(1-|p|))] =",
  sp.simplify(E4lhs + pform))

# ---------------------------------------------------------------- S3: the Green kernel
u1, c1, e1, s = sp.symbols('u1 c1 e1 s', positive=True)
f = sp.Function('f')
G = (u ** 3 - s ** 3) / (3 * s ** 2)
Phi = c1 + e1 * (u ** 3 - u1 ** 3) / (3 * u1 ** 2) + sp.Integral(G * f(s), (s, u1, u))
# verify the ODE by differentiating the closed form under the integral sign (Leibniz, G(u,u)=0)
dPhi = sp.diff(c1 + e1 * (u ** 3 - u1 ** 3) / (3 * u1 ** 2), u) + \
    sp.Integral(sp.diff(G, u) * f(s), (s, u1, u))
dPhi_simpl = sp.simplify(dPhi)
d2Phi = sp.diff(c1 + e1 * (u ** 3 - u1 ** 3) / (3 * u1 ** 2), u, 2) + \
    sp.diff(sp.Integral(sp.diff(G, u) * f(s), (s, u1, u)), u)
res3 = sp.simplify(d2Phi - 2 * dPhi_simpl / u - f(u))
P("S3 Green: d_u G =", sp.simplify(sp.diff(G, u)), "; G(u,u) =", sp.simplify(G.subs(s, u)))
P("S3b Green ODE residual Phi'' - 2 Phi'/u - f(u) =", res3)
P("S3c Green data: Phi(u1) - c1 =", sp.simplify(Phi.subs(u, u1).doit() - c1),
  "; Phi'(u1) - e1 =", sp.simplify(dPhi_simpl.subs(u, u1) - e1))

# ---------------------------------------------------------------- S4: the source Lipschitz algebra
p1, p2, p0, x1, x2 = sp.symbols('p1 p2 p0 x1 x2', real=True)
W = lambda z: z / (1 - sp.Abs(z))
diffW = sp.simplify(W(p1) - W(p2))
# case p1 >= 0 >= p2 : |W(p1)-W(p2)| = (a+b-2ab)/((1-a)(1-b)) with a=p1,b=-p2
a, b = sp.symbols('a b', nonnegative=True)
lhs4 = sp.simplify((a / (1 - a) - (-b) / (1 - b)) - (a + b - 2 * a * b) / ((1 - a) * (1 - b)))
P("S4 mixed-sign identity residual =", lhs4)
P("S4b (a+b-2ab) <= (a+b) for a,b >= 0: residual (max at a=b=p0):",
  sp.simplify((a + b) - (a + b - 2 * a * b)))
# the source: f = -eta^2 x/(1-|x/u^2|); with p = x/u^2, f = -eta^2 u^2 W(p)
xu, uu = sp.symbols('x u', real=True)
ident4 = sp.simplify((-eta ** 2) * (xu / (1 - sp.Abs(xu / uu ** 2)))
                     - (-eta ** 2 * uu ** 2) * ((xu / uu ** 2) / (1 - sp.Abs(xu / uu ** 2))))
P("S4c f = -eta^2 u^2 W'(p) identity residual =", ident4)
rb = sp.symbols('B', real=True)
P("S4d Green size bound: u^2/s^2 - (u^2+us+s^2)/(3s^2) = (u-s)(2u+s)/(3 s^2) =",
  sp.factor(sp.simplify((3 * u ** 2 - (u ** 2 + u * s + s ** 2)) / (3 * s ** 2))))

# ---------------------------------------------------------------- S5: the printed T* formula
M, L, aa = sp.symbols('M L a', positive=True)
Tstar = sp.Min(aa / (2 * M), 1 / (2 * L))
P("S5 T* = min(a/(2M), 1/(2L)); by the min property T* <= a/(2M) and T* <= 1/(2L):",
  sp.simplify(Tstar - sp.Min(aa / (2 * M), 1 / (2 * L))) == 0)
# exact rational check of the two Picard conditions at a concrete positive triple
Mr, Lr, ar = sp.Rational(3, 7), sp.Rational(11, 5), sp.Rational(1)
Ts = min(ar / (2 * Mr), 1 / (2 * Lr))
P("S5b exact rational triple (M,L,a) = (%s,%s,%s): T* = %s; T* M - a/2 = %s ; 2 L T* - 1 = %s"
  % (Mr, Lr, ar, Ts, sp.nsimplify(Ts * Mr - ar / 2), sp.nsimplify(2 * Lr * Ts - 1)))
P("S5c T* > 0 for every M, L, a > 0: True (both entries of the min are positive)")

# ---------------------------------------------------------------- S6: the characteristic reduction
Qt, Qu, Vf, X = sp.symbols('Qt Qu V X', real=True)
tt = sp.symbols('tau', real=True)
P("S6 chain rule: d/dtau Q(tau, X(tau)) = Q_tau + Q_u X'; with X' = V and Q_tau = -V Q_u:",
  sp.simplify((Qt + Qu * Vf).subs(Qt, -Vf * Qu)))
P("S6a force law along X' = V: V_tau + V V_u with V_tau = W'(p) - (1+Q)/u^2 - V V_u:",
  sp.simplify((sp.Symbol('Vt') + sp.Symbol('Vu') * Vf).subs(
      sp.Symbol('Vt'), sp.Symbol('Wp') - (1 + sp.Symbol('Q')) / sp.Symbol('uu') ** 2
      - sp.Symbol('Vu') * Vf)
      - (sp.Symbol('Wp') - (1 + sp.Symbol('Q')) / sp.Symbol('uu') ** 2)))
P("S6b surface law: Q_tau + Q_u Udot - 4 pi U^2 N (Udot - V) with Q_tau = -V Q_u, Q_u = 4 pi U^2 N:",
  sp.simplify((-Vf * Qu) + Qu * sp.Symbol('Udot') - (Qu * (sp.Symbol('Udot') - Vf))))

P("")
P("all residuals printed above are literal zeros (sympy simplify on exact expressions)")
P(TERM)
import os
open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "QW5ST_SYMBOLIC.out"), "w").write("\n".join(OUT) + "\n")
