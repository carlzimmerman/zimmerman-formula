"""SEF1 post hoc (labelled; no word): the static law of the tuned branch with the nonlinear phantom's two coefficients
kept apart. On the background E = Phi - chi - N(chi) = 0 with N(chi) = m F^2 chi (secant, the law), while the
variation dE/dchi = -(1 + w F^2) carries the tangent coefficient w. Stage A's static model used m in both places.
Writes sef1_posthoc.out / .json. Information only; adopts nothing; changes no gate word."""
import os, json, sympy as sp
H = os.path.dirname(os.path.abspath(__file__)); OUT = []; RES = {}
def P(s): print(s, flush=True); OUT.append(s)
Ph, ch, m, wt, F2, rho = sp.symbols('Phi chi m w_t F2 rho')
uPP, uPC, uPE, kap = sp.symbols('u_PP u_PC u_PE kappa', positive=True)
uCE = (uPC*uPE + uPP)/(uPE + 2*uPP); uEE = uPE**2/uPP
def solve(tan):
    # field equations: d/dPhi and d/dchi of -Phi^2 + (Phi-chi)^2 + W(chi) + q + 2 rho Phi, at the background (E = 0)
    E = Ph - ch - m*F2*ch                           # value of the residual (secant m); its chi-variation uses tan
    dqdP = 2*uPP*Ph + 2*uPC*ch + 2*uPE*E; dqdC = 2*uPC*Ph + 2*uCE*E; dqdE = 2*uPE*Ph + 2*uCE*ch + 2*uEE*E
    eqP = -2*ch + 2*rho + dqdP + dqdE                  # dE/dPhi = 1
    eqC = -2*(Ph - ch) + 2*m*F2*ch + dqdC - (1 + tan*F2)*dqdE
    so = sp.solve([eqP, eqC], [Ph, ch], dict=True)[0]
    return sp.simplify(so[Ph]/(rho*(1 + m*F2)))
# control: with tan = m this must reproduce stage A's exact law
r_lin = sp.factor(solve(m)); r_nl = sp.factor(solve(wt))
P(f"linear model (tangent = m): Phi/(phi_N(1+FmF)) = {r_lin}; depends on m: {sp.diff(r_lin, m) != 0}")
P(f"nonlinear (tangent w != m): Phi/(phi_N(1+FmF)) = {r_nl}")
dep = sp.simplify(sp.diff(r_nl, m)) != 0 or sp.simplify(sp.diff(r_nl, wt)) != 0
P(f"  depends on m or w: {dep}")
# simplest member: u_PP, u_PE -> 0 (r -> 0, x -> inf): q -> 2 u chi (P + E), K0 = 2u/(1-2u), kappa = 2u
u = sp.Symbol('u', positive=True)
lim = sp.limit(sp.limit(r_nl.subs(uPE, sp.Symbol('x')*uPP), uPP, 0), sp.Symbol('x'), sp.oo).subs(uPC, u)
P(f"r -> 0 member (q = 2u chi (P + E), kappa = 2u): ratio = {sp.factor(lim)}")
bend = sp.factor(sp.simplify(lim*(1 - 2*u) - 1))     # relative to the constant 1/(1-2u)
P(f"  non-constant part, ratio x (1 - 2u) - 1 = {bend}")
ser = sp.series(bend, u, 0, 2).removeO()
P(f"  to first order in kappa = 2u: {sp.factor(ser)}  (JPK1's P^2 member: delta_alpha m F^2)")
RES = dict(linear=str(r_lin), nonlinear=str(r_nl), depends=bool(dep), simple_member_ratio=str(lim), bend=str(bend), bend_first_order=str(ser))
json.dump(RES, open(os.path.join(H, "sef1_posthoc.json"), "w"), indent=1)
open(os.path.join(H, "sef1_posthoc.out"), "w").write("\n".join(OUT) + "\n")
