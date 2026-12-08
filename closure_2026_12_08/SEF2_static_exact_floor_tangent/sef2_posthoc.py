"""SEF2 post hoc (labelled; no word): the cross-term member q = 2u A . D chi with the NONLINEAR phantom, spherical,
unfiltered (a linear filter commutes with the scalings used). Static radial equations from
L = -Phi'^2 + (Phi' - chi')^2 + W(chi') + 2u Phi' chi'  (units 4 pi G = 1, GMA1's dW/dg = 2 g (nu - 1)):
  Phi:  (1 - u) chi' = g_N;   chi:  (1 - u) Phi' = chi' nu(chi'/a0).
Checks: g = g_N' nu(g_N'/a0') with G' = G/(1-u)^2, a0' = a0/(1-u); and a0 = (1/2) c sqrt(G rho_DE) at G' gives a0'.
Writes sef2_posthoc.out / .json. Information only; adopts nothing; changes no gate word."""
import os, json, sympy as sp, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(s): print(s, flush=True); OUT.append(s)
gN, a0, u, Gs, rho, cc = sp.symbols('g_N a0 u G rho_DE c', positive=True)
nu = lambda y: sp.Rational(1, 2) + sp.sqrt(sp.Rational(1, 4) + 1/y)
chi_p = gN/(1 - u)
g = chi_p*nu(chi_p/a0)/(1 - u)
gNp = gN/(1 - u)**2; a0p = a0/(1 - u)
same = sp.simplify(g - gNp*nu(gNp/a0p)) == 0
P(f"nonlinear field: g = g_N nu(g_N/((1-u) a0)) / (1-u)^2; equals SFA1 with G' = G/(1-u)^2, a0' = a0/(1-u): {same}")
a0f = lambda G: cc*sp.sqrt(G*rho)/2
t = sp.Symbol('t', positive=True)   # t = 1 - u > 0
abs_ = sp.simplify((a0f(Gs/(1 - u)**2) - a0f(Gs)/(1 - u)).subs(u, 1 - t)) == 0
P(f"a0 = (1/2) c sqrt(G rho_DE) evaluated at G' equals a0/(1-u): {abs_}")
# numeric spot check over y and u
mx = 0.0
for uv in (1e-9, 1e-5, 1e-2):
    for y in np.logspace(-4, 2, 13):
        gv = float(g.subs({gN: y, a0: 1, u: uv})); ref = float((gNp*nu(gNp/a0p)).subs({gN: y, a0: 1, u: uv}))
        mx = max(mx, abs(gv/ref - 1))
P(f"numeric spot check, u in (1e-9, 1e-5, 1e-2), y 1e-4..1e2: max |g/ref - 1| = {mx:.1e}")
P("reading: with a0 tied to dark energy through the observed G, the member leaves SFA1's law exactly as it is; "
  "the only trace is G_bare = (1-u)^2 G_N, i.e. 1 - kappa (kappa = 2u - u^2), the khronometric G rescale.")
json.dump(dict(exact_with_G_a0_rescale=bool(same), a0_absorbed=bool(abs_), numeric_max=mx), open(os.path.join(H, "sef2_posthoc.json"), "w"), indent=1)
open(os.path.join(H, "sef2_posthoc.out"), "w").write("\n".join(OUT) + "\n")
