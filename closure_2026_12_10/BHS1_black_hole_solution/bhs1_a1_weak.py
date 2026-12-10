"""BHS1 A1: weak-field reduction of BHS1's reduced Lagrangian with a moving (tilted) clock.
A = eps Phi, B = eps Psi, h' = sqrt(eps) w, q = 1, a0 = eps alpha.  Checks:
 (i)  Q - 1 = -eps (Phi + w^2/2) + O(eps^2);  sigma = eps (Phi + w^2/2)' + O(eps^2)
 (ii) the O(eps^2) Lagrangian's Euler-Lagrange equations in Phi, Psi, w, compared with the hand forms
      EL_w = -w * Ecal_E,  Ecal_E = -(r^2 J'(E'))' + mu^2 r^2 E/K   (E = Phi + w^2/2)
      EL_Psi -> Psi = r Phi' + (clock terms?)    EL_Phi -> metric equation
 Run: python3 bhs1_a1_weak.py [BHS1_A1_MUTATE=1: J = (eps alpha)^2/K * x^2/2 (unbounded J'), M1]
"""
import os, sys, json, sympy as sp
from sympy.calculus.euler import euler_equations
MUT = os.environ.get('BHS1_A1_MUTATE') == '1'
P = lambda *a: (print(*a), sys.stdout.flush())
r, t, th, ph = sp.symbols('r t theta phi', positive=True)
K, mu, eps, al = sp.symbols('K mu_K epsilon alpha', positive=True)
A = sp.Function('A')(r); B = sp.Function('B')(r); H = sp.Function('H')(r)
X = [t, r, th, ph]
g = sp.diag(-sp.exp(2*A), sp.exp(2*B), r**2, r**2*sp.sin(th)**2)
gi = g.inv()
G = [[[sp.simplify(sum(gi[l, m]*(sp.diff(g[m, i], X[k]) + sp.diff(g[m, k], X[i]) - sp.diff(g[i, k], X[m])) for m in range(4))/2)
       for k in range(4)] for i in range(4)] for l in range(4)]
Ric = sp.zeros(4)
for i in range(4):
    for k in range(4):
        Ric[i, k] = sp.simplify(sum(sp.diff(G[l][i][k], X[l]) - sp.diff(G[l][i][l], X[k])
                     + sum(G[l][l][m]*G[m][i][k] - G[l][k][m]*G[m][i][l] for m in range(4)) for l in range(4)))
Rs = sp.simplify(sum(gi[i, k]*Ric[i, k] for i in range(4) for k in range(4)))
Q = sp.sqrt(sp.exp(-2*A) - H**2*sp.exp(-2*B))
u = [-1/Q, -H/Q, 0, 0]
uu = [sum(gi[m, k]*u[k] for k in range(4)) for m in range(4)]
a = [sp.simplify(sum(uu[nu]*(sp.diff(u[mu_], X[nu]) - sum(G[l][nu][mu_]*u[l] for l in range(4))) for nu in range(4))) for mu_ in range(4)]
sigma = sp.simplify(a[1]*Q/(sp.exp(B)*sp.exp(-A)))
Phi = sp.Function('Phi')(r); Psi = sp.Function('Psi')(r); w = sp.Function('w')(r)
def weak(e, order):
    reps = {sp.diff(A, r, 2): eps*sp.diff(Phi, r, 2), sp.diff(A, r): eps*sp.diff(Phi, r), sp.diff(B, r): eps*sp.diff(Psi, r),
            sp.diff(H, r): sp.sqrt(eps)*sp.diff(w, r)}
    e = e.subs(reps).subs({A: eps*Phi, B: eps*Psi, H: sp.sqrt(eps)*w})
    return sp.expand(sp.series(e, eps, 0, order).removeO())
E = Phi + w**2/2
Qw = weak(Q, 2); sw = weak(sigma, 2)
out = {'Q_weak': str(Qw), 'sigma_weak': str(sw),
       'Q-1 + eps E': str(sp.simplify(Qw - 1 + eps*E)), 'sigma - eps E\'': str(sp.simplify(sw - eps*sp.diff(E, r)))}
P(out)
# Lagrangian to O(eps^2): gravity + cold term + J(sigma), J the law's (or MUTATE's) function of sigma
sg = sp.Symbol('sg', positive=True)
if MUT:
    Jf = (eps*al)**2/K*(sg/(eps*al))**2/2
else:
    Jf = (eps*al)**2/K*(sg/(eps*al) - sp.log(1 + sg/(eps*al)))
grav = weak(r**2*sp.exp(A + B)*Rs/(4*K), 3)
cold = weak(r**2*sp.exp(A + B)*mu**2*(Q - 1)**2/(2*K), 3)
# J at leading order: sigma = eps E' (+O(eps^2)), J is O(eps^2) already, so J(sigma) = J(eps E') at this order
Jw = sp.simplify(Jf.subs(sg, eps*sp.diff(E, r)))   # = eps^2 alpha^2/K (x - ln(1+x)), x = E'/alpha
Lw = sp.expand(grav.coeff(eps, 2)) + sp.expand(cold.coeff(eps, 2)) + sp.simplify(r**2*Jw/eps**2)
P('grav O(eps):', sp.simplify(grav.coeff(eps, 1)), '  (total derivative check below)')
out['grav_O(eps)'] = str(sp.simplify(grav.coeff(eps, 1)))
ELs = euler_equations(Lw, [Phi, Psi, w], r)
ELPhi, ELPsi, ELw = [sp.simplify(e.lhs) for e in ELs]
P('EL_Psi:', ELPsi)
# hand forms
Ep = sp.diff(E, r)
Jp = (al*Ep/(al + Ep))/K if not MUT else Ep/K           # J'(E') with J = alpha^2/K (x - ln(1+x)), x = E'/alpha
Ecal = -sp.diff(r**2*Jp, r) + mu**2*r**2*E/K
chk_w = sp.simplify(ELw - (-w*Ecal)); chk_w2 = sp.simplify(ELw - (w*Ecal))
P('EL_w + w Ecal =', chk_w, '   EL_w - w Ecal =', chk_w2)
out['EL_w + w*Ecal'] = str(chk_w); out['EL_w - w*Ecal'] = str(chk_w2)
# metric: with EL_Psi solved, EL_Phi vs (r^2 Phi'/K)' - (r^2 J')' + mu^2 r^2 E/K  (vacuum)
sol_psi = sp.solve(ELPsi, Psi)
P('Psi from EL_Psi:', sol_psi)
out['Psi'] = str(sol_psi)
ELPhi_s = sp.simplify(ELPhi.subs(Psi, sol_psi[0]).doit()) if sol_psi else ELPhi
target = sp.diff(r**2*sp.diff(Phi, r)/K, r) + Ecal
for s_ in [1, -1, 2, -2]:
    if sp.simplify(ELPhi_s - s_*target) == 0:
        P('EL_Phi = %d x [ (r^2 Phi\'/K)\' + Ecal ]' % s_); out['EL_Phi_factor'] = s_
P('EL_Phi (Psi eliminated):', ELPhi_s)
out['EL_Phi'] = str(ELPhi_s)
json.dump(out, open('bhs1_a1_weak_MUTATE.json' if MUT else 'bhs1_a1_weak.json', 'w'), indent=1)
P('done')
