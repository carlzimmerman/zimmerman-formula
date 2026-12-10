"""BHS1 A2 step 1 (sympy): 3-D weak-field field equations of action (A), mu_K = 0, body frame, tau = t - psi(x).
Weak-field Lagrangian (A1 reduction, generalised to 3-D): L = |grad Phi|^2/(2K) - J(|grad E|) + rho Phi,
E = Phi + |grad psi|^2/2. J is taken generic through a polynomial in s = |grad E|^2/2 (J = j1 s + j2 s^2 + j3 s^3);
P = dJ/d(grad E). Checks (residuals at random points with random polynomial fields, exact rationals):
  (M)  EL_Phi = -[div(grad Phi/K - P) - rho]
  (C)  EL_psi = -div(rho_ph grad psi), rho_ph = div P
and the closed forms used later:
  (F1) Coulomb eikonal: S = k xi/2 - I(eta), I' = sqrt(k^2/4 + 1/eta), xi = r + z, eta = r - z:
       |grad S|^2 = k^2 + 2/r (units G M = 1): the boosted falling clock (E = k^2/2, sigma = 0, P = 0, Newtonian).
  (F2) de Sitter / Schwarzschild-de Sitter Painleve clock u = sqrt(2/r + h^2 r^2), Phi = -1/r - h^2 r^2/2: E = 0.
"""
import json, random, sympy as sp

x, y, z = sp.symbols('x y z', real=True)
K, j1, j2, j3 = sp.symbols('K j1 j2 j3', positive=True)
X = (x, y, z)
Phi = sp.Function('Phi')(*X); psi = sp.Function('psi')(*X); rho = sp.Function('rho')(*X)
grad = lambda f: [sp.diff(f, v) for v in X]
div = lambda V: sum(sp.diff(V[i], X[i]) for i in range(3))
E = Phi + sum(d**2 for d in grad(psi))/2
gE = grad(E)
s = sum(d**2 for d in gE)/2
J = j1*s + j2*s**2 + j3*s**3
L = sum(d**2 for d in grad(Phi))/(2*K) - J + rho*Phi
eqs = sp.euler_equations(L, [Phi, psi], X)
EL_Phi, EL_psi = [e.lhs for e in eqs]
Js = j1 + 2*j2*s + 3*j3*s**2   # dJ/ds
P = [Js*g for g in gE]
rho_ph = div(P)
tM = -(div([d/K for d in grad(Phi)]) - div(P) - rho)
tC = -div([rho_ph*d for d in grad(psi)])

random.seed(7)
def rpoly(deg=3):
    mons = [x**a*y**b*z**c for a in range(deg+1) for b in range(deg+1) for c in range(deg+1) if a+b+c <= deg]
    return sum(sp.Rational(random.randint(-5, 5), random.randint(1, 4))*m for m in mons)
res = {}
for trial in range(3):
    fPhi, fpsi, frho = rpoly(), rpoly(), rpoly(2)
    vals = {K: sp.Rational(3, 2), j1: sp.Rational(1, 3), j2: sp.Rational(2, 7), j3: sp.Rational(1, 11)}
    pt = {x: sp.Rational(random.randint(-3, 3), 2), y: sp.Rational(random.randint(-3, 3), 3), z: sp.Rational(random.randint(-3, 3), 5)}
    def ev(expr):
        e = expr.subs({Phi: fPhi, psi: fpsi, rho: frho}).doit()
        return sp.nsimplify(e.subs(vals).subs(pt))
    rM = sp.simplify(ev(EL_Phi) - ev(tM)); rC = sp.simplify(ev(EL_psi) - ev(tC))
    res[f'trial{trial}'] = {'(M) residual': str(rM), '(C) residual': str(rC), '(C) value': str(ev(tC))}
    print(trial, '(M) residual', rM, ' (C) residual', rC, flush=True)

# F1 Coulomb eikonal (units GM = 1)
k, xi, eta = sp.symbols('k xi eta', positive=True)
Ieta = sp.integrate(sp.sqrt(k**2/4 + 1/eta), eta)
r = sp.sqrt(x**2 + y**2 + z**2)
S = k*(r + z)/2 - Ieta.subs(eta, r - z)
G2 = sum(sp.diff(S, v)**2 for v in X)
f1 = []
for pt in [(0.3, -0.7, 0.4), (1.5, 0.2, -2.0), (-0.4, 0.9, -0.1), (2.0, 1.0, 3.0)]:
    for kv in [0.5, 1.0, 3.0]:
        sub = {x: pt[0], y: pt[1], z: pt[2], k: kv}
        lhs = sp.N(G2.subs(sub), 30); rhs = sp.N((k**2 + 2/r).subs(sub), 30)
        f1.append(float(abs(lhs - rhs)))
print('F1 Coulomb eikonal max |res|', max(f1))
# F1 K0: k -> 0 gives S = -2 sqrt(r - z): |grad S|^2 = 2/r (E = 0, Painleve-type, Newtonian)
S0 = -2*sp.sqrt(r - z)
k0res = max(float(abs(sp.N((sum(sp.diff(S0, v)**2 for v in X) - 2/r).subs({x: a, y: b, z: c}), 30)))
            for a, b, c in [(0.3, -0.7, 0.4), (1.5, 0.2, -2.0), (2.0, 1.0, 3.0)])
print('F1 K0 (k -> 0) max |res|', k0res)
# F2 SdS Painleve clock: E = Phi + u^2/2 = 0
rr, h = sp.symbols('r h', positive=True)
F2 = sp.simplify(-1/rr - h**2*rr**2/2 + (2/rr + h**2*rr**2)/2)
print('F2 SdS Painleve E =', F2)
out = {'3D reduction': res, 'F1 max residual': max(f1), 'F1 K0 residual': k0res, 'F2 E': str(F2),
       'Ieta': str(Ieta)}
json.dump(out, open('bhs1_a2_reduce.json', 'w'), indent=1)
