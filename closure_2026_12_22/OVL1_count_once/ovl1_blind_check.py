"""OVL1: the premise of `no_blind_law` (DEPARTURES D31, D37), checked by computer algebra. Not a proof that no other blind energy exists.
A static energy of ONE potential p does not see a uniform outside pull if p -> p + a.x changes it by a surface term only. Two kinds are known:
  A. energies W of the second derivatives of p;  B. (grad p)^2 times e0, e1, e2 of the second derivatives (Newton and the two Galileon terms).
Claim: round p = k log r (flat curves) the flux r^2 J_r through a sphere is r C(k/r^2) for A and r^3 G(k/r^2) for B. `python3 ovl1_blind_check.py`"""
import sys, itertools
import sympy as sp
x = sp.symbols('x y z', real=True); r, k, s = sp.symbols('r k s', positive=True); bad = []
def check(name, ok): print(("PASS " if ok else "FAIL ") + name); bad.append(name) if not ok else None
e = lambda M: (M.trace(), (M.trace()**2 - (M*M).trace())/2, M.det())

# B. the field equations of the three terms, in Cartesian coordinates, for a general potential
p = sp.Function('p')(*x); H = sp.hessian(p, x); G2 = sum(sp.diff(p, a)**2 for a in x); E = e(H)
def field_eq(L):
    """Euler-Lagrange expression with first and second derivatives"""
    g = {a: sp.Symbol(f'g{i}') for i, a in enumerate(x)}; h = {(i, j): sp.Symbol(f'h{i}{j}') for i in range(3) for j in range(i, 3)}
    back = {**{h[i, j]: sp.diff(p, x[i], x[j]) for i, j in h}, **{g[a]: sp.diff(p, a) for a in x}}
    L1 = L.subs({sp.diff(p, x[i], x[j]): h[i, j] for i, j in h}).subs({sp.diff(p, a): g[a] for a in x})
    out = -sum(sp.diff(sp.diff(L1, g[a]).subs(back), a) for a in x)
    return sp.expand((out + sum(sp.diff(sp.diff(L1, h[i, j]).subs(back), x[i], x[j]) for i, j in h)).doit())
for n, L in enumerate((G2/2, G2*E[0]/2, G2*E[1]/2)):
    eq = field_eq(L); c = [sp.simplify(sp.expand(eq + m*E[n])) == 0 for m in (1, 2, 3)]
    check(f"B{n+1}: the field equation of (grad p)^2 e{n}/2 is -{c.index(True)+1 if any(c) else '?'} e{n+1} of the second derivatives, so p + a.x solves it too", any(c))
f = sp.Function('f')(r); a, b = sp.diff(f, r, 2), sp.diff(f, r)/r; D = sp.diag(a, b, b)
for n, (flux, G) in enumerate(((r**2*f.diff(r), s), (r*f.diff(r)**2, s**2), (f.diff(r)**3/3, s**3/3))):
    ok = sp.simplify(sp.diff(flux, r) - r**2*e(D)[n]) == 0 and sp.simplify(flux.subs(f, k*sp.log(r)).doit() - r**3*G.subs(s, k/r**2)) == 0
    check(f"B{n+1}: round a centre the flux is r^3 G(k/r^2) with G(s) = {G}", ok)

# A. energies of the second derivatives: radial equation from the energy itself, against r C(k/r^2)
for name, W in (("e1^2", lambda M: e(M)[0]**2), ("tr M^2", lambda M: (M*M).trace()), ("tr M^3", lambda M: (M**3).trace()), ("(tr M^2)^2", lambda M: (M*M).trace()**2), ("sqrt(1 + tr M^2)", lambda M: sp.sqrt(1 + (M*M).trace()))):
    A, B = sp.symbols('A B'); w = W(sp.diag(A, B, B)); at = {A: a, B: b}
    # energy Int r^2 w(f'', f'/r) dr; varying f' gives r^2 J = r w_B - d/dr(r^2 w_A)
    flux = (r*sp.diff(w, B).subs(at) - sp.diff(r**2*sp.diff(w, A).subs(at), r)).doit().subs(f, k*sp.log(r)).doit()
    C = sp.simplify(flux/r).subs(k, s*r**2)
    check(f"A: W = {name}: the flux is r C(k/r^2)", sp.simplify(sp.diff(sp.simplify(C), r)) == 0)
# an energy that does see the pull must fail the same test: deep MOND, |grad p|^3
check("control: |grad p|^3 has the flux k^2 at every radius, which is neither form", sp.simplify((r**2*f.diff(r)**2).subs(f, k*sp.log(r)).doit() - k**2) == 0)
print("exit", int(bool(bad))); sys.exit(int(bool(bad)))
