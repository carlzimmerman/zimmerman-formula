"""ONEMU derive: the round equations with one mu_K everywhere, by machine. c = 1, K = 4 pi G.
Clock-adapted metric ds^2 = -n^2 dtau^2 + g^2 (dr + v dtau)^2 + r^2 dOmega^2, Q = 1/n. The reduced Einstein part is GAP's (checked there against the 4-D Ricci scalar).
MUTATE=1 drops the mu_K term from the action but keeps it in the claimed equations: must fail, exit 1."""
import os, sys, sympy as sp
from sympy.calculus.euler import euler_equations
MUT = os.environ.get("MUTATE") == "1"; bad = 0
def ck(n, e):
    global bad; ok = sp.simplify(e) == 0; bad += (not ok); print("PASS" if ok else "FAIL", n, flush=True)
r, L, mu, a = sp.symbols('r Lambda mu a', positive=True); j2, j3 = sp.symbols('j2 j3')
n, g, v = [sp.Function(k)(r) for k in ('n', 'g', 'v')]
LEH = n*g*(1-sp.diff(r/g**2, r))-(g/n)*(2*r*v*(sp.diff(v, r)+v*sp.diff(g, r)/g)+v**2)
s = sp.diff(n, r)/(g*n); J = j2*s**2+j3*s**3; Jp = 2*j2*s+3*j3*s**2; W2 = s*Jp-J   # Jp = 2KP, W2 = 2KW
Q = 1/n
Lt = LEH-L*n*g*r**2+n*g*r**2*J+(0 if MUT else 1)*n*g*r**2*mu**2*(Q-1)**2
En, Eg, Ev = [euler_equations(Lt, [f], r)[0].lhs.doit() for f in (n, g, v)]
F = 1/g**2-v**2/n**2; b = 1-L*r**2-r**2*W2
at = lambda e, rep: e.subs(rep).doit()
ck("shift equation: v (n g)' = 0, so at rest or n g = const", Ev+2*r*v/n**2*sp.diff(n*g, r))
k = sp.Symbol('k', positive=True)   # n g = k; k is the clock's energy constant
z = {v: sp.Integer(0)}; w = {g: k/n}
ck("at rest: F + 2 r s sqrtF = 1 - L r^2 - 2K r^2 W + r^2 mu^2 (Q-1)^2", at(Eg/n-(b+r**2*mu**2*(Q-1)**2-1/g**2-2*r*s/g), z))
ck("at rest: (rF)' = 1 - L r^2 - 2K r^2 W - 2 sqrtF (r^2 KP)' + r^2 mu^2 (1-Q^2)   [- 2K r^2 rho_b with matter]",
   at(En/g-(b+r**2*mu**2*(1-Q**2)-sp.diff(r/g**2, r)-sp.diff(r**2*Jp, r)/g), z))
ck("flowing (n g = k): (rF)' = 1 - L r^2 - 2K r^2 W + r^2 mu^2 (Q-1)^2", at(Eg/n-(b+r**2*mu**2*(Q-1)**2-sp.diff(r*F, r)), w))
ck("flowing: (r^2 KP)' = k r^2 mu^2 (n-1)/n^3, no F and no Lambda in it", at((Eg/n-En/g)*g/2-(sp.diff(r**2*Jp, r)/2-k*r**2*mu**2*(n-1)/n**3), w))
# weak field at the join: p = a x/(1+x), push G = a x, X = clock's potential, Kr = K rho_Q
x, R = sp.symbols('x R', positive=True); X, Kr = sp.symbols('X Kr', real=True)
G = a*x; pg = 1/(1+x)**2
restX = (mu**2*X+Kr-2*a*x/(1+x)/R)/pg; restPhi = Kr-L-2*G/R
outX = (mu**2*X-2*a*x/(1+x)/R)/pg; outPhi = -L-2*G/R
Krh = sp.solve(sp.Eq(restX, restPhi), Kr)[0]
ck("just outside the join (v^2/2)'' = -K rho_rest (x^2+2x): the clock can start to flow only where the charge at rest is not positive", (outX-outPhi)-(-Krh*(x**2+2*x)))
ck("and (v^2/2)'' = Lambda - 2 G x/r - mu^2 (-X) (1+x)^2", (outX-outPhi)-(L-2*G*x/R+mu**2*X*(1+x)**2))
t, M = sp.symbols('t M', positive=True)
ck("slow motion: M/(r^2 a), mu r, Lambda r/a unchanged under a->ta, M->t^3 M, r->tr, mu->mu/t",
   (t**3*M/((t*R)**2*t*a)-M/(R**2*a))**2+((mu/t)*(t*R)-mu*R)**2+(L*t*R/(t*a)-L*R/a)**2)
ck("slow motion: mu^2 X r/a unchanged with X->t^2 X (to the first power of mu it is not: it goes as t)", (mu/t)**2*(t**2*X)*(t*R)/(t*a)-mu**2*X*R/a)
print("FAILS", bad); sys.exit(1 if bad else 0)
