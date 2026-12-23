"""SXP1 BUILD: the action with a0 as a field A and a Henneaux-Teitelboim flux.
Units c = 1, K = 4 pi G. s stays a symbol; no value is chosen. BUILD_MUTATE=1 is the control (must exit 1)."""
import os, sys
import sympy as sp
MUT = os.environ.get("BUILD_MUTATE") == "1"
bad = []
def ck(name, ok):
    print(("PASS " if ok else "FAIL ") + name)
    if not ok: bad.append(name)
r, t = sp.symbols('r t', positive=True)
K, s, m, l, be, T = sp.symbols('K s m l beta T', positive=True)
f = sp.Function('f')
w = lambda x: -x - sp.log(1 - x)
def EL(L, q, v):
    out = sp.diff(L, q)
    for n in (1, 2):
        d = q.diff(v, n)
        if L.has(d): out += (-1)**n * sp.diff(sp.diff(L, d), v, n)
    return out
zero = lambda e: sp.simplify(sp.expand(sp.simplify(e.doit()))) == 0

print("== 1. Round and static: N(r), B(r), P_r = p(r), A(r), F^r(r), Q = 1/N, general f")
N, B, p, A, F = [sp.Function(n)(r) for n in 'NBpAF']
sq = N*B*r**2
def parts(N, B, p, A, F, r, d):
    sq = N*B*r**2
    Pi = d(r**2*p/B)/(B*r**2)
    out = dict(
      gravity   = N*B*2*d(r*(1 - B**-2))/(4*K),
      dust      = sq*m**2*A**2*(1/N - 1)**2/(2*K),
      coupling  = sq*p*d(N)/(N*B**2),
      law       = -sq*A**2/K*w(K*p/(B*A)),
      rest      = -sq*A**2/K*s,
      stiffness = -sq*l**2*be**2*A**2/(2*K)*f(K*Pi/(be*A**2)),
      flux      = A*d(F))
    if MUT: out['Lambda'] = -sq*sp.Symbol('Lam0')/(2*K)      # planted: a coefficient Lambda
    return out
P = parts(N, B, p, A, F, r, lambda e: sp.diff(e, r))
L = sum(P.values())
ck("F equation is dA/dr = 0", zero(EL(L, F, r) + A.diff(r)))
x = K*p/(B*A); Pi = sp.diff(r**2*p/B, r)/(B*r**2); q = K*Pi/(be*A**2)
X = sp.Symbol('X'); fp = sp.diff(f(X), X).subs(X, q); wp = x/(1 - x)
sg = -1 if MUT else 1                                          # planted: wrong sign of q f'
rhs = sq*A/K*(2*s + 2*w(x) - x*wp - m**2*(1/N - 1)**2 + l**2*be**2*(f(q) - sg*q*fp))
ck("A equation is div F = sqrt(-g)(A/K){2s+2w-xw'-m^2(Q-1)^2+l^2 beta^2(f-qf')}", zero(EL(L, A, r) - (F.diff(r) - rhs)))
c = {A: sp.Symbol('A0', positive=True)}
con = lambda e: e.subs(A, c[A]).doit()
A0 = c[A]
gamF = l**2*be**2*A0**2/(2*K)*f(q.subs(A, A0))
W = A0**2/K*w(x.subs(A, A0))
rho = Pi + W + gamF + m**2*A0**2/(2*K)*(N**-2 - 1) + s*A0**2/K
hc = con(EL(L, N, r))
ck("N equation: energy = Pi + W + gamma F + dust + s A^2/K (rest energy weighs PLUS, flux not at all)",
   zero(hc - B*r**2*(2*sp.diff(r*(1 - B**-2), r)/(4*K*r**2) - rho)))
ck("no equation but A's holds the flux", all(not EL(L, z, r).has(F) for z in (N, B, p)))
Bs = con(EL(L, B, r))
ck("B equation: the rest energy enters as pressure -s A^2/K", zero(sp.diff(Bs, s) + N*r**2*A0**2/K))
ck("P equation holds neither s nor F", not EL(L, p, r).has(s) and not EL(L, p, r).has(F))
# P equation without stiffness, weak field
pe = con(EL(sum(v for k, v in P.items() if k != 'stiffness'), p, r))
ck("P equation at l = 0: |A_a| = A x/(1-x), the adopted law", zero(pe - (sq/B**2)*(N.diff(r)/N - B*A0*wp.subs(A, A0))))

print("== 2. Weights under g -> T^2 g (r -> T r), clock T, P_r fixed, A -> A/T, F -> T^3 F (radial density: T^2)")
# in areal gauge r is rescaled: r = T R.  The density per dr then carries one power less, F^r r^0: total T^2
R = sp.Symbol('R', positive=True)
N1, B1, p1, A1, F1 = [sp.Function(n)(R) for n in 'NBpAF']
new = parts(N1, B1, p1, A1/T, T**2*F1, T*R, lambda e: sp.diff(e, R)/T)   # per dr
old = parts(N1, B1, p1, A1, F1, R, lambda e: sp.diff(e, R))
# action = Int dt dr L ; dt, dr -> T each, so T^2 * L_new must be T^2 * L_old.
# P_r fixed is wrong in areal gauge with r rescaled: P_r dr is weight 0, so P_r -> P_r/T
new = parts(N1, B1, p1/T, A1/T, T**2*F1, T*R, lambda e: sp.diff(e, R)/T)
for k in old:
    ck("weight 2: " + k, zero(new[k] - old[k]))
G2 = sp.Symbol('B2')
print("   a second constant field B2 of weight -2 with term -B2 sqrt(-g): weight 4-2 = 2, ALLOWED by the symmetry")
print("   point masses: -M Int ds has weight 1, needs M -> T M, that is M = number/(K A)")

print("== 3. Expanding, even space: N(t), a(t), clock tau(t), A(t), F^t(t)")
n, a, ta, A, F = [sp.Function(z)(t) for z in ('n', 'a', 'tau', 'A', 'F')]
Q = ta.diff(t)/n
L = -6*a*a.diff(t)**2/n/(4*K) + n*a**3*(m**2*A**2*(Q - 1)**2/(2*K) - A**2*s/K) + A*F.diff(t)
ck("F equation is dA/dt = 0", zero(EL(L, F, t) + A.diff(t)))
con = lambda e: e.subs(A, A0).doit().subs(n, 1).doit()
H = a.diff(t)/a; Q1 = ta.diff(t)
ck("3 H^2 = 2 s A^2 + m^2 A^2 (Q^2 - 1)", zero(con(EL(L, n, t))*2*K/a**3 - (3*H**2 - 2*s*A0**2 - m**2*A0**2*(Q1**2 - 1))))
pr = con(EL(L, a, t))/(3*a**2)
ck("pressure of the vacuum is -s A^2/K, so w = -1", zero(sp.diff(pr, s) + A0**2/K))
hh = sp.sqrt(sp.Rational(2, 3)*s)*A0
ds = {a: sp.exp(hh*t), ta: t}
ck("empty space with H^2 = 2 s A^2/3 solves the equation for a", zero(con(EL(L, a, t)).subs(ds)))
divF = sp.simplify(-sp.diff(L, A).subs(A, A0).subs(F.diff(t), 0).subs(n, 1).subs(ds).doit())
ck("flux there: dF/dt = 2 s A a^3/K, solvable for every s", zero(divF - 2*s*A0/K*sp.exp(3*hh*t)))
onshell = (12*hh**2/(4*K) - s*A0**2/K)*sp.exp(3*hh*t) + A0*divF
ck("on shell L = (3/2) A div F (weight identity), true for every s", zero(onshell - sp.Rational(3, 2)*A0*divF))
ck("no second derivative or kinetic term of A: no new wave", not L.has(sp.Derivative(A, t)))

print("== 4. Repair with 1/K = A^2/eta (hbar = c = 1), everything weight 0")
eta = sp.Symbol('eta', positive=True)
L4 = L.subs(K, eta/A**2).doit()
ck("A still constant", zero(EL(L4, F, t) + A.diff(t)))
ck("form at constant A is the old one with K = eta/A^2", zero(L4.subs(A, A0).doit() - L.subs(A, A0).doit().subs(K, eta/A0**2)))

print("== 5. Numbers, SI. Footings never pooled")
c0, G, hb, Mpc = 299792458.0, 6.67430e-11, 1.054571817e-34, 3.0856775815e22
pi = float(sp.pi); K0 = 4*pi*G; rDE = 5.25e-10
eV = 1.602176634e-19
for foot, a0, Ls, fr in (("canonical", 9.3603e-11, 21.7e-6, 1.0), ("alt", 1.1312e-10, 22.9e-6, 0.685)):
    LA = c0**2/a0; u = a0**2/K0
    print(f" [{foot}] c^2/a0 = {LA:.4e} m = {LA/Mpc/1e3:.2f} Gpc; a0^2/K = {u:.4e} J/m^3")
    print(f"   m = mu_K c^2/a0 = {1e9*LA/Mpc:.3e} at mu_K = 1e9/Mpc; 1/mu_K = {Mpc/1e9:.3e} m; l = L* a0/c^2 = {Ls*Mpc/LA:.3e}; m l = {1e9*Ls:.3e}")
    print(f"   beta = b K/a0^2 with the adopted b = rho_DE c^2: {rDE/u:.1f} (this is s under another name, = 4 pi f/kappa^2)")
    print(f"   eta = hbar K a0^2/c^7 = {hb*K0*a0**2/c0**7:.2e}")
    for nm, mm in (("electron", 0.51099895e6), ("proton", 938.272e6), ("neutrino 0.05 eV", 0.05)):
        E = mm*eV; rv = E**4/(hb*c0)**3
        print(f"   {nm}: M c^3/(hbar a0) = {E*c0/(hb*a0):.2e}; K G-free number M K a0/c^4 = {E/c0**2*K0*a0/c0**4:.2e}; m^4 vacuum adds to s: {rv/u:.1e}, with 1/(64 pi^2): {rv/u/64/pi**2:.1e}")
print("RESULT", "all pass" if not bad else f"{len(bad)} failed: {bad}")
sys.exit(1 if bad else 0)
