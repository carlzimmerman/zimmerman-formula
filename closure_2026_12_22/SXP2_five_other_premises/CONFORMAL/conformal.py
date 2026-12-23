"""CONFORMAL (SXP2): checks for RESULT.md. CONFORMAL_MUTATE=1 changes the cube to a fourth power and must fail."""
import os, sys
import sympy as sp
MUT = os.environ.get("CONFORMAL_MUTATE") == "1"
p = 4 if MUT else 3
bad = []
def ok(name, cond, note=""):
    print(("PASS " if cond else "FAIL ") + name + ("  " + note if note else ""))
    if not cond: bad.append(name)
z = lambda e: sp.simplify(e) == 0

print("A. empty expanding space, ds^2 = (-dn^2 + dx^2)/(H n)^2")
n, H, K, a0, k, u = sp.symbols("n H K a0 k u", positive=True)
x = sp.symbols("x1:4", real=True); X = (n,) + x
g = sp.diag(-1, 1, 1, 1) / (H*n)**2
r2 = sum(c*c for c in x)
def killing(V):
    return all(z(sum(V[l]*sp.diff(g[i, j], X[l]) + g[l, j]*sp.diff(V[l], X[i]) + g[i, l]*sp.diff(V[l], X[j])
               for l in range(4))) for i in range(4) for j in range(4))
dil = (n,) + x
sct = [2*x[0]*n, 2*x[0]*x[0] - (r2 - n**2), 2*x[0]*x[1], 2*x[0]*x[2]]
ok("stretch (n and x together) is a symmetry", killing(dil))
ok("stretch of x alone is not", not killing((0,) + x))
ok("special map is a symmetry", killing(sct))
ok("special map tilts a slice of one time", not z(sp.diff(sct[0], x[0])))
w = [e.subs(n, 0) for e in sct[1:]]
d3 = sp.eye(3)
S = sp.Matrix(3, 3, lambda i, j: sp.diff(w[i], x[j]) + sp.diff(w[j], x[i]))
ok("at the far boundary it is conformal", all(z(e) for e in (S - d3*S.trace()/3)))

print("B. weights")
lam = sp.symbols("lam", positive=True)
ok("cube, potential weight 0: sqrt(h)|a|^p unchanged", z(lam**3*lam**(-p) - 1))
ok("Newton's square is not", not z(lam**3*lam**-2 - 1))
ok("|P|^3 with P coupled to the slope is not (P length weight -2)", not z(lam**3*lam**(-6) - 1))
ok("|P|^(3/2) is", z(lam**3*lam**-3 - 1))
f = lambda a, b, c: a*b + sp.sin(c) + a**2
R = r2; y = [c/R for c in x]
phi = f(*x); phi_inv = f(*y)
pt = {x[0]: sp.Rational(7, 10), x[1]: sp.Rational(-4, 10), x[2]: sp.Rational(9, 10)}
G = lambda F: sp.sqrt(sum(sp.diff(F, c)**2 for c in x))
Rv = R.subs(pt); y_pt = {x[i]: pt[x[i]]/Rv for i in range(3)}
lhs = sp.N(G(phi_inv).subs(pt)**p); rhs = sp.N(G(phi).subs(y_pt)**p/Rv**3)
ok("inversion, density of the energy at a point", abs(lhs - rhs) < 1e-10, "%.6f %.6f" % (lhs, rhs))
t = sp.symbols("t", positive=True)
A, rho = sp.symbols("A M", positive=True)   # A scale factor, M = K*mass/(4 pi)
c = sp.symbols("c", positive=True)
gd = sp.sqrt(a0*rho)/(A*t); gn = rho/(A*t)**2
ok("deep potential of a mass at fixed comoving place does not fade", z(sp.diff(A*gd, A)))
ok("Newton's fades as 1/scale factor", z(sp.diff(A*A*gn, A)))

print("C. form B and its pieces, units a0^2/K")
yy = sp.symbols("yy", positive=True)
FB = yy**2/2 - (yy - sp.log(1 + yy))
ok("two squares cancel, cube is left", z(sp.series(FB, yy, 0, 4).removeO() - yy**p/p))
ok("its field law is y^2/(1+y)", z(sp.diff(FB, yy) - yy**2/(1 + yy)))
la, al, ga, s = sp.symbols("la al ga s", positive=True)
I = la*ga**2/al**3
ok("I unchanged when the breaker is rescaled", z(I.subs({la: la*t**3, al: al*t}, simultaneous=True) - I))
ok("I = 8 s/9", z(I.subs({la: s*a0**2/K, al: 1/(2*K), ga: 1/(3*K*a0)}, simultaneous=True) - 8*s/9))

print("D. far boundary")
m = (1 - sp.I*k*n)*sp.exp(sp.I*k*n)
ok("massless wave solves its equation", z(sp.diff(m, n, 2) - 2/n*sp.diff(m, n) + k**2*m))
ser = sp.series(sp.simplify(sp.diff(m, n)/m)/(H*n)**2, n, 0, 1).removeO()
ok("finite part goes as k^3 times the SQUARE of the amplitude, no logarithm", z(ser.coeff(n, 0) - sp.I*k**3/H**2) or z(ser.coeff(n, 0) + sp.I*k**3/H**2), str(sp.expand(ser)))
# law: integral dt of sqrt(h)|a|^p with a = 1/(H n), dt = dn/(H n)
dens = (H*n)**(-3)*(H*n)**p/(H*n)
nc = sp.symbols("nc", positive=True)
L = sp.integrate(dens, (n, nc, 1))
ok("law's action grows as a logarithm", z(L + sp.log(nc)/H), str(L))
ok("moving the cut-off by a factor lam adds a finite cube", z(sp.expand_log(L.subs(nc, lam*nc) - L) + sp.log(lam)/H))

print("E. fused reading")
q = sp.symbols("q", positive=True)
e = sp.series((yy**2 + q**2)**sp.Rational(3, 2)/3, yy, 0, 4).removeO()
ok("first term above rest is a square, no cube", z(e.coeff(yy, 2) - q/2) and z(e.coeff(yy, 3)))
Y = sp.solve(sp.Eq(yy**p/p, sp.Rational(3, 2)*yy**2), yy)
ok("cube at horizon pull: y = 9/2", Y == [sp.Rational(9, 2)], str(Y))
av = sp.integrate(3*t**2*(yy*t)**3/3, (t, 0, 1))
Y2 = sp.solve(sp.Eq(av, sp.Rational(3, 2)*yy**2), yy)
ok("mean over the ball: y = 9", Y2 == [9])
raw = sp.integrate(t**5/(1 - t**2)**sp.Rational(3, 2), (t, 0, 1))   # runs 1 and 2 asked for +oo; sympy gives -oo for a positive integrand
v = 1 - t**2
prim = 1/sp.sqrt(v) + 2*sp.sqrt(v) - v**sp.Rational(3, 2)/3
ok("with the exact static pull it diverges (antiderivative checked, growth as 1/sqrt(2 e) at distance e from the horizon)",
   z(sp.diff(prim, t) - t**5/v**sp.Rational(3, 2)) and all(abs(float(sp.N(prim.subs(t, 1 - e)*sp.sqrt(2*e), 30)) - 1) < 1e-3 for e in (sp.Rational(1, 10**8), sp.Rational(1, 10**12))), "sympy's direct answer: %s" % raw)

print("F. every value; s = (3/2) y^2, y = cH/a0; errors in units of LCK3's")
vals = [("T2, T3 cube at pull cH (y=9/2)", sp.Rational(243, 8)), ("T3 mean over the ball (y=9)", sp.Rational(243, 2)),
        ("T4 1/(3a0) = 1/(2cH) (y=3/2)", sp.Rational(27, 8)), ("T4 no factors (y=1), also Milgrom's c^2 sqrt(Lambda/3)", sp.Rational(3, 2)),
        ("T4 against pi/(G H^2) (y=12 pi^2)", 216*sp.pi**4), ("T4 per thermal turn (y=3/(4 pi))", sp.Rational(27, 32)/sp.pi**2),
        ("T4 per turn against pi/(G H^2) (y=6 pi)", 54*sp.pi**2), ("T5 (g^2+q^2)^(3/2), q=a0", sp.Rational(1, 3)),
        ("T5 (g+q)^3, q=a0/2", sp.Rational(1, 24)), ("literature, y=2 pi, heat not group", 6*sp.pi**2)]
for nme, sv in vals:
    kc = float(sp.sqrt(4*sp.pi/sv)); ka = kc*0.685**0.5
    print("  %-58s s=%10.4g kappa %7.4f / %7.4f  off %+6.1f / %+6.1f  window %s" % (nme, float(sv), kc, ka, (kc-.456)/.053, (ka-.377)/.044, 40 <= float(sv) <= 103))
print("SI: a0^2/K = %.3e / %.3e J/m^3" % tuple(v**2/(4*3.14159265*6.6743e-11) for v in (9.3603e-11, 1.1312e-10)))
print("FAILED: %s" % bad if bad else "ALL PASS"); sys.exit(1 if bad else 0)
