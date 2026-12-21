"""NXI1, added after the criteria (see DEPARTURES.md): what the noise variance is with the covariant subtraction. Natural units, H = 1.
It can only weaken the route: premise P4 reads the variance off a resting clock against the flat vacuum; curved-space theory subtracts a covariant term.
Run: python3 nxi1_covariant.py > nxi1_covariant.out ; control: NXI1_MUTATE=1 leaves out the Van Vleck factor (then the covariant value cannot appear) and must exit 1
"""
import os, sys, mpmath as mp, sympy as sp
MUT = os.environ.get("NXI1_MUTATE") == "1"
mp.mp.dps = 40; bad = 0
def chk(n, ok, d):
    global bad; bad += not ok; print(f"  {'PASS' if ok else 'FAIL'}  {n}: {d}")
print("1. Van Vleck determinant of de Sitter space, straight from the geodesic interval (flat slicing, resting worldline)")
def sigma(p, q):                                   # half the squared geodesic distance, timelike separation: -tau^2/2
    e, x, y, z = p; f, u, v, w = q; Z = 1 + ((e-f)**2 - (x-u)**2 - (y-v)**2 - (z-w)**2)/(2*e*f); return -mp.acosh(Z)**2/2
def vv(tau):
    e, f = -mp.mpf(1), -mp.exp(-tau); h = mp.mpf(10)**-9; M = mp.matrix(4, 4)
    for i in range(4):
        for j in range(4):
            def s(a, b):
                p = [e, 0, 0, 0]; q = [f, 0, 0, 0]; p[i] += a*h; q[j] += b*h; return sigma(p, q)
            M[i, j] = (s(1, 1) - s(1, -1) - s(-1, 1) + s(-1, -1))/(4*h*h)
    return abs(mp.det(M))/(1/(e*e)**2*1/(f*f)**2)
for t in ("0.3", "1", "2"):
    t = mp.mpf(t); a, b = vv(t), (t/mp.sinh(t))**3; chk(f"tau = {mp.nstr(t, 2)}", abs(a/b-1) < 1e-12, f"{mp.nstr(a, 12)} against (tau/sinh tau)^3 = {mp.nstr(b, 12)}")
print("2. The two subtractions at coincidence (x 48 pi^2 / H^2)")
G = lambda t: -1/(16*mp.pi**2*mp.sinh(t/2)**2); flat = lambda t: -1/(4*mp.pi**2*t**2); t = mp.mpf(10)**-8
th, co = [(G(t) - flat(t)*f)*48*mp.pi**2 for f in (1, (t/mp.sinh(t))**mp.mpf(0 if MUT else 1.5))]
chk("less the flat vacuum (premise P4)", abs(th-1) < 1e-12, mp.nstr(th, 12)); chk("less the covariant term", abs(co+2) < 1e-12, mp.nstr(co, 12))
print("3. Any expanding universe, a(t) free: series along a resting worldline")
x, eps, h1, h2, h3 = sp.symbols("x epsilon h1 h2 h3")          # a = 1 + h1 t + h2 t^2/2 + h3 t^3/6
a = lambda u: 1 + h1*u + h2*u**2/2 + h3*u**3/6; u = sp.symbols("u")
de = sp.integrate(sp.series(1/a(u), u, 0, 4).removeO(), (u, 0, x)); g = -1/(4*sp.pi**2*a(x)*de**2); F = sp.series(sp.expand(sp.series(g*x**2, x, 0, 3).removeO()), x, 0, 3).removeO()
c2 = sp.simplify(F.coeff(x, 2)); V = sp.simplify(c2*48*sp.pi**2); R = 6*(h2 + h1**2)
chk("less flat: 2 a''/a - H^2", sp.simplify(V - (2*h2 - h1**2)) == 0, str(V))
cov = sp.simplify(V - 3*h2)                                    # Delta^(1/2) = 1 + R_tt tau^2/12, R_tt = -3 a''/a, times -1/(4 pi^2 tau^2)
chk("less covariant term: -R/6, so the variance is -R/(288 pi^2)", sp.simplify(cov + R/6) == 0, str(cov))
print("   Second method, adiabatic subtraction (order two, mass m sent to 0 at the end; primes are conformal time):")
k, m, A, A1, A2 = sp.symbols("k m a a1 a2", positive=True)     # a, a', a''
w2 = lambda n: sp.integrate(k**2/(k**2 + m**2*A**2)**sp.Rational(n, 2), (k, 0, sp.oo))
sub = (m**2*(A1**2 + A*A2)/4*w2(5) - sp.Rational(5, 8)*m**4*A**2*A1**2*w2(7))/(4*sp.pi**2)/A**2       # second-order term of 1/(2W), over a^2
adi = sp.simplify(-sub); chk("massless conformal field: -a''/(48 pi^2 a^3) = -R/(288 pi^2)", sp.simplify(adi + 6*A2/A**3/(288*sp.pi**2)) == 0, str(adi))
print("4. What this means for the number")
al = sp.symbols("alpha", positive=True); k = sp.simplify(sp.sqrt(9*sp.pi/2*12*al*8*sp.pi/3)); chk("variance alpha R gives kappa = 12 pi sqrt(alpha)", sp.simplify(k - 12*sp.pi*sp.sqrt(al)) == 0, str(k))
chk("kappa = 1/2 needs alpha = 1/(576 pi^2)", sp.simplify(k.subs(al, 1/(576*sp.pi**2)) - sp.Rational(1, 2)) == 0, "the textbook minimal value is alpha = -1/(288 pi^2)")
print("   A term alpha R may always be added to the variance (finite, local, allowed by covariance), so alpha is free. With the minimal value the variance is\n   negative: no Gaussian noise has it, and the law of P1 has no scale at all.")
print(f"\n{bad} checks failed"); sys.exit(bool(bad))
