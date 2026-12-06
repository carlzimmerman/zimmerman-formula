"""OCT1 O3 (T2): is the unused vector part (curl P, S's consistent reading; curl P - A x P, the coordinator's) or an
associator of the packaged fields zero on single-stream solutions and non-zero exactly at a fold?

Units K = 1, a0 = 1. Checks:
 (1) the static unscreened law (E2 with F' = 0): K W'(K|P|) P-hat = A has the solution K P = a0 A / (a0 + |A|)
     (sympy), so P is parallel to A and A x P = 0: both readings of the vector part are curl P;
 (2) spherical A = A(r) r-hat: curl P = 0 (X14B K-sym);
 (3) an aspherical single-stream static solution: phi = ln N = (1/2) ln(1 + x^2 + y^2 + z^2/0.81) (an oblate
     cored potential), A = grad phi; the baryon density K rho_b = div(A - K P) is positive at the sample points, and
     curl P != 0 there: the vector part is NON-ZERO on a single-stream solution;
 (4) octonion associator of the packaged fields on (3): P in the first quaternion copy, A in the second (A l),
     curl P in the first: [P, A l, curl P] != 0 at the sample point; non-zero on a single-stream solution;
 (5) planar infall (every vector along x, the K-sym planar class, the fold of the Zel'dovich type): curl P = 0 and every
     associator of fields along one axis vanishes identically, before and at shell crossing: the object cannot switch on
     at a planar fold.
--mutate replaces the law's inversion by K P = A (linear, curl-free on a gradient): check (3) must FAIL (exit 1).
"""
import sys
import sympy as sp
import oct_lib as L

MUT = '--mutate' in sys.argv
C = L.Checks('O3 fold indicator' + (' (MUTATE)' if MUT else ''))

s, Am = sp.symbols('s A', positive=True)  # s = K|P|
Wp = s / (1 - s)                            # K W'(p) at K = a0 = 1: W'(p) = (1/K) p/(1 - p/a0)
sol = sp.solve(sp.Eq(Wp, Am), s)
C.check('law inversion: K|P| = a0 |A| / (a0 + |A|)', len(sol) == 1 and sp.simplify(sol[0] - Am / (1 + Am)) == 0)

x, y, z = sp.symbols('x y z', real=True)
X = (x, y, z)

def KP_of(Avec):
    mag = sp.sqrt(sum(a**2 for a in Avec))
    if MUT:
        return list(Avec)
    return [a / (1 + mag) for a in Avec]

def curl(v):
    return [sp.diff(v[2], y) - sp.diff(v[1], z), sp.diff(v[0], z) - sp.diff(v[2], x), sp.diff(v[1], x) - sp.diff(v[0], y)]

# (2) spherical
r = sp.sqrt(x**2 + y**2 + z**2)
phis = sp.Rational(1, 2) * sp.log(1 + r**2)
As = [sp.diff(phis, v) for v in X]
cs = [sp.simplify(c) for c in curl(KP_of(As))]
C.check('spherical: curl P = 0', all(c == 0 for c in cs))

# (3) aspherical oblate
phi = sp.Rational(1, 2) * sp.log(1 + x**2 + y**2 + z**2 / sp.Rational(81, 100))
A = [sp.diff(phi, v) for v in X]
KP = KP_of(A)
AxP = sp.Matrix(A).cross(sp.Matrix(KP))
C.check('P parallel to A: A x P = 0', all(sp.simplify(c) == 0 for c in AxP))
cv = curl(KP)
rho = sum(sp.diff(A[i] - KP[i], X[i]) for i in range(3))
pts = [(0.5, 0.0, 0.5), (1.0, 0.3, 0.8), (2.0, 1.0, 1.5), (0.2, 0.1, 3.0)]
ok_rho, ok_curl = True, True
for pt in pts:
    sub = dict(zip(X, pt))
    rv = float(rho.subs(sub))
    cvv = [float(c.subs(sub)) for c in cv]
    nc = sum(c * c for c in cvv) ** 0.5
    print(f'   point {pt}: K rho_b = {rv:.4e}, |curl KP| = {nc:.4e}')
    ok_rho &= rv > 0
    ok_curl &= nc > 1e-6
C.check('aspherical solution: K rho_b > 0 at the sample points', ok_rho)
C.check('aspherical single-stream solution: curl P != 0 (vector part non-zero without a fold)', ok_curl)

# (4) associator on the aspherical solution at one point
pt = dict(zip(X, pts[1]))
Pn = [sp.nsimplify(round(float(v.subs(pt)), 6)) for v in KP]
An = [sp.nsimplify(round(float(v.subs(pt)), 6)) for v in A]
Cn = [sp.nsimplify(round(float(v.subs(pt)), 6)) for v in cv]
Pe = (0, *Pn, 0, 0, 0, 0)
Ae = (0, 0, 0, 0, 0, *An)       # second copy: (0, a) = a l
Ce = (0, *Cn, 0, 0, 0, 0)
ass = L.oassoc(Pe, Ae, Ce)
C.check('associator [P, A l, curl P] != 0 on the single-stream aspherical solution', any(abs(float(t)) > 1e-9 for t in ass))

# (5) planar: every field along x, functions of (t, x); before and at shell crossing
t = sp.symbols('t', real=True)
f1, f2, f3 = [sp.Function(n)(t, x) for n in ('f1', 'f2', 'f3')]
Pp = [f1, 0, 0]
Ap = [f2, 0, 0]
cpl = [sp.diff(Pp[2], y) - sp.diff(Pp[1], z), sp.diff(Pp[0], z) - sp.diff(Pp[2], x), sp.diff(Pp[1], x) - sp.diff(Pp[0], y)]
C.check('planar: curl P = 0 identically', all(c == 0 for c in cpl))
e1 = (0, f1, 0, 0, 0, 0, 0, 0)
e5 = (0, 0, 0, 0, 0, f2, 0, 0)
e1b = (0, f3, 0, 0, 0, 0, 0, 0)
sc = (f3, 0, 0, 0, 0, 0, 0, 0)
zero = (0,) * 8
ok = all(L.oassoc(a, b, c) == zero for a in (e1, e5, e1b, sc) for b in (e1, e5, e1b, sc) for c in (e1, e5, e1b, sc))
C.check('planar: every associator of the x-aligned packaged fields vanishes identically (fold or not)', ok)
C.finish()
