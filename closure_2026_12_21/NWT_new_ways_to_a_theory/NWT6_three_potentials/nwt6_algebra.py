#!/usr/bin/env python3
"""NWT6 P1 and P3 by computer algebra, for a GENERAL function F(x, y, z), x = a.a, y = b.b, z = 2 a.b.
Uniform state a = (0,0,A), b = (0,0,B) that solves the isolated law. A density wave along k = (sin, 0, cos): da = k, db = q k, phi response T."""
import sympy as sp, sys, os
OUT = []; bad = 0
def P(s): print(s); OUT.append(s)
def chk(n, e):
    global bad; ok = sp.simplify(e) == 0; bad += (not ok); P(f"{'PASS' if ok else 'FAIL'} {n}")
A, B, s, c, q = sp.symbols("A B s c q", positive=True)
X, Y, Z = sp.symbols("X Y Z"); mon = [(i, j, k) for i in range(3) for j in range(3) for k in range(3) if 0 < i + j + k <= 2]
co = {m: sp.Symbol("f%d%d%d" % m) for m in mon}                        # general 2-jet of F at the uniform state
x0, y0, z0 = A**2, B**2, 2*A*B
F = sum(co[m]*(X-x0)**m[0]*(Y-y0)**m[1]*(Z-z0)**m[2]/(sp.factorial(m[0])*sp.factorial(m[1])*sp.factorial(m[2])) for m in mon)
a1, a3, b1, b3 = sp.symbols("a1 a3 b1 b3"); sub = {X: a1**2+a3**2, Y: b1**2+b3**2, Z: 2*(a1*b1+a3*b3)}; H = F.subs(sub, simultaneous=True); at = {a1: 0, a3: A, b1: 0, b3: B}
v = [a1, a3, b1, b3]; hes = sp.hessian(H, v).subs(at)/2; Fx, Fy, Fz = co[(1,0,0)], co[(0,1,0)], co[(0,0,1)]
fb0 = (sp.diff(H, b3)/2).subs(at); V0 = (sp.diff(H, a3)/2).subs(at)      # b equation of the round body: fb0 = 0 ; V0 = nu A
sol = {Fz: sp.solve(fb0, Fz)[0]}; nu = sp.simplify((V0/A).subs(sol))
k = sp.Matrix([s, c]); Haa, Hab, Hbb = hes[:2, :2], hes[:2, 2:], hes[2:, 2:]
aa, ab, bb = [(k.T*M*k)[0].subs(sol) for M in (Haa, Hab, Hbb)]; T = sp.simplify(aa - ab**2/bb)      # div(dF/db) = 0 fixes q = -ab/bb
chk("T at 90 degrees to the field equals nu, for every F", T.subs({s: 1, c: 0}) - nu)
# isolated law: db/da along the round branch, then d(nu a)/da
dq = -(hes[1, 3]/hes[3, 3]); par = (hes[1, 1] + hes[1, 3]*dq).subs(sol); chk("T along the field equals d(nu a)/da, for every F", T.subs({s: 0, c: 1}) - par)
P("     nu = " + str(nu) + "   (F_y, F_x: first derivatives of F)")
# w = xy - z^2/4 changes the middle angles only
lam = sp.Symbol("lam"); Hw = H + lam*((X*Y-Z**2/4).subs(sub, simultaneous=True)); hw = sp.hessian(Hw, v).subs(at)/2
aw, abw, bw = [(k.T*M*k)[0].subs(sol) for M in (hw[:2, :2], hw[:2, 2:], hw[2:, 2:])]; Tw = aw - abw**2/bw
chk("adding lam w leaves T at 0 degrees", (Tw - T).subs({s: 0, c: 1})); chk("adding lam w leaves T at 90 degrees", (Tw - T).subs({s: 1, c: 0}))
num = {A: 1, B: 1, Fx: 1, Fy: 1, co[(2,0,0)]: sp.Rational(1,10), co[(0,2,0)]: sp.Rational(1,5), co[(0,0,2)]: sp.Rational(1,7), co[(1,1,0)]: 0, co[(1,0,1)]: sp.Rational(1,9), co[(0,1,1)]: 0, s: sp.Rational(3,5), c: sp.Rational(4,5)}
d = sp.simplify((Tw - T).subs(num)); P(f"     at 37 degrees, a numerical member: change with lam = 1 is {sp.nsimplify(d.subs(lam,1))}"); bad += (d.subs(lam, 1) == 0)
# the subclass used: T = nu (1 + L c^2) - sigma beta^2 n^2 s^2 c^2
be, n, sg, Q1, L = sp.symbols("beta n sigma nu L"); J = lambda u: sp.Matrix([be*u[0], be*(1+n)*u[1]]); Jk = J(k); tr = Jk - k*(k.T*Jk)[0]
chk("subclass: k.J.(transverse part of J k) = beta^2 n^2 s^2 c^2", sp.expand(((J(k).T*tr)[0] - be**2*n**2*s**2*c**2)).subs(s, sp.sqrt(1-c**2)))
# the whole subclass from the general formula: F = Q(x) + sigma |b - beta(|a|) a|^2, nu = Q', sign of the angle term
import sympy; Qf, bf = sp.Function("Qf"), sp.Function("bf"); r_ = sp.sqrt(a1**2+a3**2); H2 = 2*Qf(r_) + sg*((b1-bf(r_)*a1)**2+(b3-bf(r_)*a3)**2)    # nu A = Qf'(A)
at2 = {a1: 0, a3: A, b1: 0, b3: bf(A)*A}; h2 = (sp.hessian(H2, v)/2).subs(at2).doit(); g2_ = [(k.T*M*k)[0] for M in (h2[:2,:2], h2[:2,2:], h2[2:,2:])]
T2 = g2_[0]-g2_[1]**2/g2_[2]; N_ = sp.diff(Qf(A), A)/A; want = N_*s**2 + sp.diff(Qf(A), A, 2)*c**2 + sg*(A*sp.diff(bf(A), A))**2*s**2*c**2
chk("subclass: T = nu s^2 + (nu a)' c^2 + sigma (a beta')^2 s^2 c^2 (plus sign)", sp.simplify((T2-want).subs(s, sp.sqrt(1-c**2)).doit()))
# P3: gradient matrix of (phi, psi, chi)
p, u, w = sp.symbols("p u w", real=True); K = sp.Matrix([[0, 1, 0], [1, p, u], [0, u, w]]); t = sp.Symbol("t")
v1, v2 = sp.Matrix([t, 1, 0]), sp.Matrix([-t, 1, 0]); e1, e2 = sp.expand((v1.T*K*v1)[0]), sp.expand((v2.T*K*v2)[0]); chk("P3: quadratic form on (t,1,0) is 2t + p and on (-t,1,0) is p - 2t: both signs for t > |p|", (e1 - (2*t+p))**2 + (e2 - (p-2*t))**2)
P(f"{bad} FAIL"); open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "nwt6_algebra.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if bad else 0)
