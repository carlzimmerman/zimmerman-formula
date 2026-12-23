"""SXP1 SIZE: checks for the five ways. c = 1, K = 4 pi G. MUTATE=1 plants one error per part; must exit 1."""
import os, sys, numpy as np, sympy as sp
from scipy.integrate import solve_ivp
MUT = os.environ.get("MUTATE") == "1"; bad = 0
def ck(n, ok):
    global bad; ok = bool(ok); bad += (not ok); print("PASS" if ok else "FAIL", n, flush=True)
s, B, p, A, G = sp.symbols('s B p A G', positive=True)
print("== common tool: s is the cubic coefficient (K = 1)")
z0 = sp.sqrt(s)*p/B
E = (B**2/s)*(sum(z0**n/n for n in range(2, 6))+(1 if MUT else s))       # w(x) = -x-ln(1-x) = sum x^n/n, n >= 2
want = B**2+p**2/2+sp.sqrt(s)*p**3/(3*B)+s*p**4/(4*B**2)
ck("E = B^2 + p^2/2 + sqrt(s) p^3/(3B) + s p^4/(4B^2) + ...", sp.expand(E-want).coeff(p, 0) == 0 and all(sp.simplify(sp.expand(E-want).coeff(p, i)) == 0 for i in range(1, 5)))
print("== way 2: full transform in (P, A). At given x: E/A^2 = w+s, g/A = y, q/A = 2s+2w-xy")
N = 9; X = sp.symbols('X')
wx = sum(X**n/n for n in range(2, N)); yx = sum(X**n for n in range(1, N))
def tr(ex):
    P = sp.Poly(sp.expand(ex), X); return sum(cf*X**mn[0] for mn, cf in P.terms() if mn[0] < N)
def mul(a, b): return tr(sp.expand(a)*sp.expand(b))
def inv(a):                                                      # 1/a, a(0) = 1
    d = sp.expand(1-a); r = 1; t = 1
    for _ in range(N): t = mul(t, d); r += t
    return tr(r)
qx = tr(2*s+2*wx-X*yx)
ck("E* = E at the same point (degree 2 in (P,A))", sp.expand(tr(X*yx+qx-(wx+s))-(wx+s)) == 0)
def defect(sign, cc):                                            # E*(g,q) - (c q)^2 { w(sign g/(c q)) + s }, needs c q(0) = 1
    r = tr(cc*qx); arg = mul(sign*yx, inv(r)); W = 0; t = 1
    for n in range(1, N):
        t = mul(t, arg); W += (t/n if n > 1 else 0)
    return sp.expand(tr(wx+s-mul(mul(r, r), W+s)))
for sign in (-1, 1):
    d = defect(sign, 1/(2*s))
    if MUT and sign < 0: d += X**3
    lead = [(n, sp.factor(d.coeff(X, n))) for n in range(N) if sp.simplify(d.coeff(X, n)) != 0][:3]
    print("  sign", sign, "c = 1/(2s): first orders that fail:", lead)
    if sign < 0: ck("mirror holds through order 5 for EVERY s and fails at order 6 with a coefficient that has no root", lead[0][0] == 6 and not sp.solve(lead[0][1], s))
    else: ck("without mirror it fails at order 3 for every s", lead[0][0] == 3 and not sp.solve(lead[0][1], s))
print("  order 0 needs s = c^2 4 s^2, c = 1/(2s) (up to sign); taking c = 1 by hand gives s = 1/2")
z = np.linspace(1e-4, .999999, 200001)
print("== joint convexity in (P, A): 2(w+s)w'' >= w'^2, i.e. s >= x^2/2 - w;  max of the right side for x > 0:", np.max(z*z/2-(-z-np.log1p(-z))))
ck("least s for joint convexity is 0", np.max(z*z/2-(-z-np.log1p(-z))) < 1e-9)
print("== way 3: four-sphere, V4 = 8 pi^2/(3 H^4), H^2 = 2 s A^2/3")
H = sp.sqrt(2*s*A**2/3); V4 = 8*sp.pi**2/(3*H**4); KK = 4*sp.pi*G
flux = 2*s*A/KK*V4*(2 if MUT else 1); I = -(12*H**2/(4*KK)-s*A**2/KK)*V4; S = sp.pi/(G*H**2)
ck("Euclidean action = -pi/(G H^2) = -(horizon entropy x hbar)", sp.simplify(I+S) == 0); ck("A x flux = 2 pi/(G H^2), no s left", sp.simplify(A*flux/S-2) == 0)
print("== way 4: G carried by a field f, V = lam A^2 f^2 + al f^4 + be A^4")
f, lam, al, be, xi = sp.symbols('f lam al be xi', positive=True)
V = lam*A**2*f**2+al*f**4+be*A**4
ck("steady G needs f V_f = 4 V, i.e. lam A^2 f^2 + 2 be A^4 = 0; al drops out", sp.expand(f*sp.diff(V, f)-4*V+2*lam*A**2*f**2+4*be*A**4) == 0)
u, h = sp.symbols('u h', real=True)                              # al = be = 0: H constant, f ~ exp(u H t), h = lam A^2/H^2
sol = sp.solve([3*xi*(1+2*u)-u**2/2-h, u**2+3*u-12*xi+2*h], [u, h], dict=True)
print("  al = be = 0, H constant, f = exp(u H t):", [(sp.factor(t[u]), sp.factor(t[h])) for t in sol])
bt = sp.Poly(sp.expand(sp.diff(V, f, 2)**2/(32*sp.pi**2)), f, A); bl = bt.coeff_monomial(f**2*A**2)*(2 if MUT else 1)
print("  one loop of f, flat space, dV/dln mu = V_ff^2/(32 pi^2) (hbar = 1): beta_lam =", bl, " beta_al =", bt.coeff_monomial(f**4), " beta_be =", bt.coeff_monomial(A**4))
ck("beta_lam = 3 al lam/(2 pi^2): zero at lam > 0 only for al = 0, and then for every lam", sp.simplify(bl-3*al*lam/(2*sp.pi**2)) == 0)
print("== way 1: law at work at horizon strength, m = 0, Lambda = 1, a = A/sqrt(Lambda) = 1/sqrt(2 s)")
wf = lambda t: np.log1p(t)-t/(1+t) if t > 1e-4 else t*t/2-2*t**3/3
def join(M, a, comp):
    r0 = comp*M
    def sl(m, r):
        y = np.sqrt(1-2*m/r); t = max((m/r**2-r/2)/(a*y), 0)
        for _ in range(60):
            d = (a*t*y-m/r**2+r/2+r*a*a*wf(t))/(a*y+r*a*a*t/(1+t)**2); t = max(t-d, 0)
            if abs(d) < 1e-14*max(t, 1e-30): break
        return t
    def dm(r, m):
        y = np.sqrt(1-2*m/r); t = sl(m, r); Gs = a*y+r*a*a*t/(1+t)**2; Gm = -a*t/(r*y)-1/r**2; Gr = a*t*m/(r*r*y)+2*m/r**3+.5+a*a*wf(t)
        Q = r*r/2+r*r*a*a*wf(t)+y*a*2*r*t/(1+t); b = y*a*r*r/(1+t)**2; return (Q-b*Gr/Gs)/(1+b*Gm/Gs), t
    def charge(r, m):
        d, t = dm(r, m); return (d-r*r/2-r*r*a*a*wf(t))/r**2+a*a*t*t/(1+t)
    if M/r0**2 <= r0/2: return "no pull at the surface"
    if charge(r0, M) <= 0: return "no charge at the surface"
    ev = lambda r, u: charge(r, u[0]); ev.terminal = True
    so = solve_ivp(lambda r, u: [dm(r, u[0])[0]], (r0, 3), [M], events=ev, rtol=1e-9, atol=1e-16, method="LSODA")
    if not len(so.t_events[0]): return "no join"
    rj, mj = so.t_events[0][0], so.y_events[0][0][0]; tj = sl(mj, rj); C = tj/(1+tj)*rj**2; nu = np.sqrt(1-2*mj/rj)
    def out(r, u):
        P = C/r**2; t = P/(1-P); return [a*t, r*r/2+r*r*a*a*wf(t)]
    rr = np.geomspace(rj, 30, 400); o = solve_ivp(out, (rj, 30), [nu, mj], t_eval=rr, rtol=1e-10, atol=1e-14); F = 1-2*o.y[1]/rr
    v2 = o.y[0]**2-F
    return (rj, tj, mj) if v2.min() > -1e-7 else "clock speed^2 negative"
# M is the whole pull at the surface; ONEMU's M is the ordinary part, M x/(1+x), x = M/(r0^2 a)  (first run forgot this and failed: size_first_run.out)
xs = 1e-12/(1e-7**2*30.); J = join(1e-12, 30., 1e5); rr = J[0]/(3e-12*xs/(1+xs))**(1/3)/(1.1 if MUT else 1) if isinstance(J, tuple) else np.nan
print("  deep limit:", J, "r_j/r_0 =", rr); ck("reproduces ONEMU 0.4^(1/3) = 0.737", abs(rr/.4**(1/3)-1) < 5e-3)
ss = [1e-3, 1e-2, .1, .5, 1, 1.5, 3, 4*np.pi, 34.4, 16*np.pi, 59.2, 200, 1e3, 1e5]; res = {}; ng = 16
for comp in ((4, 10, 30) if not MUT else (10,)):
    hi = np.sqrt(2/comp**3); print(f"  body of radius {comp} GM; Newton's own limit (pull zero at the surface) GM sqrt(Lambda) = {hi:.4f}")
    for si in ss:
        a = 1/np.sqrt(2*si); grid = np.geomspace(1e-4, hi*.99999, ng); st = [join(m, a, comp) for m in grid]; okk = [isinstance(j, tuple) for j in st]; Mx = 0; why = st[0]; info = ""
        if any(okk):
            i = max(k for k in range(ng) if okk[k]); Mx = grid[i]; why = "-"; info = f"r_j {st[i][0]:.3f}, pull there {st[i][1]:.3g} a0"
            if i < ng-1:
                u1, u2 = grid[i], grid[i+1]; why = st[i+1]
                for _ in range(10):
                    mm = np.sqrt(u1*u2)
                    if isinstance(join(mm, a, comp), tuple): u1 = mm
                    else: u2 = mm
                Mx = u1
        res[comp, si] = Mx; print(f"   s {si:9.4g}: joins at {sum(okk)}/{ng} masses, no gap {okk == sorted(okk, reverse=True)}, largest {Mx:.4f} = {Mx/hi:.4f} of Newton's; beyond: {why}; {info}", flush=True)
ck("bodies are joined at every s tried", all(v > 1e-4 for v in res.values()))
print("== every value of s and kappa tried (canonical / alt)")
for n, v in [("duality with c = 1", .5), ("H = A (equal temperatures)", 1.5), ("H = 2A", 6), ("H = 2 pi A", 6*np.pi**2), ("rest term A^2/(16 pi G)", .25), ("A^2/(8 pi G), Lambda = A^2", .5), ("A^2/(4 pi G)", 1), ("A^2/G", 4*np.pi), ("cut omega = k at W's own scale k0", 1/(16*np.pi**2)), ("the same, 2 pi k0", np.pi**2), ("the same, 4 pi k0", 16*np.pi**2)]:
    ka = np.sqrt(4*np.pi/v), np.sqrt(4*np.pi*.685/v); print(f"   {n:34s} s {v:9.4g} kappa {ka[0]:.4g} / {ka[1]:.4g}  errors {(ka[0]-.456)/.053:+.1f} / {(ka[1]-.377)/.044:+.1f}")
print("FAILS", bad); sys.exit(1 if bad else 0)
