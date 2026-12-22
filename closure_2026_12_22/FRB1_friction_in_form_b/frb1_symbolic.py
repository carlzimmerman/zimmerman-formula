#!/usr/bin/env python3
"""FRB1, symbolic: what the action's weak-field equations say about held charge and a light mass moving through it (sympy, exact).
Action (weak field; V3_FULL_PICTURE section 2, HSF1 section 3):  Xi = phi - d_t s + |grad s|^2/2,  v = -grad s,
  L = (a0^2/4 pi G)[u - ln(1+u)] + mu^2 Xi^2/(8 pi G) - |grad phi|^2/(8 pi G) - rho_b phi,   u = |grad Xi|/a0.
(The mass term's sign gives the hold equation 4 pi G rho = div(c grad Xi) - mu^2 Xi of V3_FULL_PICTURE.)
--planted: the push of the clock on its charge turned round.   Adopts nothing."""
import sys, os
import sympy as sp
PL = "--planted" in sys.argv; out = []; ok = []
def P(*a): print(*a); out.append(" ".join(map(str, a)))
def T(name, cond): ok.append(bool(cond)); P(("PASS " if cond else "FAIL ") + name)
G, a0, k, w, r0, V, M, mu, eps = sp.symbols("G a0 k omega rho0 V M mu epsilon", positive=True); x, y, z, t = sp.symbols("x y z t", real=True); K = 4 * sp.pi * G; X = (x, y, z)
# 1. field equations from the action, by varying phi and s (one space direction and time; the vector form of c is checked in 3 and the stress in 2)
ph, s = sp.Function("phi")(x, t), sp.Function("s")(x, t); rb = sp.Function("rb")(x, t); Z = sp.Function("Z")(x, t); q0, q1, p0, p1, s1, st_ = sp.symbols("q0 q1 p0 p1 s1 s_t", real=True)
U = lambda g2, xi: (a0 ** 2 * (sp.sqrt(g2) / a0 - sp.log(1 + sp.sqrt(g2) / a0)) + mu ** 2 * xi ** 2 / 2) / K                       # L = U(grad Xi, Xi) - |grad phi|^2/(8 pi G) - rho_b phi
T("dU/d(grad Xi) = c grad Xi/(4 pi G) with c = 1/(1 + |grad Xi|/a0)", sp.simplify(sp.diff(U(q1 ** 2, q0), q1).subs(q1, a0 * eps) - a0 * eps / (1 + eps) / K) == 0)
flux_ = lambda Xi: Xi.diff(x) / (1 + Xi.diff(x) / a0) / K                                              # for a pull of positive sign
rho_ = lambda Xi: flux_(Xi).diff(x) - mu ** 2 * Xi / K
ep = sp.Symbol("ep"); et = sp.Function("et")(x, t); Xf = lambda ph, s: ph - s.diff(t) + s.diff(x) ** 2 / 2
Ld = lambda ph, s: U(Xf(ph, s).diff(x) ** 2, Xf(ph, s)).subs(sp.sqrt(Xf(ph, s).diff(x) ** 2), Xf(ph, s).diff(x)) - ph.diff(x) ** 2 / (2 * K) - rb * ph
X0 = Xf(ph, s); d1 = sp.diff(Ld(ph + ep * et, s), ep).subs(ep, 0).doit(); w1 = flux_(X0) * et.diff(x) + mu ** 2 * X0 * et / K - ph.diff(x) * et.diff(x) / K - rb * et
T("varying phi: Poisson, lap phi = 4 pi G (rho_b + rho), with 4 pi G rho = div(c grad Xi) - mu^2 Xi", sp.simplify(d1 - w1) == 0)
dX = sp.diff(Xf(ph, s + ep * et), ep).subs(ep, 0).doit(); d2 = sp.diff(Ld(ph, s + ep * et), ep).subs(ep, 0).doit(); w2 = flux_(X0) * dX.diff(x) + mu ** 2 * X0 * dX / K
T("varying s: weight -rho on (-d_t + grad s.grad) of the test function, so d_t rho + div(rho v) = 0 with v = -grad s", sp.simplify(d2 - w2) == 0 and sp.simplify(dX - (-et.diff(t) + s.diff(x) * et.diff(x))) == 0)
v_ = -s.diff(x); T("the charge is pushed by grad Xi - grad phi (identity from Xi's definition)", sp.simplify(v_.diff(t) + v_ * v_.diff(x) - (X0 - ph).diff(x)) == 0)
# 2. momentum: the clock's push on its own charge is a pure divergence (three dimensions, exact at rational points)
Xi = x ** 2 + 2 * y * z + x * y * z + 3 * x + z ** 3 / 5 + y; g2 = sum(Xi.diff(q) ** 2 for q in X); u = sp.sqrt(g2) / a0; c = 1 / (1 + u); rho = (sum(sp.diff(c * Xi.diff(q), q) for q in X) - mu ** 2 * Xi) / K; good = True
for i in range(3):
    st = sum(sp.diff(c * Xi.diff(X[i]) * Xi.diff(X[j]) - ((a0 ** 2 * (u - sp.log(1 + u)) + mu ** 2 * Xi ** 2 / 2) if i == j else 0), X[j]) for j in range(3)) / K
    for p in ((1, 2, 3), (-1, 1, 2), (2, -1, 1)): good &= abs(complex((rho * Xi.diff(X[i]) - st).subs(dict(zip(X, [sp.Rational(q, 5) for q in p]))).subs({G: 1, a0: sp.Rational(7, 5), mu: sp.Rational(4, 5)}).evalf(25))) < 1e-15
T("rho grad Xi is the divergence of a stress for every mu: the field keeps no momentum, what the cluster loses is found in stars and charge", good)
# 3. small disturbances of held charge at rest, pull g0 along x, wavevector at angle th
th, g0 = sp.symbols("theta g0", positive=True); u0 = g0 / a0; cp, cl = 1 / (1 + u0), 1 / (1 + u0) ** 2
gx, gy = sp.symbols("gx gy"); Fl = lambda a, b: sp.Matrix([a, b]) / (1 + sp.sqrt(a ** 2 + b ** 2) / a0); Jc = Fl(gx, gy).jacobian([gx, gy]).subs({gx: g0, gy: 0}); T("stiffness of the hold equation: 1/(1+x)^2 along the pull, 1/(1+x) across", sp.simplify(Jc[0, 0] - cl) == 0 and sp.simplify(Jc[1, 1] - cp) == 0)
ct = cl * sp.cos(th) ** 2 + cp * sp.sin(th) ** 2; d, src = sp.symbols("d src"); Xi1, ph1 = -K * d / (k ** 2 * ct + mu ** 2), -K * (d + src) / k ** 2; sg = -1 if PL else 1
eq = -w ** 2 * d - r0 * k ** 2 * (sg * Xi1 - ph1); D = sp.solve(eq, d)[0] / src; W2 = K * r0; w02 = W2 * (1 / (ct + mu ** 2 / k ** 2) - 1)
T("answer of held charge: d/src = 4 pi G rho0/(w0^2 - omega^2), w0^2 = 4 pi G rho0 (M - 1), M = 1/(c + mu^2/k^2)", sp.simplify(D - W2 / (w02 - w ** 2)) == 0)
st = sp.simplify((1 + D).subs(w, 0).subs(mu, 0)); mue = 1 - ct; T("static limit: total pull = pull/(1 - c), the law's own kernel: x(2+x)/(1+x)^2 along, x/(1+x) across", sp.simplify(st - 1 / mue) == 0 and sp.simplify(mue.subs(th, 0) - u0 * (2 + u0) / (1 + u0) ** 2) == 0 and sp.simplify(mue.subs(th, sp.pi / 2) - u0 / (1 + u0)) == 0)
P("   so M - 1 is x across and x(2+x) along the pull; no k in it: the charge swings at one frequency for all sizes")
T("stiff clock (mu to infinity, the adopted value): w0^2 = -4 pi G rho0, plain cold matter falling under its own gravity, nothing holds it up", sp.simplify(sp.limit(w02, mu, sp.oo) + W2) == 0)
fr = sp.limit(D * w ** 2, w, sp.oo); T("fast limit: d/src = -4 pi G rho0/omega^2, free cold matter at rest (sum rule: the total strength is the charge's own mass)", sp.simplify(fr + W2) == 0)
# 4. straight-line friction: F = (G M^2/2 pi^2) int k dk dOmega cos(al) Im R; Im D = (pi/2)(W^2/w0)[delta(w-w0) - delta(w+w0)]
cc, om0, kmin, kmax = sp.symbols("c0 omega0 k1 k2", positive=True); W = sp.symbols("W", positive=True)
ang = 2 * sp.pi * 2 * (om0 / (k * V)) * (sp.pi / 2) * (W ** 2 / om0) / (k * V)                       # both signs of cos al, delta(k V c - w0) = delta(c - w0/kV)/(kV)
F = sp.integrate(sp.expand(G * M ** 2 / (2 * sp.pi ** 2) * k * ang), (k, kmin, kmax)); T("straight line: F = 4 pi G^2 M^2 rho0 ln(k2/k1)/V^2, the friction of cold matter at rest, whatever w0 is, from k > w0/V only", sp.simplify(F.subs(W, sp.sqrt(W2)) - K * G * M ** 2 * r0 * sp.log(kmax / kmin) / V ** 2) == 0)
# 5. who keeps up: in the inner, uniform part and outside
gN, xx = sp.symbols("g_N x", positive=True); P("   weak pull, uniform stars: g^2 = a0 g_N, charge 5/2 of a uniform one: w0^2 over the circular frequency^2 = (5/2)(M-1): 2.5 x across to 5 x along"); P("   weak pull, outside the stars: x across to 2 x along.   Keeping up needs this ratio well above m^2 = 1, 4, 9 ...: x well above 1, but then the pull is hardly extra")
n = sum(ok); P(f"{n} of {len(ok)} pass"); open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "frb1_symbolic_PLANTED.out" if PL else "frb1_symbolic.out"), "w").write("\n".join(out) + "\n"); sys.exit(n != len(ok))
