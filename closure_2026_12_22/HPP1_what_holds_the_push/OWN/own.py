"""HPP1 route OWN: which displacement in form B's action can hold a0? Units c = 1, K = 4 pi G.
OWN_MUTATE=1 is the altered copy (must exit 1): the law's own share is taken with the wrong sign and the
single balance constant is claimed to give a squared energy."""
import os, sys, math
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
MUT = os.environ.get("OWN_MUTATE") == "1"
bad = []
def ck(name, ok, extra=""):
    print(("PASS " if ok else "FAIL ") + name + (f"   [{extra}]" if extra else ""))
    if not ok: bad.append(name)
z0 = lambda e: sp.simplify(sp.expand(e)) == 0
OM, ZF = 0.315, 2.0                                    # flat background; size ratio at z = 1

print("== 1. Displacements: value at z = 1 over today, energy near rest")
E2 = lambda a: OM/a**3 + 1 - OM
R_ = lambda a: OM/a**3 + 4*(1 - OM)
rows = [("clock running ahead, Q - 1", ZF**3, "linear, mu_K^2(Q-1)/K"),
        ("curvature of space (constant of integration), pull ~ sqrt(k)/a", ZF, "square, as 1/a^2"),
        ("slicing's mean curvature 3H", math.sqrt(E2(.5)), "square, but follows matter too"),
        ("four-curvature R", R_(.5)/R_(1), "linear"),
        ("swinging push at fixed balance", ZF**1.5, "square"),
        ("clock with its minimum at rate 0", ZF**3, "square, thins as 1/a^6"),
        ("P in even space", float('nan'), "zero: w'(x) = |A| = 0"),
        ("constant of integration A", 1.0, "square"), ("ordinary four-form", 1.0, "square"), ("one balance constant mu", 1.0, "linear")]
for n, v, e in rows: print(f"   {n:66s} {v:6.2f}   {'holds' if abs(v-1) < .2 else 'no'}   {e}")
Q, Qs, m, C = sp.symbols('Q Q_s m C', positive=True)
p = sp.Function('p')
rho = Q*p(Q).diff(Q) - p(Q)
ck("clock: d rho/dQ = Q p''(Q), so at a minimum at rate Q_s > 0 the energy is linear in the excess", z0(rho.diff(Q) - Q*p(Q).diff(Q, 2)))

print("== 2. a0 tied to the clock's own rate: A = alpha (Q - Q_b)")
K, s, al, d, u = sp.symbols('K s alpha d u', positive=True)
pp = (m**2*u**2/2 - s*al**2*(u + d)**2)/K             # u = Q - 1, d = 1 - Q_b
us = sp.solve(pp.diff(u), u)[0]
ck("rest rate moves to u = 2 s alpha^2 d/(m^2 - 2 s alpha^2); A there is fixed by alpha and d, two coefficients", z0(us - 2*s*al**2*d/(m**2 - 2*s*al**2)))
ck("energy at rest = (s A^2/K)(1 - 2 s alpha^2/m^2): square, but A is a constant put in", z0(-pp.subs(u, us) - (s*(al*(us + d))**2/K)*(1 - 2*s*al**2/m**2)))

print("== 3. The balance picture: energy e(q), weight e - mu q, matter constant L0")
q, mu, q0, k, L0, x, dm, e3 = sp.symbols('q mu q0 k Lambda0 x delta_mu e3', real=True)
# general e near its balance q0 with cubic term; balance: e(q0) = mu0 q0, e'(q0) = mu0
mu0 = sp.Symbol('mu0', real=True)
e = mu0*q0 + mu0*(q - q0) + k*(q - q0)**2/2 + e3*(q - q0)**3/6
w_at = lambda q_, mu_: e.subs(q, q_) - mu_*q_
ck("q displaced, mu kept at mu0: weight = k x^2/2 + ..., SQUARE", z0(sp.series(w_at(q0 + x, mu0), x, 0, 3).removeO() - k*x**2/2))
# held by its own equation e'(q) = mu
muh = e.diff(q).subs(q, q0 + x)
lin = sp.series(w_at(q0 + x, muh), x, 0, 2).removeO()
claim = k*x**2/2 if MUT else -k*q0*x
ck("q held by e'(q) = mu (constant of integration): weight = -q0 k x + ..., LINEAR", z0(lin - claim))
F = sp.Function('e')
ck("in general d(weight)/dq = -q e''(q) along the held family", z0((F(q) - q*F(q).diff(q)).diff(q) + q*F(q).diff(q, 2)))
# two constants held
eq = L0 + sp.Symbol('b')*q + k*q**2/2
qb = (mu - sp.Symbol('b'))/k
B = sp.expand(eq.subs(q, qb) - mu*qb)
ck("two held constants (q, mu): weight = B(mu) + (k/2)(q - q_b(mu))^2 exactly", z0(eq - mu*q - B - k*(q - qb)**2/2))
ck("a matter constant L0 enters B only; dB/dmu = -q_b, so mu can absorb it, and nothing makes it do so", z0(B.diff(L0) - 1) and z0(B.diff(mu) + qb))

print("== 4. Static weak field and growing space for the smallest change (A, F) and (B, F2)")
t, r, Kc = sp.symbols('t r K', positive=True)
def EL(L, f, v):
    out = L.diff(f)
    for n in (1, 2):
        dd = f.diff(v, n)
        if L.has(dd): out += (-1)**n*sp.diff(L.diff(dd), v, n)
    return out
w = lambda X: -X - sp.log(1 - X)
ph, P, A, Fl, Bf, F2 = [sp.Function(n)(r) for n in ('phi', 'P', 'A', 'F', 'B', 'F2')]
rb = sp.Function('rho')(r)
# Newton field phi, polarization P (radial), density per dr; vacuum rest energies weigh only at the next order
Ls = r**2*(-ph.diff(r)**2/(2*Kc) - rb*ph + P*ph.diff(r) - A**2/Kc*(w(Kc*P/A) + s) - Bf) + A*Fl.diff(r) + Bf*F2.diff(r)
ck("F and F2 equations: A and B have no gradient", z0(EL(Ls, Fl, r) + A.diff(r)) and z0(EL(Ls, F2, r) + Bf.diff(r)))
g, b, A0 = sp.symbols('g b A0', positive=True)
X = sp.solve(sp.Eq(sp.diff(w(x), x)*A0, g), x)[0]     # P equation: phi' = A w'
ck("P equation: K P/A = g/(A + g)", z0(X - g/(A0 + g)))
ck("field equation: g - K P = b gives g^2 = b (g + A), form B", z0(sp.together(g - A0*X - g**2/(g + A0))))
y = sp.Symbol('y', positive=True)
Dlaw = y + y/(1 + y) - 2*sp.log(1 + y)
rhsA = (EL(Ls.subs(ph.diff(r), 0), A, r) - Fl.diff(r))                 # d_r F = -rhsA
val = -rhsA.subs(P, A*y/((1 + y)*Kc)) *Kc/(A*r**2)
ck("A equation: div F = (A/K)[V - D(y)], V = 2 s, D = y + y/(1+y) - 2 ln(1+y)", z0(sp.simplify(sp.expand_log(val - (2*s - Dlaw), force=True))))
n, a, At, Ft, Bt, F2t, ta = [sp.Function(z)(t) for z in ('n', 'a', 'A', 'F', 'B', 'F2', 'tau')]
mu_ = sp.Symbol('mu_K', positive=True)
Lc = -6*a*a.diff(t)**2/n/(4*Kc) + n*a**3*(mu_**2*(ta.diff(t)/n - 1)**2/(2*Kc) - At**2*s/Kc - Bt) + At*Ft.diff(t) + Bt*F2t.diff(t)
c = {At: A0, Bt: sp.Symbol('B0')}
con = lambda e_: e_.subs(c).doit().subs(n, 1).doit()
H = a.diff(t)/a
ck("growing space: A, B constant; 3H^2/(2K) = s A^2/K + B + clock", z0(EL(Lc, Ft, t) + At.diff(t)) and
   z0(con(EL(Lc, n, t))/a**3 - (3*H**2/(2*Kc) - s*A0**2/Kc - c[Bt] - mu_**2*(ta.diff(t)**2 - 1)/(2*Kc))))
ck("no term with a time derivative of A or B: no new wave", not Lc.has(At.diff(t)) and not Lc.has(Bt.diff(t)))

print("== 5. H3: a0 at a place with pull g over a0 far away. Footings never pooled")
D = lambda yy: yy + yy/(1 + yy) - 2*np.log1p(yy)
sgn = -1 if MUT else 1
def local(G, V):                                       # ordinary four-form or push on a stiffness V: A(1 + D(G/A)/V) = 1
    f = lambda A_: A_*(1 + D(G/A_)/V) - 1
    xs = np.linspace(1e-3, 1.5, 3001); v = np.array([f(z) for z in xs]); i = np.where(v[:-1]*v[1:] < 0)[0]
    return brentq(f, xs[i[-1]], xs[i[-1] + 1]) if len(i) else float('nan')
for foot, share, kms in (("canonical", 1.0, .456), ("alt", .685, .377)):
    for tag, kap in (("1/2", .5), ("measured", kms)):
        V = 8*math.pi*share/kap**2
        vals = [(G, local(G, V)) for G in (.01, .1, 1, 3, 10, 30)]
        lim = brentq(lambda G: local(G, V) - .95, .5, 40)
        print(f" [{foot}, kappa {tag}] V = {V:.1f}; constant of integration: change 0 at every pull; four-form: " +
              ", ".join(f"{G:g}: {100*(v-1):.2f}%" for G, v in vals) + f"; 5% passed at g = {lim:.1f} a0")
        ck(f"four-form loses more than 5 per cent at 30 a0 ({foot}, {tag})", vals[-1][1] < .95)
        lo = vals[2][1]; ck("   first order at g = a0: -D(1)/V", abs((1 - lo) - sgn*D(1.)/V) < 2e-5, f"{1-lo:.5f}")

print("== 6. The holder made soft: F gets an energy, which gives A a gradient term (zeta/2K)(dA)^2/A0^2")
def run(zeta):
    X = 1.0
    for _ in range(25):
        M2 = 3*(1 - OM)*X/zeta
        def rhs(N, Y):
            al_, v = Y; a_ = math.exp(N); h = math.sqrt(OM/a_**3 + (1 - OM)*X*(al_**2 + v*v/M2))
            return [v/h, -3*v - M2*al_/h, 1/h]
        S = solve_ivp(lambda N, Y: rhs(N, Y[:2]), (-4, 0), [1, 0, 0], rtol=1e-7, atol=1e-9, dense_output=True)
        en = S.y[0, -1]**2 + S.y[1, -1]**2/M2
        if abs(X*en - 1) < 1e-6: break
        X = .5*X + .5/en
    N = np.linspace(-math.log(2), 0, 400); Y = S.sol(N); KE = Y[1]**2/M2; PE = Y[0]**2
    wv = (KE - PE)/(KE + PE); return Y[0][0]/Y[0][-1], np.sum(.5*(wv[1:] + wv[:-1])*np.diff(Y[2]))/(Y[2][-1] - Y[2][0])
def soft_shift(zeta, share, kap):                      # largest shift in a galaxy, exponential-like ball 6e10 Msun, 3 kpc, to 300 kpc
    G_, Ms, kpc, c_ = 6.6743e-11, 1.989e30, 3.0857e19, 2.998e8
    a0 = kap*(1.8721e-10 if share == 1 else 2.2624e-10); rr = np.geomspace(.01, 300, 4000)*kpc
    M = 6e10*Ms*(1 - np.exp(-rr/(3*kpc))*(1 + rr/(3*kpc) + .5*(rr/(3*kpc))**2)); bb = G_*M/rr**2
    gg = bb/2 + np.sqrt(bb**2/4 + bb*a0); q_ = rr**2*D(gg/a0)
    I = np.concatenate([[0], np.cumsum(.5*(q_[1:] + q_[:-1])*np.diff(rr))]); f_ = I/rr**2
    return (a0/c_**2)**2/zeta*np.sum(.5*(f_[1:] + f_[:-1])*np.diff(rr))
for ze in (1, 3, 10, 100):
    r1, wa = run(ze); print(f"   zeta = {ze:4g}: a0(z=1)/a0 = {r1:.3f}, mean w = {wa:.3f}, shift inside a galaxy {soft_shift(ze, 1, .5):.1e} / {soft_shift(ze, .685, .5):.1e}")
zc = brentq(lambda z: run(z)[0] - 1.2, .8, 20, xtol=1e-3); zw = brentq(lambda z: run(z)[1] + .9, .8, 20, xtol=1e-3)
print(f"   H1 needs zeta > {zc:.2f} (drift) and > {zw:.2f} (w). Infinite zeta is the rigid constant")
ck("soft holder: galaxies do not move it", soft_shift(zc, 1, .5) < 1e-6)

print("== 7. Matter's vacuum energy against the held balance")
G_, c_, hb, eV = 6.6743e-11, 2.99792458e8, 1.054571817e-34, 1.602176634e-19
for foot, a0, V in (("canonical", 9.3603e-11, 32*math.pi), ("alt", 1.1312e-10, 32*math.pi*.685)):
    ev = V*a0**2/(8*math.pi*G_)
    print(f" [{foot}] push energy {ev:.2e} J/m^3; steps at (0.15 GeV)^4 and (100 GeV)^4: " + ", ".join(f"{(E*1e9*eV)**4/(hb*c_)**3/ev:.1e} times it" for E in (.15, 100)))
print("   the law's own share of the A equation is at most 0.0065 (TIE1 P2F, case C), so for V near 100 the flux gain carries all but 1e-4 of V")
print("RESULT", "all pass" if not bad else f"{len(bad)} failed: {bad}"); sys.exit(1 if bad else 0)
