#!/usr/bin/env python3
"""OVL1 part A: exact statements of the count-once energy U = Fc(|y|) + F(|y| + |u|).  python3 -B ovl1_exact.py [MUTATE] -> ovl1_exact.out ; exit 1 if a check fails.
MUTATE: the lock removed, U = Fc(|y|) + F(|y + u|). Units a0 = 1, 4 pi G = 1 where not said. Information only; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math
import numpy as np, sympy as sp
from scipy.optimize import minimize
MUT = "MUTATE" in sys.argv[1:]; HERE = os.path.dirname(os.path.abspath(__file__)); OUT, BAD = [], []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
P(f"OVL1 exact statements{' MUTATE (lock removed)' if MUT else ''}. Units a0 = 1. Information only; kappa = 1/2 FITTED")
x, a, t, b, c = sp.symbols("x a t b c", positive=True)
F = sp.integrate(t ** 2 / (a + t), (t, 0, x)); Fc = sp.integrate(a * t / (a + t), (t, 0, x))
P("\n== 1. The two energies"); P(f"   F = {sp.simplify(F)};  Fc = {sp.simplify(Fc)}")
check("sum_is_Newton", sp.simplify(F + Fc - x ** 2 / 2) == 0, "F + Fc = x^2/2")
law = b / 2 + sp.sqrt(b ** 2 / 4 + a * b); check("law_inverts", sp.simplify(sp.expand(law ** 2 - b * (a + law))) == 0, "F'(law(b)) = b, law(b) = b/2 + sqrt(b^2/4 + a0 b)")
yl = a * c / (a - c); check("cold_inverts", sp.simplify(a * yl / (a + yl) - c) == 0, "Fc'(a0 c/(a0 - c)) = c")
g = sp.symbols("g", positive=True); pb = a * g / (a + g); bb = g ** 2 / (a + g)          # law(b) = g
check("boundary", sp.simplify(pb + bb - g) == 0 and sp.simplify(a * pb / (a - pb) - g) == 0, "at c = law(b) - b the law-zone pull of the cold part equals law(b) and b + c: the two zones meet, no gap and no overlap")
check("pressure_continuous", sp.simplify((bb * g - F.subs(x, g)) + (pb * g - Fc.subs(x, g)) - g ** 2 / 2) == 0, "the stress b g - F + c g - Fc equals Newton's g^2/2 there, so forces between bodies add to zero across the switch")

P("\n== 2. A1: static weak field of the action (sympy, two dimensions, U kept general)")
X, Zc = sp.symbols("x z", real=True); Phi, Psi, eta = [sp.Function(n)(X, Zc) for n in ("Phi", "Psi", "eta")]; e = sp.symbols("e"); m2, rb, rc, G = sp.symbols("m2 rho_b rho_c G", positive=True); Uf = sp.Function("U")
gr = lambda f: sp.Matrix([sp.diff(f, X), sp.diff(f, Zc)]); lap = lambda f: sp.diff(f, X, 2) + sp.diff(f, Zc, 2)
# N sqrt(h) R3 for N = exp(e Phi), h = exp(-2 e Psi) delta (three dimensions, no dependence on the third): R3 = exp(2 psi)(4 lap psi - 2 |D psi|^2)
L0 = sp.exp(e * Phi - e * Psi) * (4 * e * lap(Psi) - 2 * e ** 2 * gr(Psi).dot(gr(Psi))); L2 = sp.series(L0, e, 0, 3).removeO().coeff(e, 2); L2 = sp.expand(L2 - sp.diff(4 * (Phi - Psi) * sp.diff(Psi, X), X) - sp.diff(4 * (Phi - Psi) * sp.diff(Psi, Zc), Zc))
check("GR_part", sp.simplify(L2 - (2 * gr(Psi).dot(gr(Psi)) - 4 * gr(Phi).dot(gr(Psi)))) == 0, "sqrt(-g) R to second order = 2|D Psi|^2 - 4 D Phi.D Psi, up to a divergence")
yv, uv = gr(Phi) - gr(eta), gr(eta); y_ = sp.sqrt(yv.dot(yv)); u_ = sp.sqrt(uv.dot(uv)); F_ = lambda q: q ** 2 / 2 - a * q + a ** 2 * sp.log(1 + q / a); Fc_ = lambda q: a * q - a ** 2 * sp.log(1 + q / a)
U = Fc_(y_) + (F_(y_ + u_) if not MUT else F_(sp.sqrt((yv + uv).dot(yv + uv)))); Lag = L2 + 2 * gr(Phi).dot(gr(Phi)) - 4 * U - m2 * eta ** 2 - 16 * sp.pi * G * (rb * Phi + rc * (Phi - eta))
def EL(L, f): return sp.diff(L, f) - sum(sp.diff(sp.diff(L, sp.diff(f, s)), s) for s in (X, Zc))
eP = sp.simplify(EL(Lag, Psi)); check("Psi_equals_Phi", sp.simplify(eP - 4 * (lap(Phi) - lap(Psi))) == 0, "variation of Psi: lap Psi = lap Phi, so light and matter feel one potential")
Uy = Fc_(x).diff(x) + F_(x + t).diff(x); Uu = F_(x + t).diff(t); fy = Uy.subs({x: y_, t: u_}); fu = Uu.subs({x: y_, t: u_}); div = lambda v: sp.diff(v[0], X) + sp.diff(v[1], Zc)
e1 = EL(Lag, Phi) + EL(Lag, eta)            # EL(Phi) = 4 lap Psi - 4 lap Phi + 4 div(U_y) - 16 pi G (rho_b + rho_c); at fixed Phi - eta the variation is EL(Phi) + EL(eta); Psi drops out with lap Psi = lap Phi
R1 = EL(Lag, Phi) - 4 * lap(Psi) + 4 * lap(Phi) - (4 * div(fy * yv / y_) - 16 * sp.pi * G * (rb + rc)); R2 = e1 - 4 * lap(Psi) + 4 * lap(Phi) - (4 * div(fu * uv / u_) - 2 * m2 * eta - 16 * sp.pi * G * rb)
rng = np.random.default_rng(1); fs = {Phi: sp.sin(X + 2 * Zc) * 0.7 + 0.3 * X, Psi: sp.cos(X - Zc) * 0.4, eta: 0.5 * sp.cos(1.3 * X + 0.4) * sp.sin(Zc) + 0.2 * Zc}
def num(E): return [abs(float(sp.N(E.subs(fs).doit().subs({X: p, Zc: q, a: 1.3, m2: 0.7, rb: 0.2, rc: 0.9, G: 1.0})))) for p, q in rng.uniform(-1, 1, (4, 2))]
n1, n2 = num(R1), num(R2); check("two_equations", max(n1 + n2) < 1e-10, f"div(U_y y/|y|) = 4 pi G (rho_b + rho_c) and div(U_u u/|u|) = 4 pi G rho_b + (m^2/2) eta: largest residual {max(n1 + n2):.0e} at random points of arbitrary fields")

P("\n== 3. A2: parallel pulls, solved as a minimisation with no zones put in")
Fn = lambda q: q * q / 2 - q + np.log1p(q); Fcn = lambda q: q - np.log1p(q); lawn = lambda q: q / 2 + np.sqrt(q * q / 4 + q)
def solve(b_, c_):
    """minimise U(y, u) - (b + c) y - b u over all y and u on a line"""
    N = b_ + c_; f = lambda v: Fcn(abs(v[0])) + (Fn(abs(v[0]) + abs(v[1])) if not MUT else Fn(abs(v[0] + v[1]))) - N * v[0] - b_ * v[1]; best = None
    for s in ((N, 0.0), (0.1 * N, lawn(b_)), (0.0, lawn(b_))):
        r = minimize(f, s, method="Nelder-Mead", options=dict(xatol=1e-11, fatol=1e-15, maxiter=4000)); best = r if best is None or r.fun < best.fun else best
    return best.x
er = []; ec = []
for b_, c_ in zip(10 ** rng.uniform(-3, 1.2, 60), 10 ** rng.uniform(-3, 1.0, 60)):
    y0, u0 = solve(b_, c_); p = lawn(b_) - b_; er.append(abs((y0 + u0) / max(lawn(b_), b_ + c_) - 1)); ec.append(abs(y0 / ((b_ + c_) if c_ >= p else c_ / (1 - c_)) - 1))
check("max_rule", max(er) < 1e-4, f"ordinary matter feels max(law(b), b + c) in 60 random cases: largest difference {max(er):.0e}"); check("cold_pull", max(ec) < 1e-3, f"cold feels b + c when locked, a0 c/(a0 - c) in the law zone: largest difference {max(ec):.0e}")

P("\n== 4. A3: the rule fixes the energy (parallel pulls)")
P("   W(g_b, g_c), W_1 = b, W_2 = c. Law zone: g_b = law(b) whatever c is, so W_1 = F'(g_b) and W = F(g_b) + H(g_c). Locked: g_b = g_c = g with b + c = g, so W(g, g) = g^2/2. Continuity on the diagonal: H = g^2/2 - F = Fc. Lean: `energy_forced`.")
P("\n== 5. A4: convexity in all directions")
def Uv(p, q): Y, V = np.linalg.norm(p, axis=-1), np.linalg.norm(q, axis=-1); return Fcn(Y) + (Fn(Y + V) if not MUT else Fn(np.linalg.norm(p + q, axis=-1)))
k = 400000; s1, s2 = 10 ** rng.uniform(-3, 1.5, (2, k, 1)); d = lambda s: rng.normal(size=(k, 3)) * s; p1, q1, p2, q2 = d(s1), d(s2), d(s1), d(s2); gap = 0.5 * (Uv(p1, q1) + Uv(p2, q2)) - Uv((p1 + p2) / 2, (q1 + q2) / 2); sc = Uv(p1, q1) + Uv(p2, q2)
check("convex", (gap > -1e-13 * (1 + sc)).all(), f"midpoint test on {k} random pairs in three dimensions: smallest gap {float((gap / sc).min()):.1e} of the energy (reason: |y| and |u| are convex, F and Fc convex and rising)")
P("   Why: F' = x^2/(a0 + x) and Fc' = a0 x/(a0 + x) are positive and rising; |y| and |y| + |u| are convex; so U is convex, and strictly: Fc pins y, then F pins u. The range term adds (m^2/4) eta^2. So a static arrangement has at most one solution.")
P("\n== 6. A5: sign in the lapse equation")
hh = sp.integrate(a * t ** 2 / (a + t) ** 2 / 2, (t, 0, x)); check("h_F", sp.simplify((x * F.diff(x) / 2 - F) - hh) == 0 and sp.simplify((Fc - x * Fc.diff(x) / 2) - hh) == 0, "x F'/2 - F = Fc - x Fc'/2 = h(x) = Int_0^x a0 t^2 / (2 (a0 + t)^2) dt, positive and rising")
P("   The new part of Z is 4 [ (|y| U_y + |u| U_u)/2 - U ] = 4 [ h(|y| + |u|) - h(|y|) ] >= 0, and the flux of the lapse equation is N U_y y/|y|, which rises with y. Same sign as SYN11A: one lapse. Checked on the lattice in ovl1_count.py.")
P("\n== 7. What a wave of matter feels on an even background (T1, sign)")
def hess(yv, uv):
    Y, V = np.linalg.norm(yv), np.linalg.norm(uv); yh, uh = yv / Y, uv / V; X_ = Y + V; F1, F2 = X_ ** 2 / (1 + X_), 1 - 1 / (1 + X_) ** 2; Fc1, Fc2 = Y / (1 + Y), 1 / (1 + Y) ** 2; I = np.eye(3)
    return (Fc2 + F2) * np.outer(yh, yh) + (Fc1 + F1) / Y * (I - np.outer(yh, yh)), F2 * np.outer(yh, uh), F2 * np.outer(uh, uh) + F1 / V * (I - np.outer(uh, uh))
mn, mx = 9e9, 0
for _ in range(20000):
    yv, uv = rng.normal(size=3) * 10 ** rng.uniform(-2, 0.7), rng.normal(size=3) * 10 ** rng.uniform(-2, 0.7); k_ = rng.normal(size=3); k_ /= np.linalg.norm(k_); A_, B_, C_ = hess(yv, uv); H = np.array([[k_ @ A_ @ k_, k_ @ B_ @ k_], [k_ @ B_ @ k_, k_ @ C_ @ k_]]); T = np.array([[1, 1], [1, 0]]); M = T.T @ np.linalg.inv(H) @ T
    f = rng.random(); D = np.diag(np.sqrt([f, 1 - f])); w = np.linalg.eigvalsh(D @ M @ D); mn, mx = min(mn, w[0]), max(mx, w[-1])
check("growth_real", mn > -1e-9, f"growth^2 over 4 pi G rho is real, not negative and the same at every wave number: from {mn:.1e} to {mx:.0f} over 20000 backgrounds (large values are the law's own weak-field pull, W about sqrt(a0/b))")
P(f"\nchecks failed: {BAD}"); open(os.path.join(HERE, f"ovl1_exact{'_MUTATE' if MUT else ''}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
