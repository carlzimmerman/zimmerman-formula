#!/usr/bin/env python3
"""NWT25 exact part (sympy): the static reductions, the logarithm test, the symmetry, the clock-moving members.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Run: python3 nwt25_exact.py [MUTATE]"""
import sys
import sympy as sp
MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"
bad = []
def chk(name, ok, info=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}  {info}")
    if not ok: bad.append(name)
x, k = sp.symbols("x k", positive=True)

print("== 1. the target on a uniform field (x = g/a0, action density in units a0^2)")
F = x**2 - 2*x + 2*sp.log(1 + x)
chk("control 1: F'/(2x) is the law's mu = x/(1+x)", sp.simplify(sp.diff(F, x)/(2*x) - x/(1 + x)) == 0)
if MUT:
    F = sp.apart(x**3/(x + 1), x)          # the look-alike: member A3 with k = 1
dF = sp.together(sp.diff(F, x))
print("  F' =", dF)
def residues(f):
    """a rational f has an algebraic (then rational) integral iff every residue is zero"""
    den = sp.denom(sp.together(f)); return {r: sp.simplify(sp.residue(f, x, r)) for r in sp.roots(den, x)}
X = sp.symbols("x"); res = residues(dF)
print("  residues of F':", res)
has_log = any(v != 0 for v in res.values())
word_a = "NONE IN THE CLASS" if has_log else "ONE FOUND"
print("  T1: the target", "has a logarithm: no algebraic action equals it" if has_log else "is algebraic: a member equals it")
Fm = {"A1": x**3/sp.sqrt(x**2 + k**2), "A2": x*sp.sqrt(x**2 + k**2) - k*x, "A3": x**3/(x + k)}
print("== 2. composite members: low and high field")
for n, f in Fm.items():
    lo = sp.series(f, x, 0, 4).removeO(); c3 = sp.simplify(lo.coeff(x, 3))
    ks = sp.solve(sp.Eq(c3, sp.Rational(2, 3)), k)[0]
    t = sp.symbols("t", positive=True)
    mu = sp.simplify((sp.diff(f, x)/(2*x)).subs(k, ks).subs(x, 1/t)); hi = sp.series(mu, t, 0, 5)
    print(f"  {n}: low field {lo};  k = {ks} a0;  mu at high field (t = a0/g) = {hi}")
    chk(f"{n} starts at the cube and ends at Newton", sp.limit(f/x**2, x, sp.oo) == 1 and all(sp.simplify(lo.coeff(x, j)) == 0 for j in (0, 1, 2)))

print("== 3. geometry of a static slice")
r = sp.symbols("r", positive=True); th, ph = sp.symbols("theta phi")
def geom(h, q):
    hi = h.inv(); n = 3
    G = [[[sp.simplify(sum(hi[i, l]*(sp.diff(h[l, j], q[m]) + sp.diff(h[l, m], q[j]) - sp.diff(h[j, m], q[l])) for l in range(n))/2) for m in range(n)] for j in range(n)] for i in range(n)]
    Ric = sp.zeros(3)
    for j in range(n):
        for m in range(n):
            Ric[j, m] = sp.simplify(sum(sp.diff(G[i][j][m], q[i]) - sp.diff(G[i][j][i], q[m]) + sum(G[i][i][l]*G[l][j][m] - G[i][m][l]*G[l][j][i] for l in range(n)) for i in range(n)))
    return hi, G, Ric, sp.simplify(sum(hi[i, j]*Ric[i, j] for i in range(n) for j in range(n)))
q = (r, th, ph); B = sp.Function("B")(r)
hi, G, Ric, Rs = geom(sp.diag(B, r**2, r**2*sp.sin(th)**2), q)
S = (Ric - sp.diag(B, r**2, r**2*sp.sin(th)**2)*Rs/4).applyfunc(sp.simplify)     # Schouten tensor
def DS(i, j, m): return sp.diff(S[i, j], q[m]) - sum(G[l][m][i]*S[l, j] + G[l][m][j]*S[i, l] for l in range(3))
cot = [sp.simplify(sp.trigsimp(sp.expand(sp.simplify(DS(i, j, m) - DS(i, m, j))))) for i in range(3) for j in range(3) for m in range(j)]
chk("Cotton tensor is zero on every spherical slice", all(c == 0 for c in cot))
# weak field: R at second order in Psi, metric (1 - 2 Psi) delta
e = sp.symbols("epsilon"); X3 = sp.symbols("x1:4"); Ps = sp.Function("Psi")(*X3); Ph = sp.Function("Phi")(*X3)
om = sp.log(1 - 2*e*Ps)/2
lap = lambda f: sum(sp.diff(f, c, 2) for c in X3); dot = lambda f, g: sum(sp.diff(f, c)*sp.diff(g, c) for c in X3)
dens = sp.exp(om)*(1 + e*Ph)*(-4*lap(om) - 2*dot(om, om))                  # sqrt(h) N R3 for h = exp(2 om) delta
s1 = sp.simplify(sp.diff(dens, e).subs(e, 0)); s2 = sp.expand(sp.simplify(sp.diff(dens, e, 2).subs(e, 0)/2))
target = 2*dot(Ps, Ps) - 4*dot(Ph, Ps)
el = lambda L, f: sp.expand(sp.diff(L, f) - sum(sp.diff(sp.diff(L, sp.diff(f, c)), c) for c in X3) + sum(sp.diff(sp.diff(L, sp.diff(f, c, 2)), c, 2) for c in X3))
chk("N sqrt(h) R3: first order is a total derivative (4 Lap Psi)", sp.simplify(s1 - 4*lap(Ps)) == 0)
chk("second order is 2 |dPsi|^2 - 4 dPhi.dPsi up to a total derivative", all(sp.simplify(el(s2 - target, f)) == 0 for f in (Ps, Ph)))
print("  with both potentials equal this is -2 g^2; the term 2 a^2 cancels it exactly, so Newton must come back from something else")

print("== 4. the symmetry h -> W^2 h with N fixed")
x1, x2, x3 = X3
Nl = sp.log(1 + x1 + x2*x3/3 + x1**2*x3/7); W = 1 + x1*x2/5 + x3**2/3 + x2/4; pt = {x1: sp.Rational(1, 3), x2: sp.Rational(1, 2), x3: sp.Rational(1, 5)}
def flat(W):
    """scalars for h = W^2 delta"""
    dW = [sp.diff(W, c) for c in X3]; a = [sp.diff(Nl, c) for c in X3]; am = sp.sqrt(sum(v**2 for v in a))/W
    Rr = -4*lap(sp.log(W))/W**2 - 2*dot(sp.log(W), sp.log(W))/W**2
    box = lambda f: sum(sp.diff(W*sp.diff(f, c), c) for c in X3)/W**3
    return W**3, am, Rr, box, lambda f: dot(f, f)/W**2
def val(f): return sp.N(f.subs(pt), 30)
def I(W):
    s, am, Rr, box, g2 = flat(W)
    return {"abs(a)^3": s*am**3, "abs(a) R - 4 Box abs(a) + 2 (D abs(a))^2/abs(a)": s*(am*Rr - 4*box(am) + 2*g2(am)/am), "a^2": s*am**2, "R": s*Rr, "abs(a) R alone": s*am*Rr}
i0, i1 = I(sp.Integer(1)), I(W); inv = {n: abs(val(i0[n]) - val(i1[n])) < 1e-20 for n in i0}
for n in i0: print(f"  sqrt(h) [{n}]: {'INVARIANT' if inv[n] else 'not invariant'}")
chk("the cube is invariant, Einstein's a^2 and R are not", inv["abs(a)^3"] and not inv["a^2"] and not inv["R"])
chk("a second invariant exists (two more derivatives)", inv["abs(a) R - 4 Box abs(a) + 2 (D abs(a))^2/abs(a)"])
V = sp.symbols("V", positive=True); am = V/r
print("  its size against the cube on a flat curve (N = r^V, V = v^2/c^2):", sp.simplify((2*sp.diff(am, r)**2/am)/am**3), "times the ratio of the two coefficients")
w = sp.symbols("w", positive=True)
wt = {"abs(a)^3": 0, "a^2": 1, "R": 1, "Lambda": 3, "K_ij K^ij - K^2": 3}
print("  weight of sqrt(h) N (term) under a constant stretch, N fixed:", wt)
chk("no Einstein term shares weight 0 with N fixed", all(v != 0 for n, v in wt.items() if n != "abs(a)^3"))
print("  with N -> W^3 N the kinetic term has weight 0 (if its trace part is 1/3), but a_i -> a_i + 3 D_i ln W:")
eps = sp.symbols("eps"); a0v, d = sp.symbols("a0v d", positive=True)
chk("then the cube is not invariant", sp.diff((a0v + 3*eps*d)**3, eps).subs(eps, 0) != 0, "first change 9 a^2 d")

print("== 5. members with the clock moving: eliminate theta at uniform momentum Pi")
a, be, c1, c2, Pi, tc, C, b = sp.symbols("a beta c1 c2 Pi theta_c C b", real=True); T = sp.symbols("theta", real=True)
L = -be*T**2/2 + c1*T*a**3 + c2*T**2*a**4
ts = sp.solve(sp.Eq(sp.diff(L, T), Pi), T)[0]; R0 = sp.simplify((L - Pi*T).subs(T, ts))
chk("N1: reduced action = (Pi - c1 a^3)^2 / (2 (beta - 2 c2 a^4))", sp.simplify(R0 - (Pi - c1*a**3)**2/(2*(be - 2*c2*a**4))) == 0)
print("  low field :", sp.series(R0, a, 0, 5)); print("  high field: R/a^2 ->", sp.limit(R0/a**2, a, sp.oo), " (attraction needs -2, so c2 > 0; no pole then needs beta < 0)")
s_, lam = sp.symbols("s lambda", positive=True)
Lt = -be*T**2/2 - lam*a**3/T; Pt = sp.diff(Lt, T)
th_c, ac = sp.symbols("theta_c a_c", positive=True)
rel = sp.simplify((Pt - Pt.subs(a, 0).subs(T, th_c)).subs(T, s_*th_c)*s_**2/(-be*th_c))
chk("control 3: T1m gives s^3 - s^2 = (const) a^3 (L3K1's twin)", sp.simplify(rel - (s_**3 - s_**2 - lam*a**3/(be*th_c**3))) == 0)
print("== 6. health of every member with the clock moving (TCN1's dispersion at the cancelling value alpha = 2; only beta = -L_thetatheta at a = 0 enters)")
k2, K2 = sp.symbols("k2 K2", positive=True)
om2 = be*k2*(0*k2 - K2)/((4 + 3*be)*(2*k2 + K2)); kin = 2*(4 + 3*be)/be
allbad = True
for v in (sp.Rational(1, 100), sp.Rational(-1, 100), sp.Rational(-2, 1)):
    o = sp.sign(om2.subs({be: v, k2: 1, K2: 1})); g = sp.sign(kin.subs(be, v)); ok = o >= 0 and g > 0; allbad &= not ok
    print(f"  beta = {v}: omega^2 sign {o}, inertia sign {g} -> {'healthy' if ok else 'runaway' if o < 0 else 'ghost'}")
chk("no sign of beta is healthy beside a cold clock (K2 > 0)", allbad)
print("\nword (a), the law, same on both footings:", word_a)
if bad: print("FAILED CHECKS:", bad)
sys.exit(1 if (bad or word_a != "NONE IN THE CLASS") else 0)
