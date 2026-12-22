"""NWT11: Berwald-Finsler geometry. Exact algebra for steps 2 and 3, then numbers per footing. python3 nwt11.py [--mutate law|algebra]"""
import sys, json
import sympy as sp

MUT = sys.argv[sys.argv.index("--mutate") + 1] if "--mutate" in sys.argv else None
assert MUT in (None, "law", "algebra")
SUF = "" if MUT is None else "_MUTATE_" + MUT
lines, ok = [], {}
def say(s=""): print(s, flush=True); lines.append(s)
def check(name, cond): ok[name] = bool(cond); say(f"  [{'ok' if cond else 'FAIL'}] {name}")

r, th, m = sp.symbols("r theta m", positive=True)
T, R, H, P, w = sp.symbols("tdot rdot thdot phdot w", real=True)
k1, k2, k3, k4, k5, k6, k8, k9, k10 = sp.symbols("k1 k2 k3 k4 k5 k6 k8 k9 k10", real=True)
sgn = -1 if MUT == "algebra" else 1            # MUTATE algebra: wrong sign in the rotation field W

def V(L): return (k1*T + k2*R)*sp.diff(L, T) + (k4*T + k6*R)*sp.diff(L, R) + k8*w*sp.diff(L, w)
def W(L): return sgn*k10*w*sp.diff(L, R) + (k8*T + k9*R)*sp.diff(L, w)

say("NWT11 " + ("run" if MUT is None else "MUTATE " + MUT))
say("\nStep 2a. V and W from the full connection (gauge Gamma^t_thth = 0)")
G = [sp.zeros(4) for _ in range(4)]            # G[c][a,b]
def put(c, a, b, v): G[c][a, b] = v; G[c][b, a] = v
put(0,0,0,k1); put(0,0,1,k2); put(0,1,1,k3); put(1,0,0,k4); put(1,0,1,k6); put(1,1,1,k5)
put(2,0,2,k8); put(3,0,3,k8); put(2,1,2,k9); put(3,1,3,k9); put(1,2,2,k10); put(1,3,3,k10*sp.sin(th)**2)
put(3,2,3,sp.cot(th)); put(2,3,3,-sp.sin(th)*sp.cos(th))
y = [T, R, H, P]
W2 = H**2 + sp.sin(th)**2*P**2
F = T*R + 3*T**2 + R**2*5 + (7*T + 11*R)*w + 13*w**2         # generic test function of (t', r', w); V, W are first order, so
tests = [T, R, w, F]                                       # agreement on the generators T, R, w is agreement on every function
def full(a, f):
    g = f.subs(w, sp.sqrt(W2)); e = 0
    if a == 2: e += sp.diff(g, th)
    return e - sum(G[c][a, b]*y[b]*sp.diff(g, y[c]) for b in range(4) for c in range(4))
good = True
for f in tests:
    good &= sp.simplify(full(0, f) + V(f).subs(w, sp.sqrt(W2))) == 0
    good &= sp.simplify(full(2, f) + H/sp.sqrt(W2)*W(f).subs(w, sp.sqrt(W2))) == 0
check("delta_t L = -V L and delta_theta L = -(theta'/w) W L", good)

say("\nStep 2b. Claim T1")
b, c = k8/k10, k9/k10
v = c*R**2 + 2*b*T*R - w**2
check("W kills t' and v = c r'^2 + 2 b t' r' - w^2 (so L = t'^2 Xi(z), z = v/t'^2)", sp.simplify(W(T)) == 0 and sp.simplify(W(v)) == 0)
z, X, X1, p = sp.symbols("z Xi Xi1 p")
expr = (2*T*V(T)*X + T**2*X1*V(v/T**2))
expr = sp.expand(sp.simplify(expr.subs(w, sp.sqrt(c*R**2 + 2*b*T*R - z*T**2)).subs(R, p*T)/T**2))
co = sp.Poly(expr, p).all_coeffs()[::-1]
for i, q in enumerate(co): say(f"    coefficient of (r'/t')^{i}: {sp.factor(q)} = 0")
check("p^2: 2 Xi' (c (k6-k8) + b k2)", sp.simplify(co[2] - 2*X1*(c*(k6 - k8) + b*k2)) == 0)
check("p^1: 2 k2 Xi + 2 Xi' (c k4 + b (k6+k1-2k8) - k2 z)", sp.simplify(co[1] - 2*k2*X - 2*X1*(c*k4 + b*(k6 + k1 - 2*k8) - k2*z)) == 0)
check("p^0: 2 k1 Xi + 2 Xi' (b k4 + (k8-k1) z)", sp.simplify(co[0] - 2*k1*X - 2*X1*(b*k4 + (k8 - k1)*z)) == 0)
say("    k2 != 0: p^1 gives Xi/Xi' = z - z0, so Xi = K (z - z0) and L = K (v - z0 t'^2) is quadratic.")
say("    k2 = 0:  c (k6-k8) = 0 and c k4 + b (k6+k1-2k8) = 0. Either k9 = 0 (E1, a14 = 1) or k6 = k8 and k4 k9 = -k8 (k1-k8) (E2).")
e2 = sp.simplify((c*k4 + b*(k6 + k1 - 2*k8)).subs(k6, k8)*k10 - (k4*k9 + k8*(k1 - k8)))
check("E2 relation", e2 == 0)

say("\nStep 2c. Claim T2 (E2): (1 - a14) Omega^2 = d^2/4 - (k8 + d/2)^2")
d = sp.symbols("d", real=True)
lhs = (-k9*k10)*(-k4/k10)
check("identity", sp.simplify(lhs.subs(k4, -k8*(k1 - k8)/k9).subs(k1, d + 2*k8) - (d**2/4 - (k8 + d/2)**2)) == 0)
om = sp.symbols("Omega", positive=True)             # circular motion: phi'' = -2 k8 t' phi', t'' = -k1 t'^2
check("d ln(phi'/t')/dt = k1 - 2 k8", sp.simplify((-2*k8*T*om*T)/(om*T)/T - (-k1*T**2)/T/T - (k1 - 2*k8)) == 0)

say("\nControls")
f = 1 - 2*m/r
sch = {k1: 0, k2: m/(r**2*f), k4: f*m/r**2, k6: 0, k8: 0, k9: 1/r, k10: -r*f}
Ls = f*T**2 - R**2/f - r**2*w**2
C1 = sp.simplify(V(Ls).subs(sch)) == 0 and sp.simplify(W(Ls).subs(sch)) == 0
check("C1 Schwarzschild connection returns the Schwarzschild metric", C1)
ex = {k1: 3, k2: 0, k6: 1, k8: 1, k9: 1, k10: -1, k4: -2}   # E2: k4 k9 = -k8 (k1-k8)
lam = sp.Rational(3, 2)                                 # k1/(k1-k8)
rho = sp.Rational(-1)                                   # b^2/c
vv = v.subs(ex)
L2 = T**2*((vv + rho*T**2)/T**2)**lam
C2 = sp.simplify(V(L2).subs(ex)) == 0 and sp.simplify(W(L2).subs(ex)) == 0
check("C2 an explicit E2 member solves both equations and is not quadratic", C2 and sp.simplify(sp.diff(L2, w, 3)) != 0)
say(f"    its pull k4 = -2, k10 = -1: Omega^2 = -k4/k10 = {-ex[k4]/ex[k10]} (negative: rotation cannot balance it at all)")
flat = {k1: 0, k2: 0, k4: 0, k6: 0, k8: 0, k9: 1/r, k10: -r}
L3 = sp.sqrt(T**4 + (R**2 + r**2*w**2)**2)
check("C3 with no pull a non-quadratic L is allowed (flat space)", sp.simplify(V(L3).subs(flat)) == 0 and sp.simplify(W(L3).subs(flat)) == 0)

say("\nStep 3a. Field equation on what is left: 3 r_ij - g_ij r = 0 -> r_ij = 0, static and round")
A, B = sp.Function("A")(r), sp.Function("B")(r)
x = [sp.Symbol("t"), r, th, sp.Symbol("ph")]
g = sp.diag(A, -B, -r**2, -r**2*sp.sin(th)**2); gi = g.inv()
Ga = [[[sum(gi[i, l]*(sp.diff(g[l, j], x[k]) + sp.diff(g[l, k], x[j]) - sp.diff(g[j, k], x[l])) for l in range(4))/2 for k in range(4)] for j in range(4)] for i in range(4)]
def ric(j, k): return sp.simplify(sum(sp.diff(Ga[i][j][k], x[i]) - sp.diff(Ga[i][j][i], x[k]) + sum(Ga[i][i][l]*Ga[l][j][k] - Ga[i][k][l]*Ga[l][j][i] for l in range(4)) for i in range(4)))
Ri = [ric(i, i) for i in range(4)]; Rs = sum(gi[i, i]*Ri[i] for i in range(4))
E = [3*Ri[i] - g[i, i]*Rs for i in range(4)]
check("trace of the field equation is -r", sp.simplify(sum(gi[i, i]*E[i] for i in range(4)) + Rs) == 0)
check("r_tt/A + r_rr/B = (AB)'/(r A B^2), so AB = const", sp.simplify(Ri[0]/A + Ri[1]/B - sp.diff(A*B, r)/(r*A*B**2)) == 0)
Rth = sp.simplify(Ri[2].subs(B, 1/A).doit())
check("r_thth = 1 - (r A)', so A = 1 - 2m/r: Newton's pull outside, no a0", sp.simplify(Rth - (1 - sp.diff(r*A, r))) == 0)
gN, a0s = sp.symbols("g_N a0", positive=True)
K = sp.symbols("GM", positive=True)
gl = K/r**2/2 + sp.sqrt(K**2/r**4/4 + a0s*K/r**2)
src = sp.simplify(sp.diff(r**2*gl, r)/r**2)
say(f"    the law instead needs div g = {src} in empty space; the field equation asks 0")
say("    So the law can be had only by adding a source or a free function by hand.")

say("\nSteps 3b and 4. Numbers, per footing")
GMsun, kpc = 1.32712440018e20, 3.0856775814913673e19
res = {}
for foot, a0 in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
    if MUT == "law": a0 *= 1e-8
    say(f"  {foot}: a0 = {a0:.5e}")
    s3 = s4 = True; tab = []
    for M in (1e10, 1e11):
        for rk in (10, 30, 100, 300):
            gn = GMsun*M/(rk*kpc)**2
            gg = gn/2 + (gn*gn/4 + a0*gn)**.5
            assert abs(gg*gg/(a0 + gg)/gn - 1) < 1e-9
            pull = gn/gg                     # pull of the geometry / pull of the law
            lens = gn/gg                     # both potentials equal (AB = 1): light sees twice the same Newtonian pull
            s3 &= abs(pull - 1) <= .05; s4 &= abs(lens - 1) <= .05
            tab.append([M, rk, pull, lens])
            say(f"    M = {M:.0e} Msun, r = {rk:3d} kpc: pull/law = {pull:.4f}, M_lens/M_dyn(law) = {lens:.4f}")
    word = "FAILS AT step 2" if not all(ok.values()) else "FAILS AT step 3" if not s3 else "FAILS AT step 4" if not s4 else "PASSES LENSING"
    say(f"    WORD ({foot}): {word}"); res[foot] = dict(word=word, table=tab)
say("  Note: within the geometry itself lensing mass equals orbit mass, but both are the baryons' mass.")
json.dump(dict(checks=ok, footings=res), open(f"nwt11{SUF}.json", "w"), indent=1)
base = all(ok.values()) and all(q["word"] == "FAILS AT step 3" for q in res.values())
say(f"\nexit {0 if base else 1}")
open(f"nwt11{SUF}.out", "w").write("\n".join(lines) + "\n")
sys.exit(0 if base else 1)
