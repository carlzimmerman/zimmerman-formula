"""TWA1 d1: control KN (each key = 2GM/r^3 for a point mass) and the physical-tide remap R(y) (G0a(i), printed beside).

sympy throughout. Writes twa1_d1_keys.out. Adopts nothing. kappa = 1/2 and 5.41 FITTED.
"""
import os, sys, json
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twa1_geom as TG

HERE = os.path.dirname(os.path.abspath(__file__))
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

res = {}
G, M, c, r = sp.symbols('G M c r', positive=True)
th, ph, t = sp.symbols('theta phi t', real=True)

# 1. exact Schwarzschild: C = Riemann (vacuum), C^2 = 48 G^2 M^2 / (c^4 r^6); K_C = c^2 sqrt(C^2/12)
rs = 2 * G * M / c**2
gS = sp.diag(-(1 - rs / r) * c**2, 1 / (1 - rs / r), r**2, r**2 * sp.sin(th)**2)
XS = [t, r, th, ph]
RS = TG.riemann_down(gS, XS)
CS = TG.weyl_down(RS, gS)
C2 = sp.simplify(TG.full_contract(CS, gS))
KC = sp.simplify(c**2 * sp.sqrt(C2 / 12))
P("KN C1 exact Schwarzschild: C_abcd C^abcd =", C2, "; K_C = c^2 sqrt(C^2/12) =", KC)
res['KN_C1_exact'] = bool(sp.simplify(KC - 2 * G * M / r**3) == 0)

# 2. linearised static weak field, x0 = c t: h00 = -2 Phi/c^2, hij = -2 Psi/c^2 delta_ij, Psi = Phi
x, y, z = sp.symbols('x y z', real=True)
X = [sp.Symbol('x0'), x, y, z]
Phi = -G * M / sp.sqrt(x**2 + y**2 + z**2)
h = sp.diag(-2 * Phi / c**2, -2 * Phi / c**2, -2 * Phi / c**2, -2 * Phi / c**2)
def Rlin(a, b, cc, d):
    return sp.Rational(1, 2) * (sp.diff(h[a, d], X[b], X[cc]) + sp.diff(h[b, cc], X[a], X[d])
                                - sp.diff(h[a, cc], X[b], X[d]) - sp.diff(h[b, d], X[a], X[cc]))
E = sp.Matrix(3, 3, lambda i, j: sp.simplify(Rlin(0, i + 1, 0, j + 1)))       # E_ij = R_0i0j (clock at rest)
trE = sp.simplify(E.trace())
ETF = sp.simplify(E - trE * sp.eye(3) / 3)
pt = {x: r, y: 0, z: 0}
KE = sp.simplify((c**2 * sp.sqrt(sp.Rational(2, 3) * sum(ETF[i, j]**2 for i in range(3) for j in range(3)))).subs(pt))
P("KN C2 weak field: E_ij = R_0i0j; trace (vacuum) =", trE, "; K_E at (r,0,0) =", KE)
res['KN_C2'] = bool(sp.simplify(KE - 2 * G * M / r**3) == 0)

# 3. the clock's own tide: N = sqrt(1 + 2 Phi/c^2), A_i = d_i ln N, D_i A_j = d_i A_j - Gamma^k_ij A_k (Gamma is O(Phi), product O(Phi^2))
eps = sp.symbols('epsilon', positive=True)
N = sp.sqrt(1 + 2 * eps * Phi / c**2)
A = [sp.diff(sp.log(N), v) for v in (x, y, z)]
DA = sp.Matrix(3, 3, lambda i, j: sp.series(sp.diff(A[j], (x, y, z)[i]), eps, 0, 2).removeO())
DA1 = sp.simplify(DA.applyfunc(lambda e: e.coeff(eps, 1)))
trDA = sp.simplify(DA1.trace())
DATF = DA1 - trDA * sp.eye(3) / 3
KA = sp.simplify((c**2 * sp.sqrt(sp.Rational(2, 3) * sum(DATF[i, j]**2 for i in range(3) for j in range(3)))).subs(pt))
P("KN C3: first-order D_i A_j trace =", trDA, "(vacuum); K_A at (r,0,0) =", KA)
res['KN_C3'] = bool(sp.simplify(KA - 2 * G * M / r**3) == 0)

# 4. C5 / C4: chi = Phi_N (the Newtonian potential), K_chi = sqrt(2/3) |(d_i d_j chi)^TF|
H = sp.Matrix(3, 3, lambda i, j: sp.diff(Phi, (x, y, z)[i], (x, y, z)[j]))
HTF = H - H.trace() * sp.eye(3) / 3
Kchi = sp.simplify(sp.sqrt(sp.Rational(2, 3) * sum(HTF[i, j]**2 for i in range(3) for j in range(3))).subs(pt))
P("KN C4/C5: K_chi at (r,0,0) =", Kchi)
res['KN_C45'] = bool(sp.simplify(Kchi - 2 * G * M / r**3) == 0)
res['KN'] = all(res[k] for k in ('KN_C1_exact', 'KN_C2', 'KN_C3', 'KN_C45'))
P("KN word:", "PASSES" if res['KN'] else "FAILS")

# 5. physical-tide remap (C1-C3 key the physical field). Spherical law field g(r) = a0 y nu(y), y = G M/(a0 r^2).
a0, Y = sp.symbols('a0 y', positive=True)
nu = sp.Rational(1, 2) + sp.sqrt(sp.Rational(1, 4) + 1 / Y)
gfun = a0 * Y * nu
# d g / d r = (dg/dy)(dy/dr), dy/dr = -2 y / r
dgdr = sp.diff(gfun, Y) * (-2 * Y / r)
Kphys = sp.Rational(2, 3) * sp.Abs(dgdr - gfun / r)
KN_ = 2 * a0 * Y / r            # Newton: 2 G M / r^3 = 2 a0 y / r
Rrat = sp.simplify((sp.Rational(2, 3) * (gfun / r - dgdr)) / KN_)
Rclaim = nu + sp.Rational(2, 3) * Y * sp.diff(nu, Y)
P("remap R(y) = K_phys/K_Newton =", sp.simplify(Rrat), "; equals nu + (2/3) y nu' :", sp.simplify(Rrat - Rclaim) == 0)
res['R_formula_ok'] = bool(sp.simplify(Rrat - Rclaim) == 0)
# numbers at the screen edge for pair masses 0.5, 1, 2 Msun, TWR1's in-band points
GN, MS = 6.6743e-11, 1.98892e30
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
TIN = {'canonical': 3.65e-26, 'alt': 2.982e-26}    # TWR1 RESULT (origin ba60603452): in-band points
Rf = sp.lambdify(Y, Rclaim, 'math')
rem = {}
for f in ('canonical', 'alt'):
    rows = []
    for m in (0.5, 1.0, 2.0):
        rsN = (2 * GN * m * MS / TIN[f]) ** (1 / 3)
        yb = GN * m * MS / (A0[f] * rsN**2)
        # boundary where the PHYSICAL tide reaches T*: R(y_b) * 2 G M / r_b^3 = T*; iterate
        rb = rsN
        for _ in range(200):
            yb = GN * m * MS / (A0[f] * rb**2)
            rb = (Rf(yb) * 2 * GN * m * MS / TIN[f]) ** (1 / 3)
        yb = GN * m * MS / (A0[f] * rb**2)
        TeffN = 2 * GN * m * MS / rb**3            # the Newtonian tide at the physical-key boundary
        rows.append(dict(M=m, y_edge_newton=GN * m * MS / (A0[f] * rsN**2), R_at_edge=Rf(yb),
                         rb_over_rsN=rb / rsN, TstarN_equiv=TeffN, ratio=TeffN / TIN[f]))
        P(f"  [{f}] M {m}: TWR1 edge y {rows[-1]['y_edge_newton']:.4f}; physical-key boundary r_b/r_s {rb/rsN:.4f}, "
          f"R(y_b) {Rf(yb):.4f}; equivalent Newtonian T* {TeffN:.4e} = {TeffN/TIN[f]:.4f} T*")
    rats = [q['ratio'] for q in rows]
    P(f"  [{f}] spread of the equivalent Newtonian T* over 0.5-2 Msun: {min(rats):.4f}-{max(rats):.4f} of T* "
      f"(max/min {max(rats)/min(rats):.4f}); TWR1's canonical in-band slice is ~1.2 wide in T*")
    rem[f] = rows
res['remap'] = rem

json.dump(res, open(os.path.join(HERE, 'twa1_d1_keys.json'), 'w'), indent=1, default=str)
open(os.path.join(HERE, 'twa1_d1_keys.out'), 'w').write("\n".join(out) + "\n")
