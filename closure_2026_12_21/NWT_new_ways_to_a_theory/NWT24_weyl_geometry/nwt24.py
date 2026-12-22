"""NWT24: integrable Weyl geometry on the static law, light, planets, expansion, clusters. MUTATE: python3 nwt24.py MUTATE
(gives sigma a baryon charge by hand and skips the Bianchi step; the action's word must change and the exit code is 1)."""
import sys
import numpy as np, sympy as sp
MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"
ok = []
def check(name, cond):
    ok.append(bool(cond)); print(("PASS " if cond else "BROKEN ") + name)
S = sp.simplify

# ---------- static spherical metric, stresses by honest variation. M = 1 ----------
r, q, al, be, a1 = sp.symbols('r q alpha beta a1', positive=True)
a, b, R, s, A = [sp.Function(n)(r) for n in ('a', 'b', 'R', 'sigma', 'A')]
sg = sp.exp(a + b) * R**2
box = sp.diff(sp.exp(a - b) * R**2 * s.diff(r), r) / sg
X = sp.exp(-2*b) * s.diff(r)**2
F = box + X
def EL(L, f):
    return sp.diff(L, f) - sp.diff(sp.diff(L, f.diff(r)), r) + sp.diff(sp.diff(L, f.diff(r, 2)), r, 2)
def stress(L, fix=None):
    """mixed components T^t_t, T^r_r, T^th_th of a lagrangian density L (with sqrt g); `fix` sets the vector after varying"""
    out = [EL(L, a) / sg, EL(L, b) / sg, EL(L, R) * R / (2 * sg)]
    if fix is not None: out = [o.subs(A, fix).doit() for o in out]
    return [S(o) for o in out]
def div(T):
    return S(T[1].diff(r) + a.diff(r) * (T[1] - T[0]) + 2 * R.diff(r) / R * (T[1] - T[2]))

print("== controls on the stress routine")
Tf = stress(-sg * X / 2); Ef = S(EL(-sg * X / 2, s) / sg)
check("free scalar: T^t_t = -X/2, T^r_r = +X/2", S(Tf[0] + X/2) == 0 and S(Tf[1] - X/2) == 0)
check("free scalar: divergence = (its equation) sigma'", S(div(Tf) - Ef * s.diff(r)) == 0)

print("\n== step 1: is the cubic term forced by the scale symmetry")
ph, d, Om, n = sp.symbols('phi d Omega n', positive=True)   # d = |D phi|; phi -> phi/Om, |D phi| -> d/Om^2, sqrt g -> Om^4
G = sp.Function('F')
check("sqrt(g) phi^4 F(|D phi|/phi^2) is unchanged for EVERY function F", S(Om**4 * (ph/Om)**4 * G((d/Om**2)/(ph/Om)**2) - ph**4 * G(d/ph**2)) == 0)
print("so the cubic power is PUT IN. Free functions: F (kinetic), h (switch). Numbers: a1, alpha, beta, lambda, two edges of h, two edges of the outer cut-off;")
print("a given vector A with a discrete choice (index up, down, or varied). Of beta and a1 only beta/a1 counts. alpha = -4 is chosen to remove the ordinary term.")

print("\n== step 2a: who sources sigma")
LH, L2, L3 = -3 * sg * F, -sg * al * X / 2, -sg * be / (3*a1) * sp.exp(-3*b) * s.diff(r)**3
Aup, Adn = sp.exp(-a), sp.exp(a)
LA = {'V1': (-sg * F * (-sp.exp(-2*a) * A**2), Adn), 'V2': (-sg * F * (-sp.exp(2*a) * A**2), Aup), 'V3': (sg * F, None)}
flux = sp.exp(a - b) * R**2 * ((al + 4) * s.diff(r) + be / a1 * sp.exp(-b) * s.diff(r)**2)
Esig = {}
for v, (L, fix) in LA.items():
    E = EL(LH + L2 + L3 + L, s)
    if fix is not None: E = E.subs(A, fix).doit()
    Esig[v] = E
    check(f"{v}: sigma equation = d/dr[ e^(a-b) R^2 ((alpha+4) sigma' + (beta/a1) e^-b sigma'^2) ], matter absent", S(sp.expand(E - flux.diff(r))) == 0)
print("matter[g] in Einstein gauge does not contain sigma: baryon charge 0. The flux is then one constant C at every radius; at the centre of a real body it is 0, so sigma' = 0.")
charge = 1 if MUT else 0

print("\n== step 2b: stress of the second-derivative term, and the Bianchi identity")
T = {v: stress(L, fix) for v, (L, fix) in LA.items()}
T0 = T['V3']   # what is left when A carries no stress of its own
T1 = [S(T['V1'][i] - T0[i]) for i in range(3)]; T2 = [S(T['V2'][i] - T0[i]) for i in range(3)]
check("V1 minus V3 is pressureless with energy density +2 (Box sigma + X)", S(T1[0] + 2*F) == 0 and T1[1] == 0 and T1[2] == 0)
check("V2 minus V3 is pressureless with energy density -2 (Box sigma + X)", S(T2[0] - 2*F) == 0 and T2[1] == 0 and T2[2] == 0)
check("V3: no second derivatives at all (order X only): no halo mass", all(not t.has(s.diff(r, 2)) for t in T0))
full = stress(LH + L2 + L3 + LA['V1'][0], Adn)
check("V1: divergence of the whole scalar stress = (sigma equation) sigma' + 2 (Box sigma + X) a'",
      S(sp.expand(div(full) - S(Esig['V1'] / sg) * s.diff(r) - 2 * F * a.diff(r))) == 0)
full2 = stress(LH + L2 + L3 + LA['V2'][0], Aup)
check("V2: the same with -2 (Box sigma + X) a'", S(sp.expand(div(full2) - S(Esig['V2'] / sg) * s.diff(r) + 2 * F * a.diff(r))) == 0)
print("so on the scalar's equation the total is conserved only if (Box sigma + X) times the pull a' is zero: a static halo may not sit where there is gravity.")
# the paper's stress 21a, flat space, sigma = c ln r
c = sp.symbols('c', positive=True)
sl = c * sp.log(r); bx = S(sl.diff(r, 2) + 2 * sl.diff(r) / r)
Pp = [-bx, bx - 2*sl.diff(r, 2), bx - 2*sl.diff(r)/r]
dP = S(Pp[1].diff(r) + 2/r * (Pp[1] - Pp[2]))
print("paper's eq. 21a on sigma = c ln r, flat space: (T^t_t, T^r_r, T^th_th) =", Pp, " divergence =", dP, " (first order in c, so not a small correction)")
check("the paper's stress is not conserved at first order", S(dP) != 0)
x, y, z = sp.symbols('x y z', real=True); xs = (x, y, z)
f = sp.Function('f')(x, y, z); lap = lambda u: sum(u.diff(i, 2) for i in xs)
check("general flat space: divergence_j of eq. 21a = -d_j(Laplacian sigma)",
      all(S(sum((lap(f)*(1 if i == j else 0) - 2*f.diff(i, j)).diff(i) for i in xs) + lap(f).diff(j)) == 0 for j in xs))

print("\n== step 3: light")
chi = sp.Function('chi')(x, y, z)   # Laplacian chi = sigma: solves the paper's eq. 67 in cartesian components
sig = lap(chi)
h = lambda i, j: -2*sig*(1 if i == j else 0) + 4*chi.diff(i, j)
check("paper's eq. 67 solved in cartesian components: h_ij = -2 sigma delta_ij + 4 d_i d_j chi",
      all(sp.expand(lap(h(i, j)) + 2*(lap(sig)*(1 if i == j else 0) - 2*sig.diff(i, j))) == 0 for i in xs for j in xs))
print("the second piece is d_i xi_j + d_j xi_i with xi = 2 grad chi: a change of coordinates. Light then sees Psi = Phi = sigma, ratio 1, NOT the factor 2 of the paper's eq. 70.")
FOOT = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
law = lambda y: (y + np.sqrt(y*y + 4*y)) / 2
Y = [0.1, 0.03, 0.01]
light = {'P, metric of eq. 67': [1.0 for y in Y], 'P, as printed (eq. 70)': [(y + 2*np.sqrt(y)) / (y + np.sqrt(y)) for y in Y],
         'R, paper shape': [y / (y + np.sqrt(y)) for y in Y], 'R, F chosen to give the law': [y / law(y) for y in Y]}
for k, v in light.items(): print(f"  M_lens/M_dyn at g_N/a0 = 0.1, 0.03, 0.01  {k:30s}", " ".join(f"{u:.3f}" for u in v))
print(f"  R: the factor exp(2 q sigma) cancels from light; the scalar's own stress adds only about (v/c)^2 = {(2e5/2.998e8)**2:.1e} of the missing part at 200 km/s")
inline = lambda v: all(0.7 <= u <= 1.1 for u in v)

print("\n== step 2c: shape (not graded)")
g = np.logspace(-3, 2, 2001)
dv = np.log10((g + np.sqrt(g)) / law(g)); print(f"  no switch: largest gap {dv.max():.3f} dex at g_N/a0 = {g[dv.argmax()]:.2f}")
ff = lambda u: np.where(u > 0, np.exp(-1/np.maximum(u, 1e-9)), 0.0)
hsw = lambda u, lo, hi: 1 - ff((u-lo)/(hi-lo)) / (ff((u-lo)/(hi-lo)) + ff(1-(u-lo)/(hi-lo)))
dv = np.log10((g + hsw(g, .1, 3) * np.sqrt(g)) / law(g)); print(f"  paper's switch 0.1 to 3: {dv.min():.3f} dex at {g[dv.argmin()]:.2f}, {dv.max():.3f} dex at {g[dv.argmax()]:.2f}")

print("\n== step 4: planets (information)")
GMs, AU = 1.32712e20, 1.495979e11
for k, a0 in FOOT.items():
    m, sa = [np.sqrt(a0 * GMs / (d*AU)**2) for d in (1.5237, 9.5826)]
    print(f"  {k}: without a switch the extra pull is {m:.2e} at Mars ({m/1.4e-15:.1e} times the line), {sa:.2e} at Saturn ({sa/7e-15:.1e} times)")
u = np.linspace(1e-4, 3.5, 200001)
W = hsw(u, .32, 1.75) * u**3 / 3; fl = np.gradient(W, u)
print(f"  switch 0.32 to 1.75 inside the action: the flux never exceeds {fl.max():.3f} (at x = {u[fl.argmax()]:.2f}), so the sourced equation has no solution for g_N above {fl.max():.2f} a0;")
print(f"  its smallest slope is {np.gradient(fl, u).min():.2f} (negative: the static equation stops being elliptic). The switch must be laid on the solution by hand, as the paper says it does.")
w = sp.symbols('w')
check("control: scalar kinetic -3 M^2 X left by the Weyl curvature, charge q: gamma = (1-q^2/3)/(1+q^2/3), Brans-Dicke w=0 at q=1",
      S(((1 - q**2/3)/(1 + q**2/3)).subs(q, 1) - ((1+w)/(2+w)).subs(w, 0)) == 0)
print(f"  with h = 0 the term -3 M^2 X of the Weyl curvature stays: q = 1 gives gamma = 0.5; |gamma-1| <= 2.3e-5 needs q <= {np.sqrt(3*2.3e-5/2):.1e}")

print("\n== step 5: expansion (information)")
t = sp.symbols('t', positive=True); k0, C = sp.symbols('k C', positive=True)
print("  paper: for a gradient in time eps = 0, all scalar terms are off except the constant lambda phi^4: energy constant, w = -1. No part falls as a^-3.")
for nm, p in (('matter era a ~ t^(2/3)', sp.Rational(2, 3)), ('radiation era a ~ t^(1/2)', sp.Rational(1, 2))):
    aa = t**p; sd = k0 * aa**sp.Rational(-3, 2); H = aa.diff(t)/aa
    Fc = -(sd.diff(t) + 3*H*sd) - sd**2
    print(f"  V1 with eps forced to 1, {nm}: a^3 (Box sigma + X) =", S(aa**3 * Fc))
print("  the Bianchi identity wants that constant. It is constant in the matter era only, so in the radiation era sigma must stand still and its energy is zero.")
print("  left-over -3 M^2 X alone: energy falls as a^-6. No cold component in any version.")

print("\n== step 6: Coma (information; paper's masses, 1e13 Msun, r500 = 1.278 Mpc)")
GN, Ms, Mpc = 6.6743e-11, 1.98841e30, 3.08568e22
rr = 1.278*Mpc; Mg, Mst, Mt, eM = 8.42, 1.31, 65.5, 7.9
def coma(a0):
    acc = lambda m: GN*m*1e13*Ms/rr**2
    ext = lambda m: np.sqrt(a0*acc(m)) * rr**2/GN/Ms/1e13
    A_ = ext(Mg+Mst); B_ = ext(Mg+Mst)*Mg/(Mg+Mst) + ext(Mst)
    lw = law(acc(Mg+Mst)/a0)*a0*rr**2/GN/Ms/1e13
    return A_, B_, lw
a0p = (42.0/coma(1e-10)[0])**2*1e-10
check("control: with one a0 the paper's case A (42.0) and case B (50.6) both come back within 3 per cent", abs(coma(a0p)[1]/50.6 - 1) < .03)
print(f"  that a0 is {a0p:.2e} m/s^2; the paper quotes 1.8e-10 and also H0 c/6 = {70e3/Mpc*2.998e8/6:.2e}")
for k, a0 in FOOT.items():
    A_, B_, lw = coma(a0); bar = Mg+Mst
    print(f"  {k}: case A {A_+bar:.1f} ({(Mt-A_-bar)/eM:.1f} sigma short), case B {B_+bar:.1f} ({(Mt-B_-bar)/eM:.1f}), form of the law {lw:.1f} ({(Mt-lw)/eM:.1f}); measured {Mt} +- {eM}")

print("\n== words")
def word(static_ok, lightv):
    if not static_ok: return "FAILS AT the static law"
    return "SURVIVES to step 4" if inline(lightv) else "FAILS AT light"
bianchi = True if MUT else False
W = {}
for k in FOOT:
    act = word(charge != 0 and bianchi, light['P, metric of eq. 67'])
    resc = word(True, light['R, F chosen to give the law'])
    rec = word(bianchi, light['P, metric of eq. 67'])
    W[k] = act
    print(f"  {k}: action (V1, V2, V3) {act}; rescue R {resc}; the paper's recipe P {rec}")
if not all(ok): print("A CONTROL IS BROKEN"); sys.exit(2)
if any(v != "FAILS AT the static law" for v in W.values()): print("WORD CHANGED"); sys.exit(1)
print("all", len(ok), "checks pass")
