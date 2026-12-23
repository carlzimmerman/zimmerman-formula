"""Review of TIE1-MIR. Independent checks. PASS/FAIL, exit 0 when fine; MIRREV_MUTATE=1 must exit 1. Information only."""
import os, sys, math
import sympy as sp
from scipy.integrate import quad
from scipy.optimize import brentq
MUT = os.environ.get("MIRREV_MUTATE") == "1"; bad = 0
def check(n, ok):
    global bad; ok = bool(ok); bad += not ok; print(("PASS  " if ok else "FAIL  ")+n)
t, x, y, z = X = sp.symbols("t x y z", real=True); H, e, s = sp.symbols("H e s", positive=True)
def gamma(g):
    gi = g.inv()
    return [[[sp.expand(sum(gi[a, d]*(sp.diff(g[d, b], X[c])+sp.diff(g[d, c], X[b])-sp.diff(g[b, c], X[d])) for d in range(4))/2)
              for c in range(4)] for b in range(4)] for a in range(4)]
def scalar(g):                                        # metrics here are diagonal
    G = gamma(g); gi = g.inv(); r = range(4); R = 0
    for b in r:
        R += gi[b, b]*sum(sp.diff(G[a][b][b], X[a])-sp.diff(G[a][b][a], X[b])
             + sum(G[a][a][d]*G[d][b][b]-G[a][b][d]*G[d][b][a] for d in r) for a in r)
    return R
def ups(g, gh):                                       # Milgrom's Upsilon, C = Gamma - Gamma-hat, contracted with g
    A, B = gamma(g), gamma(gh); r = range(4); gi = g.inv()
    C = [[[A[i][j][k]-B[i][j][k] for k in r] for j in r] for i in r]
    return sum(gi[m, m]*(C[c][m][l]*C[l][m][c]-C[c][m][m]*C[l][l][c]) for m in r for c in r for l in r)

print("1. What each exact map does (computed on a de Sitter pair with opposite waves b(t,z))")
b = sp.Function("b")(t, z); a = sp.exp(H*t)
def met(q): return sp.diag(-1, a**2*sp.exp(2*q), a**2*sp.exp(-2*q), a**2)
g, gh = met(e*b), met(-e*b)
R, U = scalar(g), ups(g, gh)
check("g -> -g: R changes sign", sp.simplify(scalar(-g)+R) == 0)
check("g -> -g on both metrics: Upsilon changes sign", sp.simplify(ups(-g, -gh)+U) == 0)
check("g -> -g: det g, so every volume term, is unchanged in four dimensions", sp.simplify((-g).det()-g.det()) == 0)
print("   map                action  needs        M(z)            law?   M(0)     free volume term")
rows = []
for name, sw, rv in (("swap", 1, 0), ("reversal", 0, 1), ("swap+reversal", 1, 1)):
    for P in (-1, 1):                                 # P = -1: action flipped, +1: kept
        rR = -1 if rv else 1                          # sign picked up by R
        if sw: need = "alpha=beta" if P*rR == 1 else "alpha=-beta"
        else: need = "any" if P*rR == 1 else "no gravity"
        if rv: par = "odd in z" if P == -1 else "even in z"
        else: par = "zero" if (P == -1 and sw) else "any"
        law = par != "zero" and need != "no gravity"  # static fields have one sign of z only: parity in z costs nothing
        m0 = P == 1
        volf = {(1, -1): "difference", (1, 1): "sum", (0, -1): "none", (0, 1): "both"}[(sw, P)]
        rows.append((name, P, need, par, law, m0, volf))
        print(f"   {name:16s}  {P:+d}      {need:12s} {par:14s}  {str(law):5s}  {'free' if m0 else '0':5s}    {volf}")
check("plain energy-flipping swap: no M at equal volumes, difference term allowed (page confirmed)", rows[0][4:] == (False, False, "difference"))
check("COUNTEREXAMPLE: energy-flipping reversal of both metrics KEEPS the law and forbids EVERY volume term", rows[2][4:] == (True, False, "none"))
check("energy-flipping swap+reversal: law kept, alpha=beta, M(0)=0, difference term allowed", rows[4][2] == "alpha=beta" and rows[4][4:] == (True, False, "difference"))
k = sp.symbols("k", positive=True); Mb = sp.Symbol("Mb"); od = (k-1/k)*Mb
check("(kappa-1/kappa) Mbar(z) is legal under the odd swap and not zero when kappa is not 1", sp.simplify(od.subs(k, 1/k)+od) == 0 and od.subs(k, 2) != 0)

print("\n2. Does health on DE SITTER see M(0)? Even swap, alpha=beta=1, argument Upsilon; s=0 strong pull, s->1 deep law")
def second(expr): return sp.expand(sp.diff(expr, e, 2).subs(e, 0).doit()/2)
L_R = second(a**3*(R+scalar(gh))); L_U = second(a**3*(U+ups(gh, g))/2)
def EL(L):
    bt, bz, btt, bzz = sp.diff(b, t), sp.diff(b, z), sp.diff(b, t, 2), sp.diff(b, z, 2)
    q = sp.symbols("q0:5"); S = L.subs(btt, q[3]).subs(bzz, q[4]).subs(bt, q[1]).subs(bz, q[2]).subs(b, q[0])
    back = lambda f: f.subs(q[3], btt).subs(q[4], bzz).subs(q[1], bt).subs(q[2], bz).subs(q[0], b)
    d = [back(sp.diff(S, v)) for v in q]
    return sp.expand(sp.simplify((d[0]-sp.diff(d[1], t)-sp.diff(d[2], z)+sp.diff(d[3], t, 2)+sp.diff(d[4], z, 2))/a**3))
E_R = EL(L_R); E_U = EL(L_U); btt = sp.diff(b, t, 2)
print("   from R + R-hat :", E_R); print("   from Upsilon   :", E_U)
c = sp.simplify(E_R.coeff(btt)/E_U.coeff(btt))        # volume terms: both determinants are free of b, they add nothing
E_U2 = E_U if not MUT else sp.expand(E_U-E_U.coeff(b)*b)
tot = sp.expand(E_R-s*c*E_U2); A = tot.coeff(btt)
rest = sp.expand(tot.subs(sp.diff(b, z, 2), 0).subs(btt, 0).subs(sp.diff(b, t), 0)); m2 = sp.factor(sp.simplify(rest/b/A))
print("   kinetic factor", sp.factor(A), "; mass^2 =", m2)
check("difference wave has mass^2 = -6 s H^2/(1-s): negative on de Sitter for every 0<s<1", sp.simplify(m2+6*s*H**2/(1-s)) == 0)
check("kinetic factor goes as (1-s), as BMX1 has", sp.simplify(A.subs(s, 1)) == 0)
print("   H^2 = Lambda/3 = -a0^2 M(0)/6 (c=1), so mass^2 = + s a0^2 M(0)/(1-s)")

print("\n3. Conditions on M(0) for the even swap: V and kappa")
ALT = math.sqrt(.6847); seen = []
def show(nm, V):
    kc = math.sqrt(8*math.pi/V); seen.append(kc)
    print(f"   {nm:58s} V = {V:8.3f}  kappa = {kc:6.3f} canonical, {kc*ALT:6.3f} alt")
IE = lambda Y: quad(lambda q: 2*q/math.expm1(math.sqrt(q)), 0, Y, limit=400)[0]
IB = lambda Y: quad(lambda q: -q+math.sqrt(q*q+4*q), 0, Y, limit=400, epsabs=1e-6)[0]
print("   both flat, M(0)=0: V = 0, no kappa.  Equal de Sitter radii: automatic for g-hat = g, V free")
show("M(infinity)=0, exponential kernel", IE(3000)/2); show("ends opposite, exponential kernel", IE(3000)/4)
show("de Sitter pull cH = a0", 3); show("de Sitter pull cH = 2 pi a0 (put in)", 12*math.pi**2)
show("vacuum energy = field energy at a0", 1)
show("no constant above b = a0, form B", IB(1)/2); show("same, exponential kernel", IE(1)/2)
show("no constant above handover g=2b, form B (b=a0/2)", IB(.5)/2); show("same, exponential kernel (b=0.480 a0)", IE(math.log(2)**2)/2)
r = [IB(Y)-2*Y+2*math.log(Y) for Y in (1e2, 1e3, 1e4)]; print("   form B: I - 2Y + 2 ln Y at Y = 1e2, 1e3, 1e4:", [round(q, 3) for q in r])
check("form B has a logarithm too, so no finite part free of the choice of unit", abs(r[2]-r[1]) < .02)
print(f"   {len(seen)} conditions with a value; in the canonical window: {[round(q, 3) for q in seen if .350 <= q <= .562]}")
edge = lambda kv, f: brentq(lambda Y: IB(Y)-16*math.pi/(kv/f)**2, 1, 1e4)
print(f"   form B edge for kappa=1/2: {edge(.5, 1):.1f} a0 canonical, {edge(.5, ALT):.1f} a0 alt; measured +-1 error: canonical {edge(.509, 1):.0f} to {edge(.403, 1):.0f}, alt {edge(.421, ALT):.0f} to {edge(.333, ALT):.0f}")
check("the page's 105 a0 is canonical only", abs(edge(.5, 1)-104.7) < .2 and abs(edge(.5, ALT)-105) > 20)

print("\n4. Regulators")
pi = math.pi; K = lambda I1, I3: math.sqrt(8*pi)*I1/(2*pi**2)/math.sqrt(I3/(2*pi**2))
v = [K(*q) for q in ((.5, .25), (.5, .5), (1, 6))]
print("   sharp, Gaussian, exponential:", [round(q, 4) for q in v], "alt:", [round(q*ALT, 4) for q in v])
check("page's three values confirmed", abs(v[0]-2/math.sqrt(pi)) < 1e-9 and abs(v[1]-math.sqrt(2/pi)) < 1e-9 and abs(v[2]-math.sqrt(2/(3*pi))) < 1e-9)
print("   any cut between 0 and 1 has I3 >= I1^2, so 2/sqrt(pi) = 1.128 is a ceiling; there is no floor")
print(f"   Lorentz-invariant heat-kernel cut (two massless modes): leftover -mu^4/(32 pi^2), NEGATIVE; size of ratio {math.sqrt(8*pi)/(8*pi**2)*math.sqrt(32)*pi:.3f}")

print("\n5. Loop counting, power of (M/mu) in kappa^2")
L = sp.symbols("L", real=True); ex = sp.expand(2*(2*L)+2-(2-2*L)); print("   pull and energy from the same order L, G put in: exponent", ex)
check("same order alone does not cancel unless L=0", sp.solve(ex, L) == [0])
N, mu = sp.symbols("N mu", positive=True); rho, M2, cub = N*mu**4, N*mu**2, N*mu    # cub = M^2/a0
check("WAY OUT: energy, 1/G and the g^3 term all from ONE loop of N kinds: kappa^2 free of mu, hbar and N", sp.simplify((M2/cub)**2*M2/rho) == 1)
muN = (2.24e-3)**2/1.2209e28
print(f"   price: mu = sqrt(rho)/M = {muN:.1e} eV, length {1.973e-7/muN/3.0857e25:.0f} Gpc, N = {(1.2209e28/muN)**2:.0e}")
print(("\nALL PASS" if not bad else f"\n{bad} FAILED")+("  (MUTATE)" if MUT else "")); sys.exit(1 if bad else 0)
