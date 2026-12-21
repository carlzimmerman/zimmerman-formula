#!/usr/bin/env python3
"""SHO11: does a principle fix the vector strength c and the equal level-off?
Run: python3 sho11.py          -> sho11.out (exit 0 if all pass)
     python3 sho11.py MUTATE   -> sho11_MUTATE.out (Einstein factor halved, trace term of the exchange 1/(D-2) -> 1/(D-3); must exit 1)
"""
import sys
import numpy as np
import sympy as sp
from scipy.integrate import quad

MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"
EIGHTPI = 4*np.pi if MUT else 8*np.pi
out = open("sho11_MUTATE.out" if MUT else "sho11.out", "w")
nfail = [0, 0]; TR = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); out.write(s + "\n")
def check(name, ok):
    nfail[1] += 1
    if not ok: nfail[0] += 1
    say(("PASS " if ok else "FAIL ") + name)
WIN = (0.47, 0.71)
def kap(c, A=1.0):
    """kappa from Delta = 2(A^2/c - A^3); None when Delta <= 0 (no dark energy of the right sign)"""
    D = 2*(A*A/c - A**3)
    return float(np.sqrt(EIGHTPI/D)) if D > 0 else None
def trial(name, c, A=1.0, k="calc"):
    if k == "calc": k = kap(c, A)
    TR.append((name, c, k))
    hit = isinstance(k, float) and WIN[0] <= k <= WIN[1]
    say(f"  TRIAL {len(TR):2d} {name:44s} c = {c if isinstance(c, str) else format(float(c), '.6g'):12s} kappa = {k if k is None or isinstance(k, str) else format(k, '.4g')}{'   <-- in window' if hit else ''}")
    return k
say("SHO11", "MUTATE" if MUT else "main")

say("\n== 0. The formula, with the level A (in a0) kept visible ==")
def ps(y, A=1.0): z = (y/A**2)**1.5; return A*(z/(1+z))**(1/3)
def pv(y, c, A=1.0): return c*y/np.sqrt(1+(c*y/A)**2)
def delta_num(c, A):
    f = lambda t: (ps(np.exp(t), A) - pv(np.exp(t), c, A))*np.exp(t)      # Int p dx = Int p dy when p(inf) = 0
    return 2*quad(f, -40, 18, limit=500, epsrel=1e-8, points=[2*np.log(A), np.log(A/c)])[0] \
        + 2*(-(2/3)*A**4*np.exp(-9) + A**3/(2*c*c)*np.exp(-18))                # tail beyond y = e^18, leading terms
for c, A in ((0.02, 1.0), (0.1, 1.0), (0.05, 2.0), (4.0, 1/6), (0.3, 0.5)):
    d, e = delta_num(c, A), 2*(A*A/c - A**3)
    check(f"Delta(c={c}, A={A:.3g}) numeric {d:.6f} = 2(A^2/c - A^3) = {e:.6f}", abs(d-e) < 1e-5*max(1, abs(e)))
check("kappa = 1/2 at c = 1/(1+16 pi), A = 1", abs(kap(1/(1+16*np.pi)) - 0.5) < 1e-12)
check("low-field law sqrt(y) holds for any level A", all(abs(ps(1e-10, A)/1e-5 - 1) < 1e-4 for A in (0.3, 1, 3)))

say("\n== 1. Round 1 ==")
trial("C1 no force, c = 1 + alpha^2 (alpha^2 = 0 shown)", 1.0)
check("C1: c >= 1 for every alpha^2 >= 0, so Delta <= 0 at A = 1", all(kap(1+a) is None for a in (0, 1/3, 1, 3)))

# C2: L = -T sqrt(1 + phi'^2 - V'^2) for parallel gradients; fluxes Pi = phi'/R = q_s y, D = V'/R = q_v y
f1, v1, qs, qv, y = sp.symbols("f1 v1 q_s q_v y", positive=True)
M = sp.Matrix([[-1, v1, 0, 0], [-v1, 1+f1**2, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
R2 = -M.det()
check("C2: determinant gives R^2 = 1 + phi'^2 - V'^2", sp.simplify(R2 - (1+f1**2-v1**2)) == 0)
Rsol = 1/sp.sqrt(1 + (qv**2-qs**2)*y**2)
check("C2: phi' = q_s y R, V' = q_v y R solve it with R^2 = 1/(1 + (q_v^2-q_s^2) y^2)",
      sp.simplify(R2.subs({f1: qs*y*Rsol, v1: qv*y*Rsol}) - Rsol**2) == 0)
pnet = (qs**2-qv**2)*y*Rsol
check("C2: net pull is linear at low field, p/sqrt(y) -> 0", sp.limit(pnet/sp.sqrt(y), y, 0) == 0)
say("     q_s < q_v: pure repulsion, level -sqrt(q_v^2-q_s^2). q_s > q_v: diverges at y = 1/sqrt(q_s^2-q_v^2). Equal: p = 0.")
trial("C2 one brane", "q_v^2 free", k="undefined (Delta = 0 or infinite)")

# C3: static, conserved source: k.J = 0 and J = (rho, 0): longitudinal amplitude is k_mu J^mu / m = 0
w, kk, rho, m = sp.symbols("w k rho m", positive=True)
J = sp.Matrix([rho, 0, 0, 0]); kmu = sp.Matrix([0, kk, 0, 0]); eta = sp.diag(-1, 1, 1, 1)
P = eta + kmu*kmu.T/m**2                       # Proca propagator numerator (static k)
amp = sp.simplify((J.T*P*J)[0]); long = sp.simplify((J.T*kmu*kmu.T*J)[0]/m**2)
check("C3: longitudinal (scalar) part of the static exchange is 0; only the like-charge push remains", long == 0 and amp == -rho**2)
trial("C3 massive vector, chi as scalar", "free", k="undefined (no attraction)")

# C4
e, v, lam, MM, GG = sp.symbols("e v lam M G", positive=True)
c4 = e**2/(4*sp.pi*GG*MM**2)
check("C4: the minimum v^2 = mu^2/lam does not enter c; d c/d v = 0 and e stays free", sp.diff(c4, v) == 0 and sp.diff(c4, e) != 0)
trial("C4 broken gauged symmetry", "e^2/4piGM^2 free", k="free")
trial("C5 same turn-over strength, c = 1", 1.0)
trial("C6 unit charge per Planck mass, c = 1/(4 pi)", 1/(4*np.pi))

# C7: one-graviton exchange in D = 4 + n, both bodies at rest in 3-space, momentum s along the circle
s, n = sp.symbols("s n", positive=True)
def exchange(n_, s_):
    D = 4 + n_
    p = [1, s_]; g = [-1, 1]
    T = [[p[i]*p[j] for j in range(2)] for i in range(2)]
    TT = sum(T[i][j]*T[i][j]*g[i]*g[j] for i in range(2) for j in range(2))
    tr = sum(T[i][i]*g[i] for i in range(2))
    return TT - tr**2/((D-2) if not MUT else (D-3))
gr4 = sp.Rational(1, 2)                         # 4-d Einstein gravity alone: 1 - 1/2
tot = sp.simplify(exchange(n, s)/gr4)
vec = 4*s**2                                    # the cross terms T_05
check("C7: vector part (cross terms T_05) is 4 s^2", sp.simplify(-2*(-1)*s**2/gr4 - vec) == 0)
sca = sp.simplify(tot - 1 + vec)
check("C7: n = 1 scalar part = (1 + 2 s^2)^2/3, a perfect square as one scalar requires", sp.simplify(sca.subs(n, 1) - (1+2*s**2)**2/3) == 0)
check("C7: n = 1 total = (4/3)(1 - s^2)^2, zero at s = 1", sp.simplify(tot.subs(n, 1) - sp.Rational(4, 3)*(1-s**2)**2) == 0)
check("C7: neutral body, scalar pull n/(n+2)", sp.simplify(sca.subs(s, 0) - n/(n+2)) == 0)
trial("C7a circle, s = 0", 0.0, k="undefined (no vector)")
trial("C7b circle, s = 1", 4.0)
for N in (1, 2, 3, 4): trial(f"C8 supergravity N = {N}, c = 4/N", 4/N)
# C9
b, cs, cv = sp.symbols("b c_s c_v", positive=True)
lev = lambda q: sp.limit(q*y/sp.sqrt(1+q*y**2/b**2), y, sp.oo)
check("C9: levels are sqrt(c_s) b and sqrt(c_v) b", sp.simplify(lev(cs)-sp.sqrt(cs)*b) == 0 and sp.simplify(lev(cv)-sp.sqrt(cv)*b) == 0)
trial("C9 common critical field, equal level => c_s = c_v", "free", k="undefined (p = 0)")

say("\n== 2. Round 2 ==")
cn = lambda n_: 4*(1 - np.sqrt((n_+2)/(2*(n_+1))))
s2 = sp.symbols("s2", positive=True)
r1 = next((r for r in sp.solve(sca.subs(n, 1).subs(s, sp.sqrt(s2)) - 4*s2, s2) if r.is_real and r < 1), sp.Integer(0))
check("M1: one circle, scalar = vector gives s^2 = 1 - sqrt(3)/2, c = 4 - 2 sqrt 3", sp.simplify(4*r1 - (4-2*sp.sqrt(3))) == 0)
for N in range(1, 8): trial(f"M1 common tilt, {N} circle(s)", cn(N))
mu_, md_, mp_, mn_ = 2.16, 4.67, 938.272, 939.565          # MeV, quark masses quoted from memory (PDG)
fp, fn_ = (2*mu_+md_)/mp_, (mu_+2*md_)/mn_
for N in (1, 2, 3, 4): trial(f"M2 quark-mass charge, N = {N}", 4/N*fp**2)
# equal fall: at Earth the push is level (A a0), proportional to the test body's own charge per mass
ZA = {"Ti": 22/47.867, "Pt": 78/195.084}
fT, fPt = (ZA[k_]*fp + (1-ZA[k_])*fn_ for k_ in ("Ti", "Pt"))
eta_ = 9.3603e-11/7.9*abs(fT-fPt)/(0.5*(fT+fPt))
say(f"     M2: charge per mass proton {fp:.5f}, neutron {fn_:.5f}; Ti-Pt fall difference {eta_:.1e} (error of the test about 2.7e-15)")
check("M2: excluded by equal fall by more than a factor 10", eta_ > 2.7e-14)
c14 = sp.symbols("c14", positive=True)
check("M3: G_N/G - 1 = c14/(2 - c14) > 0 for 0 < c14 < 2: extra attraction, the wrong sign for a push",
      sp.simplify(1/(1-c14/2) - 1 - c14/(2-c14)) == 0)
trial("M3 unit time-like vector", "-c14/2-type < 0", k="undefined (attracts)")
kM4 = trial("M4 half unit charge, c = 1/(16 pi)", 1/(16*np.pi))
trial("M4b rescaled field, c = 1/(8 pi)", 1/(8*np.pi))
fc = lambda Y: 2*quad(lambda t: (np.sqrt(np.exp(t)/(1+np.exp(t))) - pv(np.exp(t), 0.02))*np.exp(t), -40, np.log(Y), limit=500)[0]
d1, d2, d3 = fc(1e4), fc(1e6), fc(1e8)
say(f"     M5: Delta up to y = 1e4, 1e6, 1e8 at c = 0.02: {d1:.3f} {d2:.3f} {d3:.3f}; step expected -ln(100) = {-np.log(100):.3f}")
check("M5: the running Delta falls without limit (as -ln y)", abs((d3-d2) + np.log(100)) < 0.01)
trial("M5 one function, scalar argument sqrt(y)", "free", k="undefined (Delta = -infinity)")

say("\n== 3. Round 3: the level A is a second free number ==")
c_, A_ = sp.symbols("c A", positive=True)
D = 2*(A_**2/c_ - A_**3)
Ast = [r for r in sp.solve(sp.diff(D, A_), A_) if r != 0][0]
check("M7: d Delta/dA = 0 at A = 2/(3c)", sp.simplify(Ast - 2/(3*c_)) == 0)
check("M7: it is a maximum of the vacuum energy, not a minimum", sp.simplify(sp.diff(D, A_, 2).subs(A_, Ast)*c_) == -4)
check("M6: floor kappa^2 = 8 pi/Delta_max = 27 pi c^3", sp.simplify(8*sp.pi/D.subs(A_, Ast) - 27*sp.pi*c_**3) == 0)
cmax = lambda K: (K*K/(27*np.pi))**(1/3)
say(f"     so kappa = 1/2 needs c <= {cmax(.5):.4f}; the window needs c <= {cmax(.71):.4f}; below that every kappa above the floor is reached by some A")
for A in (0.3, 0.7, 1.0, 1.5, 3.0):
    c0 = 1/(A + 16*np.pi/A**2) ; assert abs(2*(A*A/c0-A**3) - 32*np.pi) < 1e-9
    say(f"     kappa = 1/2 with level A = {A:3.1f} a0: c = {c0:.5f}  (check kappa = {kap(c0, A):.4f})")
trial("M6 level A free", "any c <= 0.143", k="free")
check("M6: C1, C5, C7b, C8 and M1 lie above the bound for the window, whatever the level", min([1, 4, 2, 4/3] + [cn(N) for N in range(1, 40)]) > cmax(.71))
for name, c in (("c = 1", 1.), ("C6", 1/(4*np.pi)), ("C7b", 4.), ("C8 N=2", 2.), ("C8 N=3", 4/3), ("M1 n=1", cn(1)),
                ("M2 N=1", 4*fp**2), ("M2 N=2", 2*fp**2), ("M2 N=3", 4/3*fp**2), ("M2 N=4", fp**2), ("M4", 1/(16*np.pi))):
    trial(f"M7 stationary vacuum energy, {name}", c, 2/(3*c))
yy = np.logspace(-8, 8, 200001)
def rises(c, A): return bool(np.all(np.diff(yy + ps(yy, A) - pv(yy, c, A)) > 0))
say("     total pull rises with gN at the M7 point? " + ", ".join(f"c = {c:.3g}: {rises(c, 2/(3*c))}" for c in (0.0796, 0.536, 1., 4/3, 2., 4.)))

say("\n== 4. Can kappa be exactly 1/2? ==")
r, q = sp.symbols("r q", positive=True)
say("     c, A rational: kappa^2 = 4 pi c/(A^2 (1 - cA)) is pi times a rational, so kappa is never rational (Lean).")
say("     c = r/(4 pi), r rational, A = 1: kappa = 1/2 needs pi = r/(4(1-4r)), rational: impossible (Lean).")
say("     c = 1/(r + q pi), r, q rational, A = 1: kappa = 1/2 only for r = 1, q = 16 (Lean).")
check("r + q pi - 1 = 16 pi at (1, 16)", sp.simplify(4*sp.pi/(1+16*sp.pi-1)) == sp.Rational(1, 4))

say("\n== 5. Trials ==")
prior = 10 + 1 + 106 + 11
mine = len(TR); Ntot = prior + mine
hits = [t for t in TR if isinstance(t[2], float) and WIN[0] <= t[2] <= WIN[1]]
say(f"     prior {prior}, this lane {mine}, total {Ntot}; hits {len(hits)}: {[(h[0], round(h[2], 4)) for h in hits]}")
say(f"     chance of at least one hit in {Ntot} random closed forms: 1 - (6/7)^{Ntot} = 1 - {(6/7)**Ntot:.1e}; in this lane's {mine} alone: {1-(6/7)**mine:.4f}")
check("trial count: 13 + 14 + 12 + M4b = 40", mine == 40)
check("the only hit is M4", len(hits) == 1 and hits[0][0].startswith("M4"))
say(f"     M4: kappa = {kM4:.5f}, not 1/2. Same charge rule with -F^2/4 and unit charge gives {kap(1/(4*np.pi)):.3f}, with a rescaled field c = 1/(8 pi) gives {kap(1/(8*np.pi)):.3f} (M4b): the number follows the convention")
say(f"     M4: charge of a proton = {0.5*mp_/1.2209e22:.1e} units: fractional, so charge is not quantised for ordinary bodies")
say(f"     M4: gravity between about a0 and a0/c = {16*np.pi:.0f} a0 is weaker by 1 - c, that is {100/(16*np.pi):.2f} per cent")
say(f"\n{nfail[1]-nfail[0]} of {nfail[1]} checks pass"); sys.exit(1 if nfail[0] else 0)
