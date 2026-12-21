#!/usr/bin/env python3
"""SHO1: independent check of every formula in the derivation, plus the steps Lean does not certify (by sympy).
python3 sho1.py            -> sho1.out         (all checks must pass, exit 0)
python3 sho1.py --mutate   -> sho1_MUTATE.out  (Einstein coupling 8 pi G replaced by 4 pi G; must exit 1)
kappa = 1/2 is FITTED. Nothing here derives it."""
import os, re, sys
import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = "--mutate" in sys.argv
E8 = 4 if MUT else 8                       # the coupling used in Lambda c^2 = E8 pi G rho
OUT, BAD = [], []
mp.mp.dps = 30

def say(s=""):
    print(s, flush=True); OUT.append(s)
def check(name, ok, info=""):
    say(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({info})" if info else ""))
    if not ok: BAD.append(name)

say(f"SHO1 checks {'(MUTATED: 8 pi G -> 4 pi G)' if MUT else ''}")

# ------------------------------------------------------------------ A. steps Lean does not certify (sympy)
say("\nA. Steps that Lean does not certify")
x, y, z, t = X4 = sp.symbols("x y z t", real=True)
e, G, a = sp.symbols("epsilon G a", positive=True)
Phi, Psi = sp.Function("Phi")(x, y, z), sp.Function("Psi")(x, y, z)
co = (x, y, z)

def ricci_scalar(g, c4):
    n = len(c4); gi = g.inv()
    Ga = [[[sum(gi[i, l] * (sp.diff(g[l, j], c4[k]) + sp.diff(g[l, k], c4[j]) - sp.diff(g[j, k], c4[l]))
            for l in range(n)) / 2 for k in range(n)] for j in range(n)] for i in range(n)]
    def ric(j, k):
        return sum(sp.diff(Ga[i][j][k], c4[i]) - sp.diff(Ga[i][j][i], c4[k])
                   + sum(Ga[i][i][l] * Ga[l][j][k] - Ga[i][k][l] * Ga[l][j][i] for l in range(n)) for i in range(n))
    return sum(gi[j, k] * ric(j, k) for j in range(n) for k in range(n) if gi[j, k] != 0)

# A1 weak field, c = 1: g00 = -(1 + 2 e Phi), gij = (1 - 2 e Psi) delta_ij, khronon time = t
g = sp.diag(1 - 2*e*Psi, 1 - 2*e*Psi, 1 - 2*e*Psi, -(1 + 2*e*Phi))
sq = sp.sqrt((1 + 2*e*Phi) * (1 - 2*e*Psi)**3)
LR = sq * ricci_scalar(g, X4)
LR2 = sp.expand(sp.series(LR, e, 0, 3).removeO().coeff(e, 2).doit())
def EL(L, f):
    r = sp.diff(L, f)
    for q in co: r -= sp.diff(sp.diff(L, sp.diff(f, q)), q)
    for i, q in enumerate(co):
        for w in co[i:]:
            r += sp.diff(sp.diff(L, sp.diff(f, q, w)), q, w)
    return sp.simplify(sp.expand(r.doit()))
lap = lambda f: sum(sp.diff(f, q, 2) for q in co)
eP, eS = EL(LR2, Phi), EL(LR2, Psi)
check("A1 sqrt(-g) R at second order: Phi equation is 4 lap(Psi)", sp.simplify(eP - 4*lap(Psi)) == 0, str(sp.simplify(eP/4 - lap(Psi))))
check("A2 the Psi equation is 4 lap(Phi) - 4 lap(Psi), so Psi = Phi", sp.simplify(eS - 4*lap(Phi) + 4*lap(Psi)) == 0)

# A3 Y = |acceleration of the static observers|^2 = |grad Phi|^2 at leading order
lnN = sp.log(1 + 2*e*Phi) / 2
Yfull = sum(sp.diff(lnN, q)**2 for q in co) / (1 - 2*e*Psi)
gradsq = sum(sp.diff(Phi, q)**2 for q in co)
check("A3 Y = |grad Phi|^2 at leading order", sp.simplify(sp.series(Yfull, e, 0, 3).removeO().coeff(e, 2) - gradsq) == 0)

# A4 full static equation. Order counting: a and grad Phi are the same order, so -2 (J - Lambda) is second order.
# The Lambda sqrt(-g) term is dropped here, as for any isolated system. S = (1/16 pi G) Int [R - 2J] - rho Phi.
def Jof(Y, L=0): return L - 2*a**2*(sp.sqrt(Y)/a - sp.log(1 + sp.sqrt(Y)/a))
rho_m = sp.Function("rho")(x, y, z)
Lred = -(gradsq + Jof(gradsq)) / (8*sp.pi*G) - rho_m*Phi
r = -rho_m
for q in co: r -= sp.diff(sp.diff(Lred, sp.diff(Phi, q)), q)
gnorm = sp.sqrt(gradsq); mu_s = gnorm/(a + gnorm)
target = (sum(sp.diff(mu_s*sp.diff(Phi, q), q) for q in co) / (4*sp.pi*G)) - rho_m
test = Phi_test = sp.exp(x/3)*sp.cos(y) + z**2*x/5 + y*z/7
resid = (r - target).subs(Phi, test).subs(rho_m, 0).doit()
pts = [dict(zip(co, p)) for p in ((0.3, 0.7, 1.1), (-0.9, 0.2, 0.4), (1.7, -1.3, 0.6))]
rs = [abs(sp.N(resid.subs(p).subs({a: 0.37, G: 1.0}), 25)) for p in pts]
check("A4 reduced action gives div[mu grad Phi] = 4 pi G rho with mu = u/(1+u), u = |grad Phi|/a", max(rs) < 1e-12, f"max residual {float(max(rs)):.1e}")
# The reduction itself: with Psi = Phi, the second-order R part gives the same Phi equation as -2|grad Phi|^2.
u1, u2 = eP.subs(Psi, Phi).doit(), EL(-2*gradsq, Phi)
check("A5 eliminating Psi: (R part) = -2|grad Phi|^2, hence the reduced density -(1/8 pi G)|grad Phi|^2", sp.simplify(u1 - u2) == 0)

# A6 sign of the vacuum term: minisuperspace N(t), a(t) with J = J0 constant and matter density rho
N, s = sp.Function("N")(t), sp.Function("s")(t)
J0, rh = sp.symbols("J0 rho_v", positive=True)
gF = sp.diag(s**2, s**2, s**2, -N**2)
RF = sp.simplify(ricci_scalar(gF, X4))
LF = N*s**3*(RF - 2*J0)
def ELt(L, f):
    d1, d2 = sp.diff(f, t), sp.diff(f, t, 2)
    return sp.diff(L, f) - sp.diff(sp.diff(L, d1), t) + sp.diff(sp.diff(L, d2), t, 2)
con = sp.simplify(ELt(LF, N).doit().subs(N, 1).doit())
H2 = sp.solve(sp.Eq(con, 0), sp.diff(s, t)**2)[0] / s**2
check("A6 a constant J0 in R - 2J gives H^2 = J0/3, positive for J0 > 0 (c = 1)", sp.simplify(H2 - J0/3) == 0, f"H^2 = {sp.simplify(H2)}")
rho_from_J = sp.solve(sp.Eq(J0/3, 8*sp.pi*G*rh/3), J0)[0]
check("A7 with Friedmann H^2 = 8 pi G rho/3: J0 = 8 pi G rho, the factor used below", sp.simplify(rho_from_J - E8*sp.pi*G*rh) == 0, f"J0 = {rho_from_J}, used {E8} pi G rho")

# A8 the operative action carries the law as P.A - W(K|P|); its value at A = 0 is zero, and it equals -(J - Lambda)/(2K)
p, A, K = sp.symbols("p A K", positive=True)
W = (a**2/K)*(-K*p/a - sp.log(1 - K*p/a))
ps = sp.solve(sp.diff(p*A - W, p), p)[0]
val = sp.simplify((p*A - W).subs(p, ps))
check("A8 max over P of P.A - W = (a^2/K)[u - ln(1+u)] = -(J - Lambda)/(2K)",
      abs(sp.N((val + Jof(A**2)/(2*K)).subs({a: 0.4, A: 1.3, K: 2.1}))) < 1e-12)

# ------------------------------------------------------------------ B. formulas certified in Lean, checked numerically
say("\nB. Formulas certified in Lean, checked by other means")
mu = lambda v: v/(1+v)
Jn = lambda Y, L, aa: L - 2*aa**2*(mp.sqrt(Y)/aa - mp.log(1+mp.sqrt(Y)/aa))
def Delta(m, X, brk=()):
    return 2*mp.quad(lambda v: v*(1-m(v)), [0] + sorted(b for b in brk if 0 < b < X) + [X])
for u in (0.2, 1, 7.5):
    d = mp.diff(lambda Y: Jn(Y, 3, mp.mpf("0.8")), (mp.mpf("0.8")*u)**2)
    check(f"B1 J_Y = -(1 - mu) at u = {u}", abs(d + 1 - mu(mp.mpf(u))) < 1e-12)
Gn, cn, a0n, Kpi = mp.mpf("0.7"), mp.mpf("1.3"), mp.mpf("0.9"), 8*mp.pi
ag = a0n/cn**2
pv, qv = [mp.mpf(k) for k in ("0.4", "-1.1", "0.3")], [mp.mpf(k) for k in ("0.9", "0.2", "-0.5")]
def Lden(tt):
    n2 = sum((i+tt*j)**2 for i, j in zip(pv, qv))
    return -(n2 + cn**4*Jn(n2/cn**4, 2, ag))/(Kpi*Gn)
pn = mp.sqrt(sum(i*i for i in pv)); dot = sum(i*j for i, j in zip(pv, qv))
check("B2 first variation = -(1/4 pi G) mu(|p|/a0) <p,q>", abs(mp.diff(Lden, 0) + mu(pn/a0n)*dot/(4*mp.pi*Gn)) < 1e-12)
gN = mp.mpf("0.37"); gg = (gN + mp.sqrt(gN**2 + 4*gN*a0n))/2
check("B3 g^2 = gN (g + a0) solves mu(g/a0) g = gN", abs(mu(gg/a0n)*gg - gN) < 1e-20)

m3 = lambda v: v/(1+v**3)**(mp.mpf(1)/3)       # another shape, ended with a jump at X = 5
aa, Xe = mp.mpf("0.8"), mp.mpf(5)
Jint = mp.quad(lambda Y: m3(mp.sqrt(Y)/aa) - 1, [0, aa**2, aa**2*Xe**2])
check("B4 J(0) - J(end) = a^2 Delta(X) for another shape (n = 3)", abs(-Jint - aa**2*Delta(m3, Xe)) < 1e-10, f"Delta = {mp.nstr(Delta(m3, Xe), 8)}")
cutm = lambda v: mu(v) if v < 9 else mp.mpf(1)
check("B5 a law cut at X = 9 has the same Delta at 9 and at 500", abs(Delta(cutm, 500, (9,)) - Delta(mu, 9)) < 1e-12)
for X in (0.5, 10, 54.278, 1000):
    check(f"B6 Delta({X}) = 2(X - ln(1+X))", abs(Delta(mu, mp.mpf(X), (1, 10, 100)) - 2*(mp.mpf(X) - mp.log(1+mp.mpf(X)))) < 1e-10)
check("B7 Delta grows like 2X", abs(2*(mp.mpf(10)**8 - mp.log(1+mp.mpf(10)**8))/mp.mpf(10)**8 - 2) < 1e-6)

Xof = lambda k: mp.findroot(lambda X: 2*(X - mp.log(1+X)) - E8*mp.pi/k**2, (mp.mpf("1e-3"), mp.mpf(E8*15)/k**2 + 10), solver="anderson", tol=1e-20)
Xh = Xof(mp.mpf(1)/2)
check("B8 kappa = 1/2 means Delta = 32 pi", abs(E8*mp.pi/mp.mpf("0.25") - 32*mp.pi) < 1e-20)
check("B9 kappa = 1/2 -> 54.27 < X < 54.29", 54.27 < Xh < 54.29, f"X = {mp.nstr(Xh, 10)}")
X1, X2 = Xof(mp.mpf("0.71")), Xof(mp.mpf("0.47"))
check("B10 kappa 0.47 to 0.71 -> X inside (28, 62)", 28 < X1 < X2 < 62, f"X = {mp.nstr(X1, 6)} to {mp.nstr(X2, 6)}")
say("     the trade, one X for each kappa: " + ", ".join(f"kappa {k} -> X {mp.nstr(Xof(mp.mpf(k)), 5)}" for k in ("0.1", "0.3", "0.5", "1", "3", "10")))

Dexp = Delta(lambda v: 1 - mp.e**(-v), mp.inf, (1, 10))
check("B11 exponential shape: Delta = 2, kappa^2 = 4 pi", abs(Dexp - 2) < 1e-12 and abs(E8*mp.pi/Dexp - 4*mp.pi) < 1e-10, f"kappa = {mp.nstr(mp.sqrt(E8*mp.pi/Dexp), 6)}")
xr = lambda s: s**2/(1 - mp.e**(-s))
def mu_rar(v):                                   # direct inversion at fixed x, bisection
    if v < mp.mpf("1e-12"): return v
    lo, hi = mp.mpf(0), mp.sqrt(v) + v + 1
    for _ in range(70):
        mid = (lo+hi)/2
        if xr(mid) < v: lo = mid
        else: hi = mid
    return 1 - mp.e**(-(lo+hi)/2)
mp.mp.dps = 18
DR = Delta(mu_rar, 2500, (0.01, 0.1, 1, 5, 20, 60, 150, 400, 1000))
mp.mp.dps = 30
DRc = 4*mp.pi**4/15
check("B12 RAR kernel, integrated in x: Delta = 4 pi^4/15", abs(DR - DRc) < 1e-8, f"{mp.nstr(DR, 12)} against {mp.nstr(DRc, 12)}")
check("B13 RAR kernel: kappa^2 = 30/pi^3", abs(E8*mp.pi/DRc - 30/mp.pi**3) < 1e-20, f"kappa = {mp.nstr(mp.sqrt(E8*mp.pi/DRc), 6)}")

# B14 end-to-end in SI, with round inputs that carry no meaning
Gs, cs, rs_ = mp.mpf("6.6743e-11"), mp.mpf("2.99792458e8"), mp.mpf("5.9e-27")
kap = mp.mpf("0.62"); a0s = kap*cs*mp.sqrt(Gs*rs_); ags = a0s/cs**2
Lam = ags**2*Delta(mu, Xof(kap), (1, 10))
check("B14 SI round trip: J(0) c^2 = 8 pi G rho, and J vanishes at the end", abs(Lam*cs**2/(8*mp.pi*Gs*rs_) - 1) < 1e-12
      and abs(Jn((ags*Xof(kap))**2, Lam, ags)/Lam) < 1e-12)

# ------------------------------------------------------------------ C. the Lean files
say("\nC. Lean files")
rd = lambda f: open(os.path.join(HERE, f), encoding="utf-8").read()
src, comp = rd("SHO1.lean"), rd("compile.txt")
names = re.findall(r"^theorem (\S+)", src, re.M)
ax = dict(re.findall(r"^'SHO1\.(\S+)' depends on axioms: \[(.*)\]", comp, re.M))
code = re.sub(r"/-.*?-/", "", src, flags=re.S)
check("C1 SHO1.lean compiled: exit 0, no error, no warning", comp.rstrip().endswith("exit 0") and "error" not in comp and "warning" not in comp)
check("C2 axioms printed for every theorem, only the three allowed", set(ax) == set(names) and all(set(v.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"} for v in ax.values()), f"{len(names)} theorems")
check("C3 no sorry, native_decide or axiom in the code", not re.search(r"\bsorry\b|native_decide|^axiom\b", code, re.M))
own, cur = [], None
for line in rd("SHO1_MUTATE.lean").split("\n"):
    mm = re.match(r"theorem (\S+)", line)
    if mm: cur = mm.group(1)
    own.append(cur)
cm = rd("compile_MUTATE.txt")
hit = {own[int(k)-1] for k in re.findall(r"SHO1_MUTATE\.lean:(\d+):\d+: error", cm)}
tw = {n for n in own if n and n.endswith("_MUT")}
check("C4 every mutated twin fails, and nothing else fails", hit == tw and cm.rstrip().endswith("exit 1"), f"{len(hit)} of {len(tw)} twins fail")

say(f"\n{'ALL PASS' if not BAD else 'FAILED: ' + '; '.join(BAD)}")
rc = 1 if BAD else 0
say(f"exit {rc}")
open(os.path.join(HERE, "sho1_MUTATE.out" if MUT else "sho1.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(rc)
