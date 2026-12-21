#!/usr/bin/env python3
"""SHO10: ways out for the zero-energy postulate, one premise changed at a time.
Run: python3 sho10.py            -> sho10.out (exit 0 if all pass)
     python3 sho10.py MUTATE     -> sho10_MUTATE.out (Einstein factor halved and clock sign flipped; must exit 1)
"""
import sys
import numpy as np
import sympy as sp
from scipy.integrate import quad, solve_ivp
from scipy.linalg import eigh
from scipy.optimize import brentq

MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"
EIGHTPI = 4*np.pi if MUT else 8*np.pi
CS = -1 if MUT else 1                       # sign of the acceleration term in the clock action
out = open("sho10_MUTATE.out" if MUT else "sho10.out", "w")
nfail = [0, 0]
def say(*a):
    s = " ".join(str(x) for x in a); print(s); out.write(s + "\n")
def check(name, ok):
    nfail[1] += 1
    if not ok: nfail[0] += 1
    say(("PASS " if ok else "FAIL ") + name)
kappa = lambda D: np.sqrt(EIGHTPI/D) if D > 0 else float("nan")
gap = lambda X: 2*(X - np.log1p(X))
D_HALF = 32*np.pi
FOOT = {"canonical": (9.3603e-11, 21.7, 27.0), "alt": (1.1312e-10, 22.9, 24.6)}   # a0 SI, L* window in pc
G, MSUN, PC, C = 6.6743e-11, 1.98892e30, 3.0856776e16, 299792458.0
# alt a0 from the ratio of the CQ1 (a0/c)^2 entries, 1.42e-37 / 9.75e-38
say("SHO10", "MUTATE" if MUT else "main")

# ---------------------------------------------------------------- 1. clock condition, from the action
say("\n== 1. Clock condition derived from the action ==")
z, zd, f, B, k, lam, a, w2 = sp.symbols("z zd f B k lam a w2")
# N = 1+f, N_i = d_i B, gamma = e^{2z} delta.  Per plane wave: K_ij K^ij = 3 zd^2 + 2 zd k^2 B + k^4 B^2 (d^2 -> -k^2),
# K = 3 zd + k^2 B, sqrt(gamma) N R -> k^2 (4 f z + 2 z^2), acceleration term a (df)^2 -> a k^2 f^2
L2 = 3*zd**2 + 2*zd*k**2*B + k**4*B**2 - lam*(3*zd + k**2*B)**2 + k**2*(4*f*z + CS*a*f**2 + 2*z**2)
sol = sp.solve([sp.diff(L2, B), sp.diff(L2, f)], [B, f], dict=True)[0]
Lr = sp.simplify(L2.subs(sol))
kin = sp.factor(sp.simplify(sp.diff(Lr, zd, 2)/2))
pot = sp.factor(sp.simplify(sp.diff(Lr, z, 2)/2))
say("  kinetic", kin, "| potential", pot)
check("kinetic coefficient 2(3 lam-1)/(lam-1), no ghost for lam > 1", sp.simplify(kin - 2*(3*lam-1)/(lam-1)) == 0)
check("potential coefficient -2 k^2 (2-a)/a: stable iff 0 < a < 2", sp.simplify(pot + 2*k**2*(2-a)/a) == 0)
# stiffness from the law: L_law(|A|) with dL/dx = 2p.  Second derivatives: along 2p', across 2p/x
X1, X2 = sp.symbols("X1 X2", positive=True); Lf = sp.Function("Lf")
Lq = Lf(sp.sqrt(X1**2 + X2**2)); xx = sp.symbols("xx", positive=True)
check("across stiffness = L'/x (= 2p/x), along = L'' (= 2p')",
      sp.simplify((sp.diff(Lq, X2, 2).doit()).subs(X2, 0).doit() - sp.diff(Lf(X1), X1)/X1) == 0)

# ---------------------------------------------------------------- 2. M3
say("\n== 2. M3: many-valued W ==")
P, s, x, p0 = sp.symbols("P s x p0", positive=True); pf = sp.Function("p"); Gf = sp.Function("G")
Laux = P*x - s*P + Gf(s)
check("M3a stationary point: s = |A|, P = p(s), with G' = p", sp.diff(Laux, P) == x - s and sp.diff(Laux, s) == -P + sp.diff(Gf(s), s))
H = sp.hessian(Laux, (P, s))
check("M3a the pair (P, s) is always a saddle (det Hessian = -1): neither a maximum nor a minimum", H.det() == -1)
# M3c: moving s, dielectric coupling
chi, U = sp.Function("chi"), sp.Function("U"); Y = sp.symbols("Y", positive=True)
hess = sp.diff(U(s), s, 2) - Y*sp.diff(chi(s), s, 2)/2       # > 0 for s at an energy minimum at fixed field
Fst = sp.diff(U(s), s) - Y*sp.diff(chi(s), s)/2
dsdY = -sp.diff(Fst, Y)/sp.diff(Fst, s)
check("M3c d chi/d(x^2) = chi'^2/(2 Hessian) >= 0: 1 - mu rises, so not even the low-field law exists",
      sp.simplify(sp.diff(chi(s), s)*dsdY - sp.diff(chi(s), s)**2/(2*hess)) == 0)

# ---------------------------------------------------------------- 3. M4
say("\n== 3. M4: protection by L* ==")
say("  P equation, short wave along the field: dp = d da/(1 + d L^2 k^2/2), d = p'(x); so 2/a(k) = 1/d + L^2 k^2/2 =: M, health is M > 1")
d, L = sp.symbols("d L"); aeff = 2*d/(1 + d*L**2*k**2/2)
check("2/a = 1/d + L^2k^2/2", sp.simplify(2/aeff - (1/d + L**2*k**2/2)) == 0)

def Lcrit(xs, p, dp, n):
    """smallest L*/r_M keeping M-1 > 0 for radial modes on the falling stretch; Dirichlet where d = 0 (1/d -> infinite)."""
    xg = np.linspace(xs[0], xs[1], 20001); rr = (xg - p(xg))**-0.5
    r = np.linspace(rr[-1], rr[0], n+2)[1:-1]; h = r[1]-r[0]
    xr = np.interp(r, rr[::-1], xg[::-1])
    V = 1 + 1/np.maximum(-dp(xr), 1e-300)
    # K = -(1/r^2) d r^2 d + 2/r^2, symmetrised with weight r^2
    rp, rm = r + h/2, r - h/2
    K = np.diag((rp**2 + rm**2)/h**2 + 2.0) - np.diag(rp[:-1]**2/h**2, 1) - np.diag(rp[:-1]**2/h**2, -1)
    # largest mu with V r^2 u = mu K u ; scale by sqrt(V) r
    q = np.sqrt(V)*r
    mu = eigh(np.linalg.inv(K)*np.outer(q, q), eigvals_only=True, subset_by_index=[n-1, n-1])[0]
    return np.sqrt(2*mu)

S = lambda t: np.where(t <= 0, 0, np.where(t >= 1, 1, 3*t**2 - 2*t**3)); dS = lambda t: np.where((t <= 0) | (t >= 1), 0, 6*t*(1-t))
def cubic(x1, w):
    b = lambda q: q/(1+q); p = lambda q: b(q)*(1 - S((q-x1)/w)); dp = lambda q: (1-S((q-x1)/w))/(1+q)**2 - b(q)*dS((q-x1)/w)/w
    xt = brentq(dp, x1 + 1e-9*w, x1 + 0.45*w)              # peak of p
    D = gap(x1) + 2*quad(p, x1, x1+w)[0]
    return p, dp, (xt, x1+w), D
rM = lambda M, a0: np.sqrt(G*M*MSUN/a0)/PC
say("  M4b cubic end, law kept to x1; w set by kappa = 1/2.  L* needed (pc) by mass, point mass:")
need = {}
for x1 in (5., 28., 45., 53.):
    w = brentq(lambda w: cubic(x1, w)[3] - D_HALF, 1e-3, 400)
    p, dp, xs, D = cubic(x1, w); l1, l2 = Lcrit(xs, p, dp, 300), Lcrit(xs, p, dp, 600); need[x1] = l2
    say(f"   x1={x1:5.1f} w={w:7.3f} D/32pi={D/D_HALF:.4f} L*/r_M={l2:.5f} (n=300: {l1:.5f}) | " + " ".join(
        f"1e{m}: {l2*rM(10.**m, FOOT['canonical'][0]):.3g}" for m in (8, 9, 10, 11, 12)))
rM11 = rM(1e11, FOOT["canonical"][0])
check("M4b gradual end (law kept to 28 or less) needs L* above the 27 pc ceiling at 1e11 solar masses", min(need[5.], need[28.])*rM11 > 27)
say("  M4b, steep ends: largest w that L* in the window protects")
for foot, (a0, Llo, Lhi) in FOOT.items():
    for M in (1e9, 1e10, 1e11, 1e12):
        t = []
        for LL in (Llo, Lhi):
            g_ = lambda lw: Lcrit(cubic(50., np.exp(lw))[2], *cubic(50., np.exp(lw))[:2], 200)*rM(M, a0) - LL
            t.append(np.exp(brentq(g_, np.log(1e-2), np.log(300.), xtol=1e-3)) if g_(np.log(1e-2)) < 0 < g_(np.log(300.)) else float("nan"))
        say(f"   {foot:9s} M={M:.0e}: w <= {t[0]:.2f} (L*={Llo}) , {t[1]:.2f} (L*={Lhi}) a0")
# M4a smooth end and power tail: L needed grows without bound as the edge is resolved
def smooth(x1, w):
    e = lambda t: np.where(t > 0, np.exp(-1/np.maximum(t, 1e-9)), 0); T = lambda t: e(t)/(e(t)+e(1-t))
    b = lambda q: q/(1+q); p = lambda q: b(q)*(1-T((q-x1)/w))
    return p
p = smooth(28., brentq(lambda w: gap(28.) + 2*quad(smooth(28., w), 28., 28.+w)[0] - D_HALF, 1, 200)); 
wS = brentq(lambda w: gap(28.) + 2*quad(smooth(28., w), 28., 28.+w)[0] - D_HALF, 1, 200); dpn = lambda q: (p(q+1e-5)-p(q-1e-5))/2e-5
seq = []
for cut in (0.3, 0.1, 0.05, 0.03, 0.02):
    seq.append(Lcrit((28.+0.15*wS, 28.+wS*(1-cut)), p, dpn, 500))
say("  M4a smooth end: L*/r_M needed with the last 30,10,5,3,2 % of the end left out:", " ".join(f"{q:.3g}" for q in seq))
check("M4a: the needed L* runs away as the edge is included (no L* protects a smooth end)", seq[-1] > 30*seq[1])
tail = []
for xm in (1e2, 1e3, 1e4):
    pt = lambda q: 50*q**-1.5; tail.append(Lcrit((60., xm), pt, lambda q: -75*q**-2.5, 500))
say("  M4a power tail p = 50 x^-1.5, cut at x = 1e2, 1e3, 1e4: L*/r_M needed", " ".join(f"{q:.3g}" for q in tail))
check("M4a: power tail likewise", tail[2] > 5*tail[0])

# M4c sharp end with L*
def sharp(X, Lr):
    """static profile. Returns r0, rj, p_j, p'_j and outer solution. s = X stretch from r0 (p = 0), then law branch."""
    r0 = X**-0.5
    def seg(r, u): return [u[1], 2/Lr**2*(X - r**-2 - u[0]) - 2*u[1]/r + 2*u[0]/r**2]
    size = (3*Lr**2/(2*X*r0**2))**(1/3)*r0
    sg = solve_ivp(seg, (r0, r0+4*size), [0, 0], rtol=1e-10, atol=1e-13, dense_output=True, max_step=size/50)
    def fate(rj):
        u0 = sg.sol(rj)
        if u0[0] >= X/(1+X): return 1, None
        def lawb(r, u): return [u[1], 2/Lr**2*(u[0]/(1-u[0]) - r**-2 - u[0]) - 2*u[1]/r + 2*u[0]/r**2]
        up = lambda r, u: u[0] - (1 - 1e-4/(1+X)); up.terminal = True
        dn = lambda r, u: u[1] + 1e-3*abs(u0[1]); dn.terminal = True
        so = solve_ivp(lawb, (rj, rj+3*size), u0, events=[up, dn], rtol=1e-9, atol=1e-12, method="LSODA", max_step=size/50)
        return (1 if len(so.t_events[0]) else -1), so
    lo, hi = r0+1e-6*size, r0+4*size
    for q in np.linspace(0.02, 4, 200):
        if fate(r0+q*size)[0] > 0: hi = r0+q*size; break
        lo = r0+q*size
    for _ in range(45):
        mid = (lo+hi)/2
        if fate(mid)[0] > 0: hi = mid
        else: lo = mid
    return r0, lo, sg.sol(lo), fate(lo)[1], size, sg
def spectrum(X, Lr, release, n=700):
    r0, rj, uj, so, size, sg = sharp(X, Lr)
    r = np.linspace(r0, rj + 1.0*size, n+2)[1:-1]; h = r[1]-r[0]
    V = np.full(n, -1.0)
    o = r > rj
    po = np.interp(r[o], so.t, so.y[0]); lawp = (lambda y: (-y+np.sqrt(y*y+4*y))/2)(r[o]**-2)
    far = r[o] > so.t[-1]; po[far] = lawp[far]
    sv = po/(1-po); V[o] = (1+sv)**2 - 1
    sj = uj[0]/(1-uj[0])
    if release:                                          # point term shared by the two nodes around the jump
        i = np.searchsorted(r, rj) - 1; wt = (rj - r[i])/h; st = (X - sj)/abs(uj[1])/h
        V[i] -= (1-wt)*st; V[i+1] -= wt*st
    rp, rm = r+h/2, r-h/2
    A = np.diag((Lr**2/2*((rp**2+rm**2)/h**2 + 2) + V*r**2)/r**2) 
    od = -Lr**2/2*rp[:-1]**2/h**2/(r[:-1]*r[1:]); A += np.diag(od, 1) + np.diag(od, -1)
    return eigh(A, eigvals_only=True, subset_by_index=[0, 0])[0], (rj-r0), uj[0], sj
say("  M4c sharp end X = 54.278 with L* = 21.7 pc (canonical): lowest eigenvalue of M - 1, jump place held / released")
X = brentq(lambda X: gap(X) - D_HALF, 1, 100); held, rel = {}, {}
for M in (1e8, 1e9, 1e10, 1e11, 1e12):
    Lr = 21.7/rM(M, FOOT["canonical"][0])
    try:
        e0, th, pj, sj = spectrum(X, Lr, False); e1 = spectrum(X, Lr, True)[0]
        e0b, e1b = spectrum(X, Lr, False, 1400)[0], spectrum(X, Lr, True, 1400)[0]
        held[M], rel[M] = e0, e1
        say(f"   M={M:.0e}: layer {th*rM(M, FOOT['canonical'][0]):.1f} pc at r={X**-0.5*rM(M, FOOT['canonical'][0]):.0f} pc, p at jump {pj:.3f}, s jumps {sj:.2f} -> {X:.2f}; lowest: held {e0:.3f} (finer grid {e0b:.3f}), released {e1:.3g} ({e1b:.3g})")
    except Exception as ex: say(f"   M={M:.0e}: no profile found ({type(ex).__name__})")
check("M4c: profile exists and is stable with the jump place held, 1e9 to 1e11", all(held.get(m, -1) > 0 for m in (1e9, 1e10, 1e11)))
check("M4d: the same profile is unstable once the jump place can respond", all(rel.get(m, 1) < 0 for m in (1e9, 1e10, 1e11)))
q = np.linspace(1e-3, X/(1+X)-1e-6, 2000); dW = (-q - np.log1p(-q)) - (X*q - gap(X)/2)
check("M4d: W(law branch) > W(end branch) at every shared p, so there is no balanced wall", dW.min() > 0)
say(f"   at p = 0 the ended state lies below the law state by gap(X)/2 = {gap(X)/2:.3f}: under P1 + P2 the law state is the higher one")

# ---------------------------------------------------------------- 4. M5, M6c
say("\n== 4. M5 and M6: carriers beside Newton ==")
ps = lambda y: (y**1.5/(1+y**1.5))**(1/3); pv = lambda y, c: c*y/np.sqrt(1+c*c*y*y)
Lam = lambda y, c: 2*((1+y**1.5)**(2/3) - 1 - (np.sqrt(1+c*c*y*y)-1)/c) + (ps(y)-pv(y, c))**2
def Dnum(c, Y=1e10):
    f = lambda t: (ps(np.exp(t)) - pv(np.exp(t), c))*np.exp(t)
    return 2*quad(f, -40, np.log(Y), limit=2000, epsabs=1e-9)[0]
for c in (0.02, 0.1, 0.5): say(f"   c={c}: Delta numeric {Dnum(c):.4f}, closed form 2(1/c-1) = {2*(1/c-1):.4f}")
check("M5d Delta = 2(1/c - 1)", all(abs(Dnum(c) - 2*(1/c-1)) < 2e-3*(2/c) for c in (0.02, 0.1, 0.5)))
yy, cc = sp.symbols("yy cc", positive=True)
Ps = (yy**sp.Rational(3, 2)/(1+yy**sp.Rational(3, 2)))**sp.Rational(1, 3); Pv = cc*yy/sp.sqrt(1+cc**2*yy**2)
Ls = 2*((1+yy**sp.Rational(3, 2))**sp.Rational(2, 3) - 1 - (sp.sqrt(1+cc**2*yy**2)-1)/cc) + (Ps-Pv)**2
res = sp.diff(Ls, yy) - 2*(Ps-Pv)*(1+sp.diff(Ps-Pv, yy))
check("M5d sector Lagrangian obeys dL = 2 p dx, x = y + p", all(abs(sp.N(res.subs({yy: q, cc: sp.Rational(1, 50)}), 30)) < 1e-20 for q in (sp.Rational(1, 3), 5, 700)))
c = lambda K: K*K/(EIGHTPI/2 + K*K)
say("   c for kappa = 0.47, 0.5, 0.71:", *(f"{c(K):.4f}" for K in (0.47, 0.5, 0.71)))
check("M5d kappa(c) round trip at 1/2", abs(np.sqrt(8*np.pi/(2*(1/c(0.5)-1))) - 0.5) < 1e-12)
y = np.logspace(-6, 9, 4000); c5 = c(0.5)
check("M5d both carriers rise with gN, and total g rises with gN",
      np.all(np.diff(ps(y[y < 1e6])) > 0) and np.all(np.diff(pv(y[y < 1e6], c5)) > 0) and np.all(np.diff(y+ps(y)-pv(y, c5)) > 0))
E, Bm = sp.symbols("E Bm"); LBI = 1 - sp.sqrt(1 - E**2 + Bm**2)
e1 = sp.simplify(sp.diff(LBI, E, 2)); e2 = sp.simplify(sp.diff(LBI, E)/E); m1 = sp.simplify(-sp.diff(LBI, Bm, 2).subs(Bm, 0))
check("M5d vector: positive electric (along, across) and magnetic coefficients for |E| < 1",
      all(float(q.subs({Bm: 0, E: v})) > 0 for q in (e1, e2, m1) for v in (sp.Rational(1, 100), sp.Rational(1, 2), sp.Rational(99, 100))))
for foot, (a0, *_ ) in FOOT.items():
    ysat = G*MSUN/(9.58*1.496e11)**2/a0; dp_ = ps(ysat) - pv(ysat, c5)
    say(f"   {foot}: at Saturn y = {ysat:.3g}, left-over pull {dp_*a0:.2e} m/s^2")
    check(f"M5d monopole pull at Saturn below 1e-15 m/s^2 ({foot})", abs(dp_*a0) < 1e-15)
# equivalence principle if the vector couples to baryon number
BmuTi, BmuPt = 47.918/47.867, 195.117/195.084
for foot, (a0, *_ ) in FOOT.items():
    eta = a0*abs(BmuTi*1.0 - BmuPt)/7.9; say(f"   {foot}: baryon-number coupling gives eta(Ti,Pt) = {eta:.1e}; MICROSCOPE error about 2.7e-15")
check("M5d baryon-number coupling is excluded by MICROSCOPE at 3 sigma or more (both footings)", all(a0*abs(BmuTi-BmuPt)/7.9 > 3*2.7e-15 for a0, *_ in FOOT.values()))
# cosmology of the vector
H0 = 67.4e3/(1e6*PC); rb = 0.049*3*H0**2/(8*np.pi*G); rr = 9.1e-5*3*H0**2/(8*np.pi*G); Mpc = 1e6*PC
pro = lambda R, zz: 0.5*4*np.pi*G*c5*rb*(R/C)**2*rb*(1+zz)**6/(rr*(1+zz)**4)
say(f"   M5e constant mass: vector energy/radiation, range 1 Mpc: today {pro(Mpc,0):.1e}, z=1100 {pro(Mpc,1100):.1e}, z=4e8 {pro(Mpc,4e8):.1e}")
Rmax = Mpc*np.sqrt(0.05/pro(Mpc, 4e8)); say(f"   M5e range allowed by 5 % of radiation at z = 4e8: {Rmax/PC:.2g} pc")
check("M5e a constant mass fails: allowed range is far below a galaxy", Rmax/PC < 100)
qua = lambda R: 0.75*3*4*np.pi*G*c5*rb*(R/C)**2*rb/rr
Vcos = lambda R: 3*4*np.pi*G*c5*rb*(R/C)**2; Vgal = c5*G*1e11*MSUN/(1e4*PC)/C**2
for R in (1., 10., 100.): say(f"   M5f quartic, cosmic range {R:g} Mpc: vector/radiation at all z {qua(R*Mpc):.1e}; range inside a 1e11 galaxy at 10 kpc about {1e3*R*min(1, Vcos(R*Mpc)/Vgal):.3g} kpc")
check("M5f quartic passes the 5 % radiation limit with galaxy range above 10 kpc for a cosmic range of 10 Mpc", qua(10*Mpc) < 0.05 and 1e4*min(1, Vcos(10*Mpc)/Vgal) > 10)
A0, u0, u1 = sp.symbols("A0 u0 u1", positive=True); LQ = ((A0+u0)**2 - u1**2)**2/4
check("M5f quartic term around a clock-like background: signs of a healthy massive vector (+ for dA0, - for dAi)",
      sp.diff(LQ, u0, 2).subs({u0: 0, u1: 0}) == 3*A0**2 and sp.simplify(sp.diff(LQ, u1, 2).subs({u0: 0, u1: 0}) + A0**2) == 0)
# M5g
rar = lambda y: y/np.expm1(np.sqrt(y)); yp = brentq(lambda t: t*np.exp(t)/(np.expm1(t)) - 2, 0.5, 3)**2; pk = rar(yp)
base = 2*quad(lambda y: rar(y)-pk, 0, yp)[0]      # Delta = base + 2 pk * (pk/c) for level pk, vector pk*BI(c y/pk)
cg = 2*pk**2/(D_HALF*(EIGHTPI/(8*np.pi)) - base)
say(f"   M5g RAR scalar level at p = {pk:.4f} from gN = {yp:.3f}; Delta = {base:.4f} + {2*pk**2:.4f}/c; kappa = 1/2 at c = {cg:.4f}")
ygal = np.logspace(-2, 1, 300); psg = np.where(ygal < yp, rar(ygal), pk); pvg = cg*ygal/np.sqrt(1+(cg*ygal/pk)**2)
dev = np.max(np.abs((ygal+psg-pvg)/(ygal+rar(ygal))-1)); devs = np.max(np.abs((ygal+ps(ygal)-pv(ygal, c5))/(ygal+rar(ygal))-1))
say(f"   largest change of g against the RAR kernel for gN 0.01 to 10: M5g {100*dev:.1f} %, M5d {100*devs:.1f} %")
check("M5g stays within 5 % of the RAR kernel over the galaxy range", dev < 0.05)
# M5c
v2sun, v2gal = np.sqrt(G*MSUN*9.36e-11), np.sqrt(G*6e10*MSUN*9.36e-11)
say(f"   M5c depth scale of phi, sqrt(G M a0): Sun {v2sun:.2e}, Galaxy {v2gal:.2e} m^2/s^2 (ratio {v2gal/v2sun:.1e}): the host sets phi at the Sun")
check("M5c the Sun cannot switch its own pull off while the Galaxy's stays on", v2gal/v2sun > 1e4)
# M6
for cx in (0.02, 0.1, 0.5):
    yy_ = np.logspace(-3, 9, 200001); pp = ps(yy_) - pv(yy_, cx); neg = yy_[pp < 0]
    say(f"   M6c c={cx}: Delta {2*(1/cx-1):.2f}, kappa {kappa(2*(1/cx-1)):.3f}; mu > 1 for gN from {neg[0]:.3g} up; lowest p {pp.min():.3g}; pull lost at gN = 1: {100*cx/(1+ps(1.)):.1f} %")
def m6b(A, x1=5., w=10.):
    b = lambda q: q/(1+q)*(1-S((q-x1)/w)) - A*np.sin(np.pi*np.clip((q-x1-w)/60, 0, 1))**2
    q = np.linspace(1e-6, 100, 400001); v = b(q); return 2*np.sum((v[1:]+v[:-1])/2)*(q[1]-q[0]), np.min(np.diff(q-v)/np.diff(q)), v.min()
for A in (0., 0.1, 0.2): D, el, mn = m6b(A); say(f"   M6b bump A={A}: Delta {D:.3f}, smallest d(x mu)/dx {el:.3f}, lowest p {mn:.3f} (across stiffness 2p/x < 0 there)")
check("M6b static health holds with mu > 1 and Delta moves freely", m6b(0.2)[1] > 0 and m6b(0.)[0] - m6b(0.2)[0] > 10)

# ---------------------------------------------------------------- 5. M7
say("\n== 5. M7: zero of energy at singled-out points of the adopted law ==")
x_f = brentq(lambda q: 2*gap(q) - q*q, 0.5, 10); x_g = brentq(lambda q: q*q/(1+q) - gap(q), 0.5, 50) if (0.25/1.5-gap(.5))*(2500/51-gap(50)) < 0 else None
tr = {"d) x = 1": 1., "e) gN = 1": (1+5**.5)/2, "f) sector = static energy": x_f, "g) stored = gap": x_g, "h) a_L = 1": 2**.5-1}
hits = 0; vals = []
for n, X_ in tr.items():
    if X_ is None: say(f"   {n}: no solution for x > 0"); continue
    D = gap(X_); vals.append(D); hits += 0.47 <= kappa(D) <= 0.71; say(f"   {n}: X = {X_:.4f}, Delta = {D:.4f}, kappa = {kappa(D):.3f}")
f_ = lambda t: 2*rar(t)*1.0
Dj = 2*quad(rar, 0, yp)[0] + pk**2; vals.append(Dj); hits += 0.47 <= kappa(Dj) <= 0.71
say(f"   j) RAR peak: gN = {yp:.4f}, Delta = {Dj:.4f}, kappa = {kappa(Dj):.3f}")
say("   a) x = 0: Delta = 0, no dark energy, kappa undefined; b), c) x = infinity (p of the adopted law peaks only there): kappa = 0; i) x^2 = gap: no solution (gap < x^2); c1) c = 1: Delta = 0")
q = np.linspace(1e-3, 200, 20000); check("M7 i) gap(x) < x^2 for all x > 0", np.all(gap(q) < q*q))
check("M7 kappa at X = 1 equals sqrt(4 pi/(1 - ln 2))", abs(kappa(gap(1.)) - np.sqrt(4*np.pi/(1-np.log(2)))) < 1e-9)
check("M7 no singled-out point lands in the window 0.47 to 0.71", hits == 0)
N = 10
say(f"   valued trials in this lane: {N} M7 points + 1 (c1) = {N+1}; window hits {hits}; chance of at least one by luck 1-(6/7)^{N+1} = {1-(6/7)**(N+1):.2f}")
say(f"\n{nfail[1]-nfail[0]} of {nfail[1]} pass"); code = 1 if nfail[0] else 0
say(f"exit {code}"); out.close(); sys.exit(code)
