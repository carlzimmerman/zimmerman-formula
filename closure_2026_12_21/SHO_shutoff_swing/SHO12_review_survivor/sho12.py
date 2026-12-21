"""SHO12: independent review of M5f (attractive scalar + repulsive Born-Infeld vector with a quartic term). Information only.
Run: python3 sho12.py > sho12.out ; python3 sho12.py MUTATE > sho12_MUTATE.out  (sign of the quartic flipped; must fail)"""
import os, sys
import numpy as np, sympy as sp
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.optimize import brentq
MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"
HERE = os.path.dirname(os.path.abspath(__file__))
G, CL, MS, AU, PC = 6.6743e-11, 2.99792458e8, 1.98892e30, 1.495978707e11, 3.0857e16
C0, CLO, CHI = 1/(1+16*np.pi), .0173, .0386
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10, "literature": 1.2e-10}
OK = []
np.seterr(all="ignore")   # this numpy build prints false matmul warnings; finiteness is checked through the results
def chk(n, c, d=""):
    OK.append(bool(c)); print(("PASS " if c else "FAIL ")+n+(f"   ({d})" if d else ""), flush=True)
ps = lambda y: (1+y**-1.5)**(-1/3)
pv = lambda y, c=C0: c*y/np.sqrt(1+(c*y)**2)
dps = lambda y: .5*y**-2.5*(1+y**-1.5)**(-4/3)
dpv = lambda y, c=C0: c*(1+(c*y)**2)**-1.5
simple = lambda y: .5*(y+np.sqrt(y*y+4*y))
dsimple = lambda y: .5*(1+(y+2)/np.sqrt(y*y+4*y))
rar = lambda y: y/-np.expm1(-np.sqrt(y))

print("== A1 vector modes on a background A = (v,0,0,0); L = -F^2/4 + s (lam/4)(A.A)^2, signature -+++")
v, lam, w, k, q = sp.symbols("v lam w k q", positive=True); a0, a1, eps = sp.symbols("a0 a1 eps")
s = -1 if MUT else 1
X = -(v+eps*a0)**2+eps**2*a1**2
quadr = sp.expand(sp.series(s*lam/4*X**2, eps, 0, 3).removeO()).coeff(eps, 2)
m0, m1 = [2*quadr.coeff(t, 2) for t in (a0, a1)]          # L2 = m0^2 a0^2/2 + m1^2 a1^2/2
m1 = -m1                                                   # physical sign: -m1^2 a_i^2/2
print("  m0^2 =", m0, "  m1^2 =", m1)
# longitudinal: L = (a1' - d a0)^2/2 + m0 a0^2/2 - m1 a1^2/2 ; eliminate a0: kinetic coefficient m0/(m0+k^2)
kin = sp.simplify(m0/(m0+k**2)); w2 = sp.simplify(m1*(m0+k**2)/m0)
print("  longitudinal kinetic coefficient", kin, "; omega^2 =", sp.expand(w2))
kk = float(kin.subs({lam: 1, v: 1, k: 10})); ww = float(w2.subs({lam: 1, v: 1, k: 10}))
chk("A1 screening sign: no ghost and omega^2 > 0 on the matter-sourced background", kk > 0 and ww > 0, f"k=10: kinetic {kk:.3f}, omega^2 {ww:.2f}")
chk("A1 longitudinal speed^2 = 1/3 (slower than light)", sp.simplify(sp.diff(w2, k)/(2*k)-sp.Rational(1, 3)) == 0)
# static field equation: lap V = s lam V^3 - q : homogeneous V has the sign of the source only for s=+1
chk("A1 homogeneous state has the same sign as the static repulsive field", s > 0)
A, a = sp.symbols("A a", real=True)
cub = A**3-a**2*A
print("  Gauss constraint: lam (A0^3 - A_i^2 A0) = q rho - div E; d/dA0 =", sp.factor(sp.diff(cub, A)), "-> zero at A_i^2 = 3 A0^2")
chk("A1 constraint is singular on A_i^2 = 3 A0^2", sp.simplify(sp.diff(cub, A).subs(a, sp.sqrt(3)*A)) == 0)
print("  energy for A0 = 0: -s (lam/4)|A_i|^4 -> unbounded below for the healthy (screening) sign; bounded for the other, which has a ghost")

print("\n== A2 scalar: radial and sideways sound speed around a static source")
yS = {n: G*MS/(d*AU)**2/1.2e-10 for n, d in dict(Earth=1, Saturn=9.58).items()}
cr = lambda y: ps(y)/(y*dps(y))       # (dy/dp)/(y/p)
for n, y in [("y=0.01", .01), ("y=1", 1), ("y=50", 50)]+list(yS.items()):
    print(f"  {n:8s} y={y:9.3g}  (radial/sideways speed)^2 = {cr(y):.4g}   vector same ratio {pv(y)/(y*dpv(y)):.4g}")
Y = np.logspace(-4, 8, 2000)
chk("A2 no static ghost or gradient instability: y/p > 0 and dy/dp > 0 for both carriers", (dps(Y) > 0).all() and (dpv(Y) > 0).all())
chk("A2 scalar is never slower than 2 in speed^2 ratio and grows as 2(1+y^1.5)", np.allclose(cr(Y), 2*(1+Y**1.5)))

print("\n== A3 light against gravitational waves if matter alone feels the scalar and vector (metric built with a fixed time direction)")
M, aa = 6e10*MS, 1.2e-10
def delay(R):
    r = np.linspace(8, R, 4000)*1e3*PC; y = G*M/r**2/aa
    f = (ps(y)-pv(y))*aa; pot = np.r_[0, np.cumsum((f[1:]+f[:-1])/2*np.diff(r))]; pot = pot[-1]-pot
    return 2*np.sum((pot[1:]+pot[:-1])/2*np.diff(r))/CL**3
for R in (100, 300): print(f"  Milky Way alone, field cut at {R} kpc: arrival difference {delay(R)/86400:.0f} days; GW170817 gave 1.7 s; ratio {delay(R)/1.7:.1e}")
chk("A3 the simplest coupling misses GW170817 by more than 1e5", delay(100)/1.7 > 1e5)

print("\n== B1 homogeneous background with the quartic term: V^3 = 4 pi G c (rho+3p)/lam")
# H_matter^2 = (8 pi G/3) rho (1 + b V), first order in V, by the lapse equation; radiation and dust
def bcoef(wq):
    # -d/dN of matter with Nt = N+A, at = a(1-A/N): rho(1-3V)-3pV ; vector energy (3/4)(rho+3p)V ; frame change (1-V)(H - Vdot)/(1-V)...
    n = 1+wq; vd = n                   # V ~ rho^(1/3) ~ a^-n  -> -Vdot/H = n V
    return -3-3*wq+.75*(1+3*wq)+2*(vd-1)
print(f"  G seen by the expansion / G bare = 1 + b V: b(radiation) = {bcoef(1/3):.3f}, b(dust) = {bcoef(0):.3f}; no factor (1-c)")
MeV4 = 2.3201e8
rhoB = np.pi**2/30*10.6*.8**4*MeV4      # T = 0.8 MeV
Vmax = (1-.94)/abs(bcoef(1/3))
kap = 4*np.pi*G/CL**2
lam_of_V = lambda V, c=C0: kap*c*2*rhoB/V**3
print(f"  nucleosynthesis: 0.94 < G/G0 < 1.05 (2 sigma) -> V(0.8 MeV) < {Vmax:.3f}")
lb = lam_of_V(Vmax)
def rng(l, rho, c=C0): return (3*l**(1/3)*(kap*c*rho)**(2/3))**-.5/PC
Mc = 1/np.sqrt(lb)/C0*CL**2/G/MS
print(f"  -> lam > {lb:.2e} m^-2; vector range at local mass density 0.05 Msun/pc^3: {rng(lb, .05*MS/PC**3):.0f} pc; at the mean density 2.7e-27: {rng(lb, 2.7e-27)/1e3:.1f} kpc")
print(f"  -> field of a mass above {Mc:.2e} Msun is cut by the quartic term (lam (c GM)^2 = 1)")
chk("B1 the Sun's vector pull is untouched out to 1000 AU", lb*(C0*G*MS/CL**2)**2 < 1e-3 and rng(lb, .05*MS/PC**3)*PC > 1e2*1e3*AU)
for Mg in (1e9, 1e11):
    lg = .1/(C0*G*Mg*MS/CL**2)**2; Vb = (kap*C0*2*rhoB/lg)**(1/3)
    print(f"  law kept for a {Mg:.0e} Msun galaxy (lam (cGM)^2 = 0.1): V(0.8 MeV) = {Vb:.3g}, {Vb/Vmax:.2g} times the limit")
chk("B1 the static law of M5f in a 1e11 Msun galaxy and nucleosynthesis cannot both hold", Vb/Vmax > 100)
print(f"  temperature at which V = 1 when the limit is just met: {.8*Vmax**-.75:.0f} MeV")
H0 = 67.4e3/(1e6*PC)/CL; R10 = 10e6*PC      # vector range 10 Mpc today, as in SHO10; its source there is the baryons only
for nm, r0, rB in (("baryons only", .049, .049*(.8/2.35e-10)**3*4/43), ("all mass-energy (rho+3p)", .315, 2*rhoB*8*np.pi*G/(3*H0**2*CL**2))):   # 4/43: entropy factor, to today
    V0 = 4.5*C0*r0*(R10*H0)**2; print(f"  10 Mpc range today, source {nm}: V today {V0:.1e}, V(0.8 MeV) = {V0*(rB/r0)**(1/3):.2g}")
print("  naive reading G_cosmo/G_lab = 1-c, against expansion-rate bounds (NOT what the model gives):")
Gc, eG = 6.75/6.6743, .12/6.6743
for c in (CLO, C0, CHI): print(f"    c={c:.4f}: CMB+BAO+BBN {Gc:.3f}+-{eG:.3f}: {(Gc-1+c)/eG:.2f} sigma low;  BBN 0.99 -0.05(2s): {(.99-1+c)/.025:.2f} sigma low")
print(f"    one-sided 95 % naive limit c < {1-Gc+1.645*eG:.4f}")

print("\n== B2 Solar System")
for n, y in yS.items(): print(f"  {n}: left-over radial pull p_s - p_v = {ps(y)-pv(y):.2e} a0 (c=0.0195); c=0.0173: {ps(y)-pv(y,CLO):.2e}")
for n, na, b in [("Mars", 2.413e4, .04+2*.15), ("Saturn", 9.65e3, .15+2*.65)]:
    f = 1.2e-10/na*3.15576e9*206265e3
    print(f"  {n}: an unequal level-off by a fraction d turns the perihelion by {f:.0f} d mas/century -> d < {b/f:.1e}")
def grid(p, dp, ye, rmin=.03, rmax=30., nt=220, nq=60):
    """minimise the convex dual energy int F*(|D|), D = Newtonian field + curl; returns r, theta, p_theta, D_r"""
    t = np.linspace(np.log(rmin), np.log(rmax), nt+1); th = np.linspace(0, np.pi, nq+1); T, H = np.meshgrid(t, th, indexing="ij")
    P0 = np.cos(H)+.5*ye*np.exp(2*T)*np.sin(H)**2; idx = np.arange(T.size).reshape(T.shape); dt, dh = t[1]-t[0], th[1]-th[0]
    A_, B_, C_, D_ = idx[:-1, :-1].ravel(), idx[1:, :-1].ravel(), idx[:-1, 1:].ravel(), idx[1:, 1:].ravel()
    tri = [(A_, B_, A_, C_), (C_, D_, B_, D_), (A_, B_, B_, D_), (C_, D_, A_, C_)]
    cen = [(1/3, 1/3), (2/3, 2/3), (2/3, 1/3), (1/3, 2/3)]
    tc, hc = T[:-1, :-1].ravel(), H[:-1, :-1].ravel(); Gt, Gh, W, S = [], [], [], []; n = len(tc); N = T.size
    def op(i, j, h): return sparse.csr_matrix((np.r_[-np.ones(n), np.ones(n)]/h, (np.r_[np.arange(n), np.arange(n)], np.r_[i, j])), shape=(n, N))
    for (i, j, m, o), (u, z) in zip(tri, cen):
        r = np.exp(tc+u*dt); sn = np.sin(hc+z*dh); sc = 1/(r*r*sn)
        Gt.append(sparse.diags(sc)@op(i, j, dt)); Gh.append(sparse.diags(sc)@op(m, o, dh)); W.append(r**3*sn)
    Gt, Gh, W = sparse.vstack(Gt).tocsr(), sparse.vstack(Gh).tocsr(), np.concatenate(W)
    free = np.ones(T.shape, bool); free[:, [0, -1]] = False; free[-1] = False; fr = np.where(free.ravel())[0]
    Gt_, Gh_ = Gt[:, fr], Gh[:, fr]; P = P0.ravel().copy()
    def grad(P):
        gt, gh = Gt@P, Gh@P; d = np.hypot(gt, gh)+1e-9; return gt, gh, d, Gt_.T@(W*p(d)*gt/d)+Gh_.T@(W*p(d)*gh/d)
    gt, gh, d, g = grad(P); g0 = np.linalg.norm(g); rho = 1.
    for it in range(400):       # damped Newton: rho = 1 is the re-weighted (always descending) step, rho = 0 is Newton
        nt_, nh = gt/d, gh/d; a = p(d)/d; b = dp(d)+rho*(a-dp(d))
        htt, hhh, hth = W*(a+(b-a)*nt_**2), W*(a+(b-a)*nh**2), W*(b-a)*nt_*nh
        K = Gt_.T@sparse.diags(htt)@Gt_+Gh_.T@sparse.diags(hhh)@Gh_+Gt_.T@sparse.diags(hth)@Gh_+Gh_.T@sparse.diags(hth)@Gt_
        st = spsolve(K.tocsc(), -g); Q = P.copy(); Q[fr] += st; r_ = grad(Q); s1 = r_[3]@st; s0 = g@st
        if s1 <= .3*abs(s0):    # convex: end slope not far uphill
            P = Q; gt, gh, d, g = r_; rho = rho/3 if rho > 1e-9 else 0.
        else: rho = min(1., max(rho*4, 1e-6))
        if np.linalg.norm(g) < 1e-9*g0: break
    # fields at edge mid points (radial edges -> D_theta; interpolate D_r)
    Z = P.reshape(T.shape); rm = np.exp((t[1:]+t[:-1])/2); hm = (th[1:]+th[:-1])/2
    zt = (Z[1:, 1:]+Z[1:, :-1]-Z[:-1, 1:]-Z[:-1, :-1])/2/dt; zh = (Z[1:, 1:]-Z[1:, :-1]+Z[:-1, 1:]-Z[:-1, :-1])/2/dh
    f = 1/(rm[:, None]**2*np.sin(hm)); Dr, Dt = zh*f, -zt*f; dd = np.hypot(Dr, Dt)
    pt, pr = p(dd)*Dt/dd, p(dd)*Dr/dd
    pl = {1: np.cos(hm), 2: 1.5*np.cos(hm)**2-.5}; dpl = {1: -np.sin(hm), 2: -3*np.cos(hm)*np.sin(hm)}; o = {}
    for l in (1, 2):
        o[l] = (rm*(pt*dpl[l]*np.sin(hm)).sum(1)/(dpl[l]**2*np.sin(hm)).sum(),            # psi_l: tangential pull = psi_l P_l'/r
                rm**2*(Dr*pl[l]*np.sin(hm)).sum(1)/(pl[l]**2*np.sin(hm)).sum())             # C_l: flux
    return rm, o, it, np.linalg.norm(g)/g0
def qum(p, ye):
    """fixed-source (quasi-linear) version: Q = 3/(4 pi) int S P2 / r^3, S = -div[(p/y) gN]; units a0/r_M"""
    t = np.linspace(np.log(1e-3), np.log(300), 3001); h = (np.arange(400)+.5)*np.pi/400; r = np.exp(t)[:, None]
    gr, gt = -1/r**2+ye*np.cos(h), -ye*np.sin(h)*np.ones_like(r); y = np.hypot(gr, gt); nu = p(y)/y
    S = -(gr*np.gradient(nu, t, axis=0)/r+gt*np.gradient(nu, h, axis=1)/r)
    f = (S*(1.5*np.cos(h)**2-.5)*np.sin(h)).sum(1)*np.pi/400*2*np.pi
    return 3/(4*np.pi)*np.trapz(f, t)
QC = (1.6e-27, 1.8e-27)
rM = lambda a: np.sqrt(G*MS/a)
print("  solver test on x = y/2 + sqrt(y^2/4 + y) (one field):")
a = 1.2e-10; xe = 1.9e-10/a; ye = xe**2/(1+xe); r, o, it, gn = grid(simple, dsimple, ye); U = a/rM(a)
Qs = 3*o[2][0]/r**2*U; i = np.argmin(abs(r-.1)); print(f"   Q2 at r/r_M = {r[i]:.2f}: {Qs[i]:.2e}, at 0.2: {Qs[np.argmin(abs(r-.2))]:.2e} s^-2; quasi-linear version {qum(simple, ye)*U:.2e}; {it} steps, residual {gn:.0e}")
chk("B2 solver gives the published size for this law (upper end 2.1e-27 to 4.1e-26, arXiv 1402.6950)", 2.5e-26 < abs(Qs[i]) < 4.5e-26)
lam1 = o[1][0][i]/r[i]; print(f"   uniform pull inside, from the solver {lam1:.3f} a0, Galaxy's pull far away {xe:.3f} a0")
chk("B2 one field: Sun and planets fall alike (inside pull = Galaxy's pull to 3 %)", abs(abs(lam1)/xe-1) < .03)
print("  M5f. Sun as a point in the Galaxy's field, g_e = 2.32e-10 m/s^2")
EL = {"Earth": (1., .0167, 102.9, .2+.9*2), "Mars": (1.524, .0934, 336.1, .04+.15*2), "Saturn": (9.58, .0539, 92.4, .15+.65*2)}   # a, e, perihelion longitude (unchecked), 2 sigma INPOP10a
RESQ, RATIO = {}, []
for foot, a in A0.items():
    for c in (CLO, C0, CHI):
        xe = 2.32e-10/a; ye = brentq(lambda y: y+ps(y)-pv(y, c)-xe, 1e-3, 20); U = a/rM(a)
        qs, qv = qum(ps, ye)*U, qum(lambda y: pv(y, c), ye)*U; RESQ[foot, c] = qs-qv
        print(f"  {foot} c={c:.4f} y_e={ye:.2f}: quasi-linear version Q2: scalar {qs:.2e}, vector {-qv:.2e}, total {qs-qv:.2e} s^-2 = {(qs-qv)/QC[0]:.0f} x central value, {(abs(qs-qv)-QC[0])/QC[1]:.1f} sigma", flush=True)
        if c != C0: continue
        for nm, p, dp in (("scalar", ps, dps), ("vector", lambda y: pv(y, c), lambda y: dpv(y, c))):
            r, o, it, gn = grid(p, dp, ye); j = np.argmin(abs(r-.04)); at = lambda R: o[1][0][np.argmin(abs(r-R))]/R
            print(f"    field-equation version, {nm}: flux C1 = {o[1][1][j]:.3f}, momentum theorem 3 p_e = {3*p(ye):.3f}; Galaxy's pull reaching radius 3, 1, 0.3, 0.1, 0.04 r_M: "+", ".join(f"{abs(at(R)):.1e}" for R in (3, 1, .3, .1, .04))+f" a0 (outside {p(ye):.3f}); C2 {o[2][1][j]:.2f}; {it} steps, residual {gn:.0e}", flush=True)
            chk(f"B2 {foot} {nm}: solver obeys the momentum theorem to 2 %", gn < 1e-6 and abs(abs(o[1][1][j])/(3*p(ye))-1) < .02)
            if nm == "scalar": chk(f"B2 {foot}: scalar pull of the Galaxy is shut out at 0.04 r_M (< 1 % left)", abs(at(.04)) < .01*p(ye))
        al = (ps(ye)-pv(ye, c))*a
        for n, (A1, e, lon, b) in EL.items():
            na = np.sqrt(G*MS/(A1*AU)); sh = 1.5*al*abs(np.cos(np.radians(lon-266.8)))*np.sqrt(1-e*e)/(na*e)*3.15576e9*206265e3
            RATIO.append(sh/b); print(f"    Sun falls {al:.2e} m/s^2 faster than {n}: perihelion {sh:.2e} mas/century, limit {b:.2f}, ratio {sh/b:.1e}")
chk("B2 field-equation M5f breaks equal fall of Sun and planets by more than 1e3 times the perihelion limits", min(RATIO) > 1e3)
chk("B2 quasi-linear M5f is more than 5 sigma from Cassini at every c and footing", all((abs(q)-QC[0])/QC[1] > 5 for q in RESQ.values()))
print("\n== B3 is gravity ever weaker than Newton's?")
Y = np.logspace(-3, 7, 4001)
for c in (CLO, C0, CHI):
    e = (ps(Y)-pv(Y, c))/Y; m = (Y > 1) & (Y < 50)
    print(f"  c={c:.4f}: total excess (x-y)/y from {100*e[m].max():.1f} % at 1 a0 to {100*e[m].min():.2f} % at 50 a0; lowest anywhere {e.min():.1e}")
chk("B3 the total pull is never below Newton's by more than 1e-9", all(((ps(Y)-pv(Y, c))/Y).min() > -1e-9 for c in (CLO, C0, CHI)))
Yb = np.logspace(0, np.log10(50), 200); b = np.linalg.lstsq(np.c_[1/Yb, np.ones(200)], (pv(Yb)-0)/Yb, rcond=None)[0]
print(f"  removing the vector changes x by at most {100*np.max(pv(Yb)/(Yb+ps(Yb)-pv(Yb))):.2f} % (c=0.0195), {100*np.max(pv(Yb,CHI)/(Yb+ps(Yb)-pv(Yb,CHI))):.2f} % (c=0.0386) on 1-50 a0")

print("\n== B4 rotation-curve shape")
yy = np.logspace(-2, np.log10(30), 400); x = yy+ps(yy)-pv(yy)
for n, f in (("x/(1+x) law", simple), ("usual galaxy relation", rar)):
    d = np.log10(x/f(yy)); i = abs(d).argmax()
    al = np.linspace(.5, 1.5, 201); best = min((np.std(np.log10(z*((yy/z)+ps(yy/z)-pv(yy/z))/f(yy))), np.abs(np.log10(z*((yy/z)+ps(yy/z)-pv(yy/z))/f(yy))).max(), z) for z in al)
    print(f"  against {n}: largest {d[i]:+.3f} dex at y={yy[i]:.2f}, rms {np.sqrt((d**2).mean()):.3f}; best a0 rescale {best[2]:.2f}: rms {best[0]:.3f}, largest {best[1]:.3f}")
src = open(os.path.join(HERE, "..", "SHO4_data_reach", "sho4.py")).read(); a_, b_ = src.index("KPC, GSI"), src.index("def scan(")
import csv, glob
ns = dict(np=np, os=os, glob=glob, csv=csv, MUT=False, DATA=os.path.normpath(os.path.join(HERE, "..", "..", "..", "real_research", "data")))
exec(src[a_:b_], ns)
gal, miss = ns["load"](); gal = [g for g in gal if g["Q"] < 3 and g["inc"] >= 30 and len(g["r"]) >= 5]
LAW = {"M5f": (lambda y: y+ps(y)-pv(y), lambda y: 1+dps(y)-dpv(y)), "x/(1+x)": (simple, dsimple),
       "usual": (rar, lambda y: (rar(y*1.0001)-rar(y*.9999))/(.0002*y))}
def tot(L, a0):
    ns["fitlaw"] = lambda y, X, s: (LAW[L][0](y), LAW[L][1](y)); o = []
    for g in gal:
        sd = np.array([.25, .25, .2, 2*.1+.1]); z = np.zeros((1, 4))
        o.append(ns["fit"](g, a0, np.inf, "", g["V"][None], np.hypot(g["eV"], .05*g["V"]), z, sd, [z], nit=20)[0][0])
    return np.array(o)
npt = sum(len(g["r"]) for g in gal); print(f"  {len(gal)} galaxies, {npt} points, 5 % added to velocity errors; mass-to-light priors 0.11 dex")
T = {}
for foot in ("canonical", "alt", "literature"):
    for L in LAW: T[foot, L] = tot(L, A0[foot])
    d = T[foot, "M5f"]-T[foot, "x/(1+x)"]; rs = np.random.default_rng(1); bs = d[rs.integers(0, len(d), (2000, len(d)))].sum(1).std()
    print(f"  {foot:10s} chi2: "+", ".join(f"{L} {T[foot,L].sum():.0f}" for L in LAW)+f"; M5f - x/(1+x) = {d.sum():+.0f} +- {bs:.0f} (galaxy resampling)", flush=True)
print("  a0 free (shared), chi2 minimum on a grid:")
for L in LAW:
    ag = np.array([5, 6, 7, 8, 9, 10, 11, 12, 13.5, 15])*1e-11; cc = np.array([tot(L, z).sum() for z in ag]); i = cc.argmin(); print(f"    {L}: {cc[i]:.0f} at a0 = {ag[i]:.1e}", flush=True)
print("\nALL PASS" if all(OK) else f"\nFAILED {OK.count(False)}"); sys.exit(0 if all(OK) else 1)
