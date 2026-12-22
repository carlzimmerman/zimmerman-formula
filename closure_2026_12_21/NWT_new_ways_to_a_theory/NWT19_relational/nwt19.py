"""NWT19: relational dynamics, steps 1 to 5 of CANDIDATES.md. Information only; footings never pooled; kappa = 1/2, 5.41, L* FITTED.
Run: python3 nwt19.py > nwt19.out ; NWT19_MUTATE=1 python3 nwt19.py > nwt19_MUTATE.out (must exit 1).
The planetary part follows the method of HBI1's audit_sun_reflex.py (start values, masses, sampling, budget); the tail is this lane's.
"""
import os, sys, math
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
import warnings; warnings.filterwarnings('ignore', category=RuntimeWarning)   # this machine's matmul raises empty warnings
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp, quad
MUT = os.environ.get("NWT19_MUTATE") == "1"
FT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; ok = True
def check(n, c, t=""):
    global ok; ok &= bool(c); print(f"  [{'PASS' if c else 'FAIL'}] {n} {t}")
c, KPC, YR = 299792458.0, 3.0856775814913673e19, 3.15576e7; H0 = 67.4e3/(1e3*KPC); OL = .6847
print(__doc__.split("\n")[0] + ("   *** MUTATED ***" if MUT else ""))

print("\nCONTROLS ON THE THEORIES")
rg = np.random.default_rng(1); m, v = rg.random(40), rg.normal(size=(40, 3)); M = m.sum()
pair = .25*np.einsum("i,j,ijk->", m, m, (v[:, None] - v[None])**2)/M; own = .5*(m[:, None]*v**2).sum() - .5*((m@v)**2).sum()/M
check("T1: pair sum = kinetic energy less that of the common motion", abs(pair/own - 1) < 1e-12)
# T2: Euler-Lagrange equation of L = |V+v|^2 f(a/a0)/2 on a circle, V along the axis, then in the plane (time average)
t, w, R, a0, Vz, Vx = sp.symbols("t w R a0 V_z V_x", positive=True); F = sp.Function("F")
er = sp.Matrix([sp.cos(w*t), sp.sin(w*t), 0]); vel = sp.diff(R*er, t) + sp.Matrix([Vx, 0, Vz]); X = sp.Symbol("X", positive=True); f0, f1 = sp.symbols("f0 f1")
EL = sp.diff(f0*vel, t) - sp.diff((vel.dot(vel)/2)*f1/a0*(-er), t, 2)               # a = R w^2 is constant on the circle, so f and f' are
rad = sp.integrate(sp.expand(sp.simplify(-EL.dot(er))), (t, 0, 2*sp.pi/w))*w/(2*sp.pi); x = R*w**2/a0; vv = R*w
check("T2: inward pull on a circle = a [f + (x f'/2)(1 + V^2/v^2)], any direction of V", sp.simplify(rad - R*w**2*(f0 + x*f1/2*(1 + (Vx**2 + Vz**2)/vv**2))) == 0)
fL = lambda X: 1 - 2/X + 2*sp.log(1 + X)/X**2; fE = lambda X: 1 + (2*(X + 1)*sp.exp(-X) - 2)/X**2
check("f for T3's weight gives x/(1+x); f for T5's gives 1-exp(-x)", sp.simplify(fL(X) + X*sp.diff(fL(X), X)/2 - X/(1 + X)) == 0 and sp.simplify(fE(X) + X*sp.diff(fE(X), X)/2 - 1 + sp.exp(-X)) == 0)

print("\nSTEP 1. THE SUN AND THE PLANETS")
AU, DAY, YD = 1.495978707e11, 86400., 365.25; SI = DAY**2/AU
NAME = ["Sun", "Venus", "Earth", "Mars", "Jupiter", "Saturn"]
GM = np.array([1.32712440018e20, 3.24858592e14, 4.0350323563e14, 4.2828375816e13, 1.267127641e17, 3.79405848418e16])*DAY**2/AU**3
ELM = [(.72333566, .00677672, 3.39467605, 181.9790995, 131.60246718, 76.67984255), (1.00000261, .01671123, -.00001531, 100.46457166, 102.93768193, 0.),
       (1.52371034, .0933941, 1.84969142, -4.55343205, -23.94362959, 49.55953891), (5.202887, .04838624, 1.30439695, 34.39644051, 14.72847983, 100.47390909),
       (9.53667594, .05386179, 2.48599187, 49.95424423, 92.59887831, 113.66242448)]
def start():
    r, v = np.zeros((6, 3)), np.zeros((6, 3))
    for k, (a, e, i, L, wb, O) in enumerate(ELM, 1):
        i, L, wb, O = map(math.radians, (i, L, wb, O)); Ma = (L - wb) % (2*math.pi); E = Ma
        for _ in range(50): E -= (E - e*math.sin(E) - Ma)/(1 - e*math.cos(E))
        n = math.sqrt((GM[0] + GM[k])/a**3); q = math.sqrt(1 - e*e); u = wb - O; rr = a*(1 - e*math.cos(E))
        p = np.array([a*(math.cos(E) - e), a*q*math.sin(E), 0]); s = np.array([-math.sin(E), q*math.cos(E), 0])*n*a*a/rr
        Rz = lambda t: np.array([[math.cos(t), -math.sin(t), 0], [math.sin(t), math.cos(t), 0], [0, 0, 1]]); Rx = np.array([[1, 0, 0], [0, math.cos(i), -math.sin(i)], [0, math.sin(i), math.cos(i)]])
        Q = Rz(O)@Rx@Rz(u); r[k], v[k] = Q@p, Q@s
    return r - (GM@r)/GM.sum(), v - (GM@v)/GM.sum()
def pulls(r):
    d = r[None] - r[:, None]; s2 = (d**2).sum(-1) + np.eye(6); s3 = s2**-1.5*(1 - np.eye(6)); return d, s2, s3, np.einsum("j,ij,ijk->ik", GM, s3, d)
def extraT3(gN, a0): return a0*gN/(gN/2 + math.sqrt(gN*gN/4 + a0*gN))      # g - g_N for g^2/(a0+g) = g_N, written without cancellation
def extraT5(gN, a0):                                                        # g - g_N for g (1 - exp(-g/a0)) = g_N
    g = gN + a0
    for _ in range(200): g = gN + g*math.exp(-g/a0)
    return g - gN
solver3 = extraT5 if MUT else extraT3
VS, BIG = .01, 1e3; REFT = (9.36e-11*SI)**2/2
TAILS = [("control", lambda g: REFT*1e6/g, (0,)), ("canonical, Sun alone", lambda g: BIG*solver3(g, FT["canonical"]*SI), (0,)), ("canonical, all six", lambda g: BIG*solver3(g, FT["canonical"]*SI), range(6))]
def linear(r0, v0, t):
    K = 42 + len(TAILS)
    def rhs(_, z):
        r = z[:18].reshape(6, 3); X = z[36:36 + 18*K].reshape(18, K); d, s2, s3, a = pulls(r)
        blk = np.einsum("j,ij,kl->ijkl", GM, s3, np.eye(3)) - 3*np.einsum("j,ij,ijk,ijl->ijkl", GM, s3/s2, d, d); J = blk.copy()
        for i in range(6): J[i, i] = -blk[i].sum(0)
        A = J.transpose(0, 2, 1, 3).reshape(18, 18)@X; A[:, 36:42] += np.einsum("j,ij,ijk->ikj", GM, s3, d).reshape(18, 6)
        for q, (_n, fn, who) in enumerate(TAILS):
            for b in who: g = math.sqrt(a[b]@a[b]); A[3*b:3*b+3, 42 + q] += fn(g)*a[b]/g
        return np.concatenate([z[18:36], a.ravel(), z[36 + 18*K:], A.ravel()])
    X0, V0 = np.zeros((18, K)), np.zeros((18, K)); X0[:, :18] = np.eye(18); V0[:, 18:36] = np.eye(18)*VS
    y = solve_ivp(rhs, (0, t[-1]), np.concatenate([r0.ravel(), v0.ravel(), X0.ravel(), V0.ravel()]), method="DOP853", rtol=1e-11, atol=1e-13, t_eval=t).y.T
    return y[:, :18].reshape(-1, 6, 3), y[:, 36:36 + 18*K].reshape(len(t), 18, K)
r0, v0 = start(); tM, tS = np.arange(5*YD, 35*YD, 10.), np.arange(4.5*YD, 17.7*YD, 30.); tt = np.unique(np.concatenate([tM, tS])); iM, iS = np.searchsorted(tt, tM), np.searchsorted(tt, tS)
R_, X_ = linear(r0, v0, tt)
def cols(b, idx): d = R_[idx, b] - R_[idx, 2]; u = d/np.linalg.norm(d, axis=1)[:, None]; return np.einsum("nk,nkp->np", u, X_[idx, 3*b:3*b+3] - X_[idx, 6:9])*AU
C = np.vstack([cols(3, iM), cols(5, iS)]); nM = len(tM); sig = np.concatenate([np.full(nM, 1.5), np.full(len(tS), 25.)])
def left(q, scale):
    M_ = C[:, :42]/sig[:, None]; s = np.linalg.norm(M_, axis=0); y = C[:, 42 + q]/scale/sig; e = (y - M_/s@np.linalg.lstsq(M_/s, y, rcond=1e-13)[0])*sig
    return math.sqrt(np.mean(e[:nM]**2)), abs(C[:nM, 42 + q]).max()/scale
ctl = left(0, 1e6)[0]; check("planted tail a0^2/(2g) on the Sun returns HBI1's 8.5 m (its fit C: all masses free)", abs(ctl/8.52 - 1) < .03, f"{ctl:.2f} m")
asun = np.array([np.linalg.norm(pulls(q)[3][0]) for q in R_[::20]])/SI; gMa, gSa = 1.327e20/(1.5237*AU)**2, 1.327e20/(9.5367*AU)**2
print(f"  the Sun's own pull over 35 years: {asun.min():.2e} to {asun.max():.2e} m/s^2")
sunC, _ = left(1, BIG); allC, _ = left(2, BIG); C[:, 44] -= C[:, 43]; plC, _ = left(2, BIG); G1 = {}   # third number: planets' own tails only
for ft, a0v in FT.items():
    eM, eS, eO = solver3(gMa, a0v), solver3(gSa, a0v), solver3(asun.min(), a0v); k = 1. if MUT else a0v/FT["canonical"]     # the pull is a0 to 5e-4, so it scales
    G1[ft] = eM <= 1.4e-15 and eS <= 7e-15 and sunC*k <= 1.5
    print(f"  T3 {ft}: extra pull Mars {eM:.2e} ({eM/1.4e-15:.1e} x line), Saturn {eS:.2e} ({eS/7e-15:.1e} x), Sun {eO:.2e}; Earth-Mars distance left after the fit, reflex alone {sunC*k:.3g} m ({sunC*k/1.5:.1e} x), planets' own tails alone {plC*k:.3g} m, all bodies {allC*k:.3g} m")
    xs, xe = asun.mean()/a0v, 5.93e-3/a0v; fp = lambda x: 2/x**2 + 2/(x**2*(1 + x)) - 4*math.log(1 + x)/x**3
    print(f"     T2 (Lagrangian, 370 km/s through the cosmic frame) Earth: extra inertia {xe*fp(xe)/2*(370/29.8)**2:.1e} of its pull = {xe*fp(xe)/2*(370/29.8)**2*5.93e-3:.1e} m/s^2; the Sun (13 m/s round the centre): {xs*fp(xs)/2*(370e3/13)**2:.1e} times its pull")
    print(f"     T5: extra pull on the Sun {extraT5(asun.min(), a0v):.1e} m/s^2 (exp(-{asun.min()/a0v:.0f})), on the planets less: passes")
print("  T1: Newton exactly in the frame with no common motion and no common spin: passes. T3R (a), (b), (c): one shared inertia, no difference: passes.")
def dphi(gam, mu, e):                                                        # T4: r'^2 (1 + 2 gam mu u)/2 + L^2 u^2/2 - G M u, p = 1, lengths in p
    u1, u2 = 1 - e, 1 + e; W = lambda u: math.sqrt(1 + 2*gam*mu*u)
    return 2*quad(lambda th: W((u1 + u2)/2 + (u2 - u1)/2*math.sin(th)), -math.pi/2, math.pi/2, epsabs=1e-13)[0] - 2*math.pi
print(f"  T4, turning points held fixed: advance per orbit / (2 pi mu) = {dphi(3, 1e-6, .2)/(2*math.pi*1e-6):.4f} at gamma = 3; general relativity 3: passes Mercury, with gamma chosen for it")
check("T4 perihelion with gamma = 3", abs(dphi(3, 1e-6, .2)/(6*math.pi*1e-6) - 1) < 1e-3)
print("  T3R (d), drift of the shared inertia as the Sun moves inward at 11.1 km/s at 8.178 kpc (pull taken as 1/R; pull 2.32e-10):"); GR = {}
for ft, a0v in FT.items():
    X0 = 2.32e-10/a0v; dl = 11.1e3/(8.178*KPC)*YR; g1 = dl/(1 + X0); f = lambda x: 1 - 2/x + 2*math.log(1 + x)/x**2; g2 = .5*dl*X0*(f(X0*1.0001) - f(X0*.9999))/(2e-4*X0)/f(X0)
    GR[ft] = min(g1, g2) <= 2e-13; print(f"    {ft}: balance of pulls |Gdot/G| = {g1:.2e} per yr ({g1/2e-13:.0f} x line); Lagrangian version (orbits shrink at fixed action) {g2:.2e} ({g2/2e-13:.0f} x)")

print("\nSTEP 2. THE NUMBER (T3 and T5 share it; information for T3)")
E = lambda z: math.sqrt((1 - OL)*(1 + z)**3 + OL); RH = c/H0; RP = RH*quad(lambda a: 1/math.sqrt((1 - OL)*a + 9.1e-5 + OL*a**4), 0, 1)[0]; G2 = {}
for ft, a0v in FT.items():
    print(f"  {ft}: a0 needs <r> = {c*c/a0v/KPC/1e6:.1f} Gpc")
    for n, Rm in (("Hubble radius", RH), ("particle horizon", RP)):
        print(f"    {n} {Rm/KPC/1e6:.2f} Gpc: a0 = {c*c/Rm/a0v:.2f} (all at the edge), {1.5*c*c/Rm/a0v:.2f} (weight 1/r, uniform), {4/3*c*c/Rm/a0v:.2f} (uniform) times the footing; s needed {c*c/Rm/a0v:.2f} to {1.5*c*c/Rm/a0v:.2f}")
    G2[ft] = c*c/RP/a0v < 1.164
sl = (math.log10(E(1.44)) - math.log10(E(.28)))/1.16; st = math.hypot(.220, .255)
print(f"  drift with s fitted, a0 ~ H(z): {math.log10(E(1)):+.3f} dex at z = 1, {math.log10(E(2)):+.3f} at z = 2; slope {sl:.2f} dex per z over A0ZB5's S1, whose error is {st:.2f}: {sl/st:.1f} sigma of signal, not excluded and not supported")
print("  T1 and T4 hold no scale of acceleration: double the mass and the pull doubles at any strength, where the law's weak pull grows by 1.41")

print("\nSTEP 3. SHAPE, T5 WITH s FITTED")
g = np.logspace(-2.5, 2, 400); worst = 0
for gn in g: worst = max(worst, abs(math.log10((gn + extraT5(gn, 1.))/(gn + extraT3(gn, 1.)))))
print(f"  T5E against the frozen law at the same a0: at most {worst:.3f} dex in the pull (not scored on SPARC here)")
V2 = (rg.normal(size=(200000, 3))*300)**2 @ np.ones(3); sc = {}
for v_ in (50, 100, 200, 300):
    d = -np.log10(1 + V2/(3*v_**2)); sc[v_] = d.std(); print(f"  T5L, weak pull, galaxy turning at {v_} km/s, own motion 300 km/s per axis: a0 shifts by {np.median(d):+.2f} dex (median), scatter {d.std():.2f} dex (line 0.22)")
G3L = max(sc[50], sc[100]) <= .22 and abs(np.median(-np.log10(1 + V2/7500)) - np.median(-np.log10(1 + V2/270000))) <= .22
print("  for V well above v this is v^2 ~ M_b, not v^4 ~ M_b")

print("\nSTEP 4 (information). T4, anisotropy of inertia toward the Galactic centre: 2 gamma v^2/c^2 = %.1e against 1e-20" % (6*(233e3/c)**2))
print("STEP 5. T5E: weights carry no direction; the metric is that of ordinary matter, so lensing over dynamical mass is short by 6.44 in clusters against 1.0 to 1.3 (ARA4 L1, read, not recomputed)")

print("\nWORDS"); W = {}
for ft in FT:
    W[ft] = {"T1": "FAILS AT step 2 (no a0)", "T2, T3": ("SURVIVES step 1" if G1[ft] else "FAILS AT step 1 (the Sun and the planets)"), "T3R": ("SURVIVES step 1" if GR[ft] else "FAILS AT step 1d (drift of G)"),
             "T4": "FAILS AT step 2 (no a0)", "T5, s = 1": ("SURVIVES step 2" if G2[ft] else "FAILS AT step 2 (a0 too large)"), "T5L, s fitted": ("SURVIVES step 3" if G3L else "FAILS AT step 3 (v^4 ~ M_b)"), "T5E, s fitted": "FAILS AT step 5 (light)"}
    for n, x_ in W[ft].items(): print(f"  {ft:9s} {n:14s} {x_}")
frozen = all(W[ft]["T2, T3"].startswith("FAILS") for ft in FT); print(f"\n  controls {'all pass' if ok else 'FAIL'}; T3's word {'as expected' if frozen else 'CHANGED'}")
sys.exit(0 if ok and frozen else 1)
