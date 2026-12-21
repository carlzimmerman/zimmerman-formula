"""SHO35: media that lose pull. Units a0 = 1 unless stated. kappa = 1/2 is FITTED.
python3 sho35.py ; python3 sho35.py MUTATE (loss goes as the cube, and carriers of M7 die at a rate p^2: must fail)"""
import os, sys
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import minimize
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "SHO7_shape_test"))
sys.dont_write_bytecode = True
import sho7_core as c7
MUT = "MUTATE" in sys.argv; bad = 0
def chk(n, ok, info=""):
    global bad; bad += (not ok); print("PASS" if ok else "FAIL", n, info)
simple = lambda x: x/(1+x)
XS = np.array([.01, .1, 1., 10., 100.])
E = 3 if MUT else 2                                   # power of the loss

print("== 1. the media")
def ode(f, z0, T): return solve_ivp(f, (0, T), np.atleast_1d(z0), method="LSODA", rtol=1e-10, atol=1e-13).y[:, -1]
chk("M1/M4/M8 pair loss for one unit of time gives x/(1+x)", np.allclose([ode(lambda t, n: -n**E, x, 1)[0] for x in XS], simple(XS), rtol=1e-6))
r = ode(lambda t, n: [-n[0]*n[1]]*2, [3., 1.], 50); chk("M2 opposite flux lines cancel, net flux 3 - 1 = 2 is unchanged", abs(r[0]-r[1]-2) < 1e-8, f"left {r[0]:.4f} and {r[1]:.1e}")
def m7(y, x_dep=not MUT): return ode(lambda t, p: y - p*((y+p) if x_dep else p), 0., 4000/np.sqrt(y))[0]
ys = XS**2/(1+XS)
chk("M7 made by y, destroyed by x: settles at x/(1+x)", np.allclose([m7(y) for y in ys], simple(XS), rtol=1e-5))
x, s, t = sp.symbols("x s t", positive=True); D = sp.symbols("D", positive=True)
chk("M3 dilation in D dimensions: F = x^D is the scale-free loss energy, loss x^(D-1), quadratic at D = 3", sp.simplify(sp.diff(x**D, x).subs(D, 3 if not MUT else 4)/x**2).free_symbols == set())
def layers(q, x, n):
    z = x/n
    for _ in range(n): z = q(z)
    return n*z
for nm, q in {"x - x^2": lambda z: z-z**E, "x - x^2 + 4x^3": lambda z: z-z**E+4*z**3, "(sqrt(1+4x)-1)/2 (implicit step)": lambda z: (np.sqrt(1+4*z)-1)/2 if not MUT else z-z**3}.items():
    chk("M3b many layers of "+nm, np.allclose(layers(q, np.array([.1, 1., 10.]), 20000), simple(np.array([.1, 1., 10.])), rtol=5e-3))
chk("M10 U = x - ln(1+x) has slope x/(1+x); the log alone has slope 1/(1+x)", sp.simplify(sp.diff(x-sp.log(1+x), x)-x/(1+x)) == 0)

print("\n== 2. depth: what sets a0")
yr = 3.15576e7; C, G = c7.C, c7.G; a0 = 1.03e-10
def trial(n, T, w):
    a = C/T; print(f"TRIAL {n} {w}: a0 = c/T = {a:.3e} m/s^2, kappa canonical {a/c7.UNIT['canonical']:.3f} alt {a/c7.UNIT['alt']:.3f}"); return a
k1 = trial("T1", 13.8e9*yr, "T = age 13.8 Gyr"); rho = c7.RHOC*c7.OL
k2 = C*np.sqrt(4*np.pi*G*rho); print(f"TRIAL T2 T = 1/sqrt(4 pi G rho): kappa canonical {np.sqrt(4*np.pi):.3f} alt {np.sqrt(4*np.pi*c7.OL):.3f}   [rho of the dark energy; alt unit uses the critical density]")
print("TRIAL T3 A = r/d: free")
chk("no fixed trial in the window 0.47 to 0.71", all(not .47 <= v <= .71 for v in (k1/c7.UNIT["canonical"], k1/c7.UNIT["alt"], np.sqrt(4*np.pi), np.sqrt(4*np.pi*c7.OL))))
print(f"T1 against the a0 of the rotation curves ({a0:.2e}, SHO7): {k1/a0:.1f} times too large")
Om, OL = 1-c7.OL, c7.OL; age = lambda z: 2/(3*np.sqrt(OL))*np.arcsinh(np.sqrt(OL/Om)*(1+z)**-1.5)
rat = age(0)/age(1.); print(f"M4a age(0)/age(1) = {rat:.3f}: a0 larger by {np.log10(rat):.3f} dex at z = 1; flat speed at fixed mass up by {100*(rat**.25-1):.1f} per cent")
Tset = C/a0/yr/1e9; print(f"M7b c/a0 = {Tset:.0f} Gyr; with rates made of c only, settling time at x = 0.1: {Tset/.1:.0f} Gyr")
T = 13.8/Tset
for xx in (1., .1, .03):
    y = xx**2/(1+xx); p = ode(lambda t, p: y-p*(y+p), 0., T)[0]
    print(f"    after 13.8 Gyr from p = 0, settled x = {xx}: p/p_settled = {p/simple(xx):.3f}")
chk("M7b not settled at x = 0.1 (below half)", p/simple(xx) < .5)
y = .03**2/1.03; f = lambda d: ode(lambda t, p: d*(y-p*(y+p)), 0., 1/Tset)[0]/simple(.03)
lo, hi = 1., 1e6
for _ in range(50):
    m = np.sqrt(lo*hi); lo, hi = (m, hi) if f(m) < .95 else (lo, m)
print(f"    to be within 5 per cent at x = 0.03 after 1 Gyr the rate must be at least {hi:.0f}/c")

print("\n== 3. laws next to the adopted one")
GX, GW = np.polynomial.legendre.leggauss(600)
def gam(k):
    u = 0.5*(GX+1)*(np.log(60.)+30/max(k, 1)) - 30/max(k, 1); tau = np.exp(u); lw = k*np.log(k)-sp.N(sp.loggamma(k)).__float__()+k*u-k*tau
    w = np.exp(lw)*GW; return tau, w/w.sum()
def lossy(name, X):                                      # y = x - p, computed without cancellation
    kind, k = name
    if k == np.inf: return X**2/(1+X)
    if kind == "spread": ta, w = gam(k); return X**2*np.array([np.sum(w*ta/(1+ta*z)) for z in X])
    P = X.copy(); y = 0*X
    for _ in range(int(k)): P = 2*P/(1+np.sqrt(1+4*P/k)); y += P*P/k
    return y
FAM = [("spread", 1), ("spread", 2), ("spread", 4), ("steps", 1), ("steps", 2), ("steps", 4), ("steps", 16), ("adopted", np.inf)]
ta, w = gam(1); chk("depth distribution: total 1, mean 1, mean square 2 (k = 1)", np.allclose([(w*ta).sum(), (w*ta**2).sum()], [1, 2], rtol=1e-4))
chk("N = 1 is p + p^2 = x", np.allclose((lambda p: p+p*p)(XS-lossy(("steps", 1), XS)), XS))
_X = np.exp(np.linspace(-9, 17, 6001)); TAB = {}
for i, nm in enumerate(FAM): TAB[float(i)] = (np.log(lossy(nm, _X)), np.log(_X))
c7.LAW["LM"] = lambda z, i: np.exp(np.interp(np.log(z), *TAB[float(i)]))/z
print("   law            extra pull at g_N = 0.1, 1, 10, 100 a0     x^3 coefficient (adopted 1)")
for i, nm in enumerate(FAM):
    P = [z*(c7.LAW["LM"](np.array([z]), i)[0]-1) for z in (.1, 1, 10, 100)]; k = nm[1]
    c3 = {"spread": 1+1/k, "steps": 1+1/k, "adopted": 1}[nm[0]]
    print(f"   {nm[0]:8s} {k!s:5s} ", " ".join(f"{q:8.3f}" for q in P), f"     {c3:.4f}")
    if i < 7: chk("   pull above the adopted law", P[2] > simple(10.916) and P[1] > .618)
X0 = np.array([1e-3]); chk("x^3 coefficient 1 + 1/k (spread) and 1 + 1/N (steps)", all(abs((X0[0]**2-lossy(n, X0)[0])/X0[0]**3-(1+1/n[1])) < .02 for n in FAM[:7]))

if not MUT:
    print("\n== 4. SPARC (SHO7 likelihood), a0 and error floor refitted for each law")
    gal, info = c7.load(); print("galaxies", info["n_gal"], "points", info["n_pts"])
    res = {}
    for Yc in (.4, .5, .6):
        base = None
        for i in [7]+list(range(7)):
            P = c7.Pack(gal, Yc); tab = c7.table("LM", float(i))
            fn = lambda v: P.m2lnL(tab, v[0], P.sig("f", v[1])).sum() if (-10.6 <= v[0] <= -9.5 and .01 <= v[1] <= .15) else 1e9
            r = minimize(fn, (-9.97, .05), method="Nelder-Mead", options=dict(initial_simplex=[(-9.97, .05), (-9.92, .05), (-9.97, .06)], xatol=1e-3, fatol=2e-2, maxfev=80))
            L = P.m2lnL(tab, r.x[0], P.sig("f", r.x[1]))
            if base is None: base = L
            d = L-base; e = d.std()*np.sqrt(len(d)); res[Yc, i] = (d.sum(), e)
            print(f"  centre {Yc}  {FAM[i][0]:8s} {FAM[i][1]!s:5s} log a0 {r.x[0]:.3f} floor {r.x[1]:.3f}  D = {d.sum():+7.1f} +- {e:.1f}")
    for i in range(7):
        z = {Y: res[Y, i][0]/max(res[Y, i][1], 1e-9) for Y in (.4, .5, .6)}
        word = "REFUSED" if min(z.values()) > 3 else "DISFAVOURED" if z[.5] > 2 else "NOT SEPARATED"
        print(f"  {FAM[i][0]:8s} {FAM[i][1]!s:4s} D/error at 0.4, 0.5, 0.6: {z[.4]:+.1f} {z[.5]:+.1f} {z[.6]:+.1f}  {word}")
print("kappa trials 3"); print("exit", int(bad > 0)); sys.exit(int(bad > 0))
