"""CSL, second program: repair S6b (only collapsed cold matter feeds the vacuum), fair DESI comparison, growth.
MUTATE=1 puts the collapsed share to 1 at all times after z = 1090: S6b must then fall back on S6 and the control fails (exit 1)."""
import os, sys, json
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq, minimize_scalar
from scipy.special import erfc
MUT = os.environ.get("MUTATE") == "1"
q = np.sqrt(3/(8*np.pi)); OR = 4.18343e-5; h, ob, oc = .6736, .02237, .1200; K = 2997.92458; fails = []; res = {}
LCK = {"canonical": (0.456, 0.053), "alt": (0.377, 0.044)}
def say(*a): print(*a, flush=True)
def chk(n, ok):
    say(("PASS " if ok else "FAIL ")+n)
    if not ok: fails.append(n)
# collapsed share: Sheth-Tormen, Eisenstein-Hu smooth transfer function
om = ob+oc; Om = om/h**2; th = 2.7255/2.7; fb = ob/om
s_ = 44.5*np.log(9.83/om)/np.sqrt(1+10*ob**.75); al = 1-.328*np.log(431*om)*fb+.38*np.log(22.3*om)*fb**2
def T(k):                                                  # k in 1/Mpc
    g = om/h*(al+(1-al)/(1+(.43*k*s_)**4)); x = k/h*th**2/g; L = np.log(2*np.e+1.8*x); return L/(L+(14.2+731/(1+62.5*x))*x*x)
lk = np.linspace(np.log(1e-4), np.log(1e8), 60000); kk = np.exp(lk); P = kk**(.965+3)*T(kk)**2
def sig(Rr):
    x = kk*Rr; w = np.where(x < 1e-2, 1-x*x/10, 3*(np.sin(x)-x*np.cos(x))/np.maximum(x, 1e-9)**3); return np.sqrt(np.trapz(P*w*w, lk))
nrm = .811/sig(8/h); rhom = 2.775e11*om                    # Msun/Mpc^3
def S(M): return nrm*sig((3*M/(4*np.pi*rhom))**(1/3))
def EL(a): return np.sqrt(Om*a**-3+1-Om)
def Dg(a): return EL(a)*quad(lambda x: (x*EL(x))**-3, 0, a)[0]
D1 = Dg(1.)
def F_of(M):
    s = S(M)
    def F(z):
        nu = 1.686/(s*Dg(1/(1+z))/D1)                       # share with nu' > nu, A = .3222 a = .707 p = .3
        f = lambda n: .3222*np.sqrt(2*.707/np.pi)*(1+(.707*n*n)**-.3)*np.exp(-.707*n*n/2)
        return quad(f, nu, max(nu*1.0001, 40), limit=200)[0]
    zz = np.concatenate([np.linspace(0, 12, 40), np.geomspace(12.5, 1090, 40)]); v = np.array([F(z) for z in zz])
    return s, (lambda z: np.ones_like(np.asarray(z, float))*1.) if MUT else (lambda z: np.interp(z, zz, v))
def hist(kap, mode, F, zi=1090., oc0=oc):
    def f(N, y):
        a = np.exp(N); s, C = y; w = float(F(np.expm1(-N)))
        if mode == "canonical": E = np.sqrt((ob+C)*a**-3+s*s+OR*a**-4)
        if mode == "canonical": g = kap*q*w/E; return [g*C*a**-3/2, -g*s*C]
        g = kap*q*w; return [g*C*a**-3, -g*C]                          # here y[0] is the vacuum itself, not its root
    s = solve_ivp(f, [-np.log1p(zi), 0], [0, oc0], rtol=1e-8, atol=1e-14, dense_output=True, max_step=.1)
    if mode == "alt":
        g_ = s.sol; s.sol = lambda N: np.array([np.sqrt(max(g_(N)[0], 0)), g_(N)[1]]); s.y[0] = np.sqrt(s.y[0])
    def E(z):
        if z > zi: return np.sqrt((ob+oc0)*(1+z)**3+OR*(1+z)**4)
        a, C = s.sol(-np.log1p(z)); return np.sqrt((ob+C)*(1+z)**3+a*a+OR*(1+z)**4)
    return E, s
def DM(E, z, zi=None): return K*quad(lambda x: np.exp(x)/E(np.expm1(x)), 0, np.log1p(z), epsrel=1e-7, limit=400, points=[np.log1p(zi)] if zi and zi < z else None)[0]
def LC(h_, o=oc): return lambda z: np.sqrt((ob+o)*(1+z)**3+h_**2-ob-o-OR+OR*(1+z)**4)
D00 = DM(LC(h), 1090); target = lambda o: D00*((ob+o)/om)**-.25; rdf = lambda o: 147.05*((ob+o)/om)**-.23
def ksol(mode, F, zi=1090., o=oc):
    f = lambda x: DM(hist(np.exp(x), mode, F, zi, o)[0], 1090, zi)-target(o); g = np.linspace(np.log(1e-9), np.log(60), 28); a0 = f(g[0])
    for a, b in zip(g[:-1], g[1:]):
        b0 = f(b)
        if a0*b0 <= 0: return np.exp(brentq(f, a, b, xtol=1e-6))
        a0 = b0
    return np.nan
BD = [(.510,13.588,.167,21.863,.425,-.459),(.706,17.351,.177,19.455,.330,-.404),(.934,21.576,.152,17.641,.193,-.416),
     (1.321,27.601,.318,14.176,.221,-.434),(1.484,30.512,.760,12.817,.516,-.500),(2.330,38.988,.531,8.632,.101,-.431)]
def bao(E, rd):
    x = ((DM(E, .295)**2*K*.295/E(.295))**(1/3)/rd-7.942)/.075; t = x*x
    for z, m, sm, d, sd, r in BD: a, b = (DM(E, z)/rd-m)/sm, (K/E(z)/rd-d)/sd; t += (a*a-2*r*a*b+b*b)/(1-r*r)
    return t
def growth(E, s, zi, Cf):                                  # linear growth, cold lost evenly; end value over that of a constant vacuum
    def f(N, y):
        z = np.expm1(-N); e = E(z); d = (np.log(E(np.expm1(-N-1e-3)))-np.log(E(np.expm1(-N+1e-3))))/2e-3
        return [y[1], -(2+d)*y[1]+1.5*(ob+Cf(z))*np.exp(-3*N)/e**2*y[0]]
    return solve_ivp(f, [-np.log(1001), 0], [1, 1], rtol=1e-7, atol=1e-9, max_step=.05).y[0, -1]
one = lambda z: 1.
g0 = growth(LC(h), None, None, lambda z: oc)

say("S6b: only collapsed cold matter feeds the vacuum")
for M in (1e8, 1e6, 1e-6) if not MUT else (1e8,):
    s, F = F_of(M); say(f" smallest body {M:g} Msun: sigma {s:.2f}; collapsed share at z 0, 3, 10, 20: "+", ".join(f"{float(F(z)):.3f}" for z in (0, 3, 10, 20)))
    for mode in LCK:
        k = ksol(mode, F)
        if np.isnan(k): say(f"  {mode}: no solution"); continue
        E, sol = hist(k, mode, F); s0, C0 = sol.y[:, -1]; s1 = sol.sol(-np.log(2))[0]; b = bao(E, 147.05)
        lost = 1-C0/oc; kind = (k-LCK[mode][0])/LCK[mode][1]; gr = growth(E, sol, 0, lambda z: sol.sol(-np.log1p(z))[1] if z < 1090 else oc)/g0
        a0r = s1/s0 if mode == 'canonical' else E(1)/E(0)
        say(f"  {mode:9s} kappa {k:.3f} ({kind:+.1f} errors); h {E(0):.3f}; cold lost {100*lost:.0f} %; vacuum(z=1)/today {(s1/s0)**2:.2f}; a0(z=1)/a0 {a0r:.2f}; growth {gr:.2f} of normal; DESI chi2 {b:.0f}")
        res[f"S6b|{M:g}|{mode}"] = (k, lost, (s1/s0)**2, b, gr)
        if M == 1e8: chk(f"S6b differs from S6 started at the microwave background ({mode})", k > .05)
if MUT: say("fails:", fails); sys.exit(1 if fails else 0)

say("\nS6 against DESI, early cold density free within Planck's error in both")
def best(fun):
    r = minimize_scalar(lambda x: fun(oc+.0012*x)+x*x, bounds=(-6, 4), method="bounded", options={"xatol": 1e-2}); return r.fun, r.x
def lcdm(o): hh = brentq(lambda x: DM(LC(x, o), 1090)-target(o), .5, 1.); return bao(LC(hh, o), rdf(o))
b0 = best(lcdm); say(f"  constant vacuum: chi2 {b0[0]:.1f} (early cold density moved by {b0[1]:+.1f} errors)"); res["lcdm"] = b0
for mode, zs in (("canonical", (20, 14, 12, 10, 9, 8, 7, 5)), ("alt", (20, 10, 6, 5, 4, 3.5, 3))):
    for zi in zs:
        st = {}
        def fun(o):
            k = ksol(mode, one, zi, o); E, s = hist(k, mode, one, zi, o); st.update(k=k, E=E, s=s, o=o); return bao(E, rdf(o))
        c2, x = best(fun); fun(oc+.0012*x); s, o = st["s"], st["o"]
        gr = growth(st["E"], s, zi, lambda z: s.sol(-np.log1p(z))[1] if z < zi else o)/g0
        say(f"  {mode:9s} start z {zi:4g}: kappa {st['k']:.3f}, chi2 {c2:.1f} ({c2-b0[0]:+.1f} against constant), early cold {x:+.1f} errors, h {st['E'](0):.3f}, cold lost {100*(1-s.y[1,-1]/o):.0f} %, growth {gr:.3f} of normal")
        res[f"S6|{mode}|{zi}"] = (st["k"], c2-b0[0], x, 1-s.y[1, -1]/o, gr)
json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "csl2.json"), "w"), indent=1, default=float)
say("fails:", fails); sys.exit(1 if fails else 0)
