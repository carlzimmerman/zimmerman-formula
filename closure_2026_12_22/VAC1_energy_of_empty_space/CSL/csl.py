"""CSL: can the cold part and the vacuum come from one source, and does that link 5.41 to kappa?
MUTATE=1 uses the wrong bookkeeping (made cold matter does not thin as space grows); the checks must then fail (exit 1)."""
import os, sys, json
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
MUT = os.environ.get("MUTATE") == "1"
pi = np.pi; c = 2.99792458e8; Mpc = 3.0856775814913673e22
OR = 4.18343e-5                                           # photons and neutrinos, omega
h, ob, oc = 0.6736, 0.02237, 0.1200                       # Planck 2018 base values
Ob, Oc = ob/h**2, oc/h**2; Or = OR/h**2; Ov = 1-Ob-Oc-Or
R, sR = oc/ob, oc/ob*np.hypot(0.0012/0.1200, 0.00015/0.02237)
H0 = 1e5*h/Mpc; q = np.sqrt(3/(8*pi))                     # sqrt(G rho) = q H sqrt(share)
LCK = {"canonical": (0.456, 0.053), "alt": (0.377, 0.044)}
out, fails, tried = {}, [], []
def say(*a): print(*a, flush=True)
def chk(n, ok):
    say(("PASS " if ok else "FAIL ")+n)
    if not ok: fails.append(n)
def num(n, can, alt):                                    # a definite value of kappa, counted
    tried.append(n); z = [(v-LCK[f][0])/LCK[f][1] for v, f in ((can, "canonical"), (alt, "alt"))]
    say(f"  kappa[{n}] canonical {can:.4g} ({z[0]:+.1f} errors), alt {alt:.4g} ({z[1]:+.1f})"); out[n] = (can, alt)
say(f"R = {R:.3f} +- {sR:.3f}; shares b {Ob:.4f} c {Oc:.4f} v {Ov:.4f}; cold/vacuum today {Oc/Ov:.4f}")

say("\nS1 one clock, one scale: P = A[(X-1)^2-1]")
# rho = 2XP'-P = A(3X^2-2X); charge a^3 Q (X-1) const; vacuum at X=1 is A
XI = brentq(lambda X: 3*X*X-2*X-1-Oc/Ov, 1, 5); CI = np.sqrt(XI)*(XI-1)
for z in (0, 1, 1100):
    X = brentq(lambda X: np.sqrt(X)*(X-1)-CI*(1+z)**3, 1, 1e9); w = (X*X-2*X)/(3*X*X-2*X); cs2 = (X-1)/(3*X-1)
    say(f"  z {z}: w of the whole {w:+.3f}, sound speed^2 {cs2:.3f} c^2, energy / (what dust plus constant would have) {(3*X*X-2*X)/(1+Oc/Ov*(1+z)**3):.3g}")
Lam = 3*(H0/c*Mpc)**2*Ov; mu = np.sqrt(4*Lam); need = 8.89e6
say(f"  stiffness mu_K = 2 sqrt(Lambda) = {mu:.3g} /Mpc; needed {need:.3g} (KD1); mu_K^2 short by {(need/mu)**2:.2g}")
chk("S1 stiffness fails by more than 1e15", (need/mu)**2 > 1e15); out["S1_short"] = (need/mu)**2

say("\nS2 one substance P = -T sqrt(1-Q^2): rho = sqrt(T^2+n^2)")
say("  static clump: Q sqrt(-g00) constant, Q<1. Surroundings n_out/T must exceed about 1/sqrt(2 depth)")
for v in (50, 200, 1000):
    d = 3*(v*1e3/c)**2; say(f"  speed {v} km/s, depth 3v^2: surroundings must be > {1/np.sqrt(2*d):.0f} T; today's mean cold density is {Oc/Ov:.2f} T")
num("S2 same sheet carries the law, a0^2 = 4 pi G T", np.sqrt(4*pi), np.sqrt(4*pi*Ov))

say("\nS3/S4 drops, or a change of state at the vacuum's own energy")
for z in (1100, 5.5e6): say(f"  born by z {z:g}: density of the drops, or energy released, must be > {Oc/Ov*(1+z)**3:.2g} rho_v")
say(f"  with energy of order rho_v the cold part is born at z {(Ov/Oc)**(1/3)-1:.2f}")
chk("S4 misses by more than 1e8 at the microwave background", Oc/Ov*1101**3 > 1e8)

say("\nS5 empty space drops out cold clumps at the rate a0/c")
def back(kap, mode, amin=1e-4):
    "integrate from today back; returns comoving cold at amin / today"
    def f(N, y):
        a = np.exp(N); rv, C = y; E = np.sqrt(Ob*a**-3+max(C, -Ob*.99)*a**-3+rv+Or*a**-4)
        g = {"const": kap*q*np.sqrt(Ov), "follow": kap*q*np.sqrt(rv), "alt": kap*q*E}[mode]/E
        return [-g*rv, g*rv*(1 if MUT else a**3)]
    s = solve_ivp(f, [0, np.log(amin)], [Ov, Oc], rtol=1e-9, atol=1e-13); return s.y[1, -1]/Oc
r = Oc/Ov; eps = 3*r/(1+r)
if not MUT:
    ks = {m: brentq(lambda k: back(k, m), 0.05, 6) for m in ("const", "follow", "alt")}
    num("S5 all cold made this way, constant rate", ks["const"], ks["alt"])
    num("S5 all cold made this way, rate follows vacuum", ks["follow"], ks["alt"])
chk("S5 alt agrees with closed form eps/(3-eps)=cold/vacuum", abs(back(eps/q, "alt")) < 0.01)
I = quad(lambda a: a**2/np.sqrt((Ob+Oc)*a**-3+Ov+Or*a**-4), 1e-6, 1)[0]
chk("S5 small-rate limit agrees with a direct integral", abs((1-back(1e-3, "const"))/(1e-3*q*np.sqrt(Ov)*Ov*I/Oc)-1) < 0.02)
if MUT: say("fails:", fails); sys.exit(1 if fails else 0)
for f, ms in (("canonical", ("const", "follow")), ("alt", ("alt",))):
    for m in ms:
        a, b = 1-back(.5, m), 1-back(LCK[f][0], m); kmax = brentq(lambda k: 1-back(k, m)-.06, 1e-3, 3)
        say(f"  {f} {m}: at 1/2 {100*a:.1f} per cent of today's cold is younger than the microwave background, at the measured kappa {100*b:.1f}; 6 per cent allows kappa < {kmax:.3f}")
        out["S5_"+m] = (a, b, kmax)

say("\nS6 the cold part feeds the vacuum at the rate a0/c, vacuum zero at the start")
rd = 147.05                                              # densities as omega, H in 100 km/s/Mpc
def hist(kap, zi, mode):
    def f(N, y):
        a = np.exp(N); s, C = y; E = np.sqrt((ob+C)*a**-3+s*s+OR*a**-4)
        if mode == "canonical": g = kap*q/E; return [g*C*a**-3/2, -g*s*C]     # s = sqrt(vacuum)
        g = kap*q; return [g*C*a**-3/2/max(s, 1e-12*a**-1.5), -g*C]
    N0 = -np.log1p(zi); C0 = oc; s0 = 0.
    if mode == "alt": s0 = np.sqrt(kap*q*C0*np.exp(-3*N0)*1e-6)               # first 1e-6 e-folds, by hand
    s = solve_ivp(f, [N0, 0], [s0, C0], rtol=1e-9, atol=1e-14, dense_output=True, method="LSODA")
    def E(z):
        if z > zi: return np.sqrt((ob+oc)*(1+z)**3+OR*(1+z)**4)
        s_, C = s.sol(-np.log1p(z)); return np.sqrt((ob+C)*(1+z)**3+s_**2+OR*(1+z)**4)
    return E, s
def DM(E, z, zi=None):
    p = [np.log1p(zi)] if zi and zi < z else None
    return 2997.92458*quad(lambda x: np.exp(x)/E(np.expm1(x)), 0, np.log1p(z), epsrel=1e-7, limit=400, points=p)[0]
LC = lambda z: np.sqrt((ob+oc)*(1+z)**3+h**2-ob-oc-OR+OR*(1+z)**4)
D0 = DM(LC, 1090)                                        # distance to the last scattering, held fixed
# DESI DR2 distances as used elsewhere in the record (z, DM/rd, error, DH/rd, error, correlation)
D = [(.510,13.588,.167,21.863,.425,-.459),(.706,17.351,.177,19.455,.330,-.404),(.934,21.576,.152,17.641,.193,-.416),
     (1.321,27.601,.318,14.176,.221,-.434),(1.484,30.512,.760,12.817,.516,-.500),(2.330,38.988,.531,8.632,.101,-.431)]
def bao(E):
    x = ((DM(E, .295)**2*2997.92458*.295/E(.295))**(1/3)/rd-7.942)/.075; t = x*x
    for z, m, sm, d, sd, rr in D:
        a, b = (DM(E, z)/rd-m)/sm, (2997.92458/E(z)/rd-d)/sd; t += (a*a-2*rr*a*b+b*b)/(1-rr*rr)
    return t
base = bao(LC); say(f"  DESI DR2 distances, constant vacuum with Planck's values: chi2 {base:.1f} for 13 numbers")
def ksol(zi, mode):
    F = lambda x: DM(hist(np.exp(x), zi, mode)[0], 1090, zi)-D0
    g = np.linspace(np.log(1e-11), np.log(8), 28); v0 = F(g[0])
    for a, b in zip(g[:-1], g[1:]):
        v1 = F(b)
        if v0*v1 <= 0: return np.exp(brentq(F, a, b, xtol=1e-6))
        v0 = v1
    return np.nan
rows = {}
for nm, zi in (("equality", 3400), ("microwave background", 1090), ("first stars z 30", 30), ("first stars z 20", 20), ("z 10", 10), ("z 5", 5), ("z 3", 3), ("z 2", 2)):
    v = []
    for mode in ("canonical", "alt"):
        k = ksol(zi, mode); v.append(k)
        if np.isnan(k): say(f"  start {nm} {mode}: no solution"); continue
        E, s = hist(k, zi, mode); s1, C1 = s.sol(-np.log(2)); s0, C0 = s.y[:, -1]
        g = k*q*(s0 if mode == "canonical" else E(0))/E(0); w0 = -1-g*C0/s0**2/3; a0r = s1/s0 if mode == "canonical" else E(1)/E(0); b = bao(E)
        say(f"  start {nm:20s} {mode:9s} kappa {k:.4g}; h {E(0):.3f}; cold lost since {100*(1-C0/oc):.1f} %; w today {w0:.3f}; a0(z=1)/a0 {a0r:.2f}; vacuum(z=1)/today {(s1/s0)**2:.2f}; DESI chi2 {b:.1f}")
        rows[nm+"|"+mode] = (k, 1-C0/oc, w0, a0r, b)
    if zi >= 20: num("S6 start at "+nm, *v)
out["S6"] = rows
E, s = hist(1e-3, 1090, "canonical"); Cq = quad(lambda N: np.exp(-3*N)/np.sqrt((ob+oc)*np.exp(-3*N)+OR*np.exp(-4*N)), -np.log(1091), 0)[0]
chk("S6 small-rate limit agrees with a direct integral", abs(s.y[0, -1]/(1e-3*q*oc*Cq/2)-1) < .02)
for mode, tgt in (("canonical", (.5, .456, .35, .562)), ("alt", (.5, .377, .289, .465))):
    zs = []
    for t in tgt:
        try: zs.append((t, round(float(brentq(lambda z: ksol(z, mode)-t, 3 if mode == "alt" and t < .5 else 2.2, 45, xtol=1e-2)), 2)))
        except ValueError: zs.append((t, None))
    say(f"  start needed, {mode} (kappa, z): {zs}"); out["S6_start_"+mode] = zs

say("\nS7 when does a0 matter for the expansion?")
for f, sh in (("canonical", Ov), ("alt", 1.)):
    e = .5*q*np.sqrt(sh); say(f"  {f}: at kappa 1/2 c H today = {1/e:.2f} a0; far future {np.sqrt(Ov)/e:.2f} a0; 2 pi a0 = {2*pi*e:.3f} c H0")
num("S7 c H = a0 today", 1/(q*np.sqrt(Ov)), 1/q); num("S7 c H = 2 pi a0 today", 1/(2*pi*q*np.sqrt(Ov)), 1/(2*pi*q))
num("S7 c H = 2 pi a0 far future", 1/(2*pi*q), np.sqrt(Ov)/(2*pi*q))

say("\nAccident count: kappa = 2^a 3^b pi^c R^d and with 1+R")
co = np.array(sorted({round(float(2.**a*3.**b*pi**(cc/2)), 12) for a in range(-3, 4) for b in (-1, 0, 1) for cc in range(-2, 3)}))
ds = np.array([-2, -1, -.5, .5, 1, 2])
vals = lambda Rv: np.concatenate([np.outer(co, (Rv+u)**ds).ravel() for u in (0, 1)])
def hits(Rv, f, n): m, s = LCK[f]; return int((abs(vals(Rv)-m) < n*s).sum())
rng = np.random.default_rng(1); draws = np.exp(rng.uniform(0, np.log(30), 3000)); N = vals(R).size
for f in LCK:
    for n in (1, 2):
        a = hits(R, f, n); b = np.array([hits(x, f, n) for x in draws]); p = np.mean(b >= a)
        say(f"  {f}, within {n} error(s): {a} of {N} forms land; with a random R {b.mean():.1f} +- {b.std():.1f}; chance of as many {p:.2f}"); out[f"count_{f}_{n}"] = (a, N, b.mean(), p)
tol = abs(vals(R)-.5).min(); p = np.mean([abs(vals(x)-.5).min() <= tol for x in draws])
bst = min((abs(k*(R+u)**d-.5), k, u, d) for k in co for u in (0, 1) for d in ds)
say(f"  nearest form to 1/2: {bst[1]:.5g} x ({bst[2]} + R)^{bst[3]:g}, off by {tol:.4f}; a random R does as well in {p:.2f} of draws. Numerology"); out["nearest"] = (tol, p)
good = [n for n in tried if abs(out[n][0]-.456) < .106 or abs(out[n][1]-.377) < .088]
say(f"\ndefinite values of kappa tried here: {len(tried)}; within 2 errors on a footing: {good}")
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "csl.json"), "w"), indent=1, default=float)
say("fails:", fails); sys.exit(1 if fails else 0)
