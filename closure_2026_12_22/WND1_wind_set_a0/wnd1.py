"""WND1: is a0 set by winds from young stars? Rules: FROZEN_CRITERIA.md. python3 wnd1.py [MUTATE]; reads real_research/data/sparc_master_clean.csv, writes nothing"""
import sys, os, math, csv
import numpy as np
from scipy.optimize import brentq
MUT = "MUTATE" in sys.argv; rng = np.random.default_rng(20261222); P = print; bad = []
G, MSUN, MPC = 6.6743e-11, 1.98847e30, 3.0856776e22
H0, h, OM, FB = 67.4e3/MPC, 0.674, 0.315, 1/6.41
CSQ = dict(canonical=1.8721e-10, alt=2.2624e-10); MEAN = dict(canonical=0.456, alt=0.377)


def check(n, ok, t):
    P(("PASS " if ok else "FAIL ")+n+": "+t)
    if not ok: bad.append(n)


def E(z): return math.sqrt(OM*(1+z)**3+1-OM)


def alpha2(V200, z=0.0):
    """(largest speed / V200)^2 of a cold halo; concentration of Dutton and Maccio 2014 (z 0: as in K135; z > 0: their eqs 10 and 11)"""
    M = V200**3/(10*G*H0*E(z))/MSUN; a, b = 0.905, -0.101
    if z: a, b = 0.520+(0.905-0.520)*math.exp(-0.617*z**1.21), -0.101+0.026*z
    c = 10**(a+b*np.log10(M/(1e12/h))); return 0.216*c/(np.log(1+c)-c/(1+c))


def v200(Vf, z=0.0, fixed=None):
    V = np.array(Vf, float)/1.3
    for _ in range(60): V = Vf/np.sqrt(alpha2(V, z) if fixed is None else fixed)
    return V


def model(Vf, s, Q, kind="wind", z=0.0, fixed=None):
    """log10 a0 from the budget; Vf, Q in m/s"""
    V = v200(Vf, z, fixed); k = 10*(Vf/V)**4*H0*E(z)/FB
    x = dict(wind=V+s*Q, energy=V+s*Q*Q/V, kept=V+Q, floor=V+s*Q+3e4)[kind]
    return np.log10(k*x)


def like(res): return -0.5*len(res)*(math.log(2*math.pi*np.mean(res**2))+1)      # scatter free: its best value is the rms


def fit_const(y): return y.mean(), like(y-y.mean())


GRID = np.logspace(3, 7, 321)


def fit_A(y, Vf, s, kind="wind", fixed=None):
    L = [like(y-model(Vf, s, Q, kind, fixed=fixed)) for Q in GRID]; i = int(np.argmax(L)); return GRID[i], L[i]


def slopes(y, Vf, s): return np.linalg.lstsq(np.c_[np.ones_like(y), np.log10(s), np.log10(Vf)], y, rcond=None)[0]


def load(ml=0.5, inc=30):
    f = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../real_research/data/sparc_master_clean.csv")
    R = [r for r in csv.DictReader(open(f)) if float(r["Vflat"]) > 0 and int(r["Q"]) <= 2 and float(r["inc"]) >= inc]
    col = lambda k: np.array([float(r[k]) for r in R])
    Vf, st, gas = col("Vflat")*1e3, ml*col("L36")*1e9, 1.33*col("MHI")*1e9
    return Vf, st/(st+gas), np.log10(Vf**4/(G*(st+gas)*MSUN))


Vf, s, y = load(); n = len(y)
P(f"SPARC: {n} galaxies, flat speed {Vf.min()/1e3:.0f} to {Vf.max()/1e3:.0f} km/s, star share {s.min():.2f} to {s.max():.2f} (below 0.5: {int((s < .5).sum())})\n")
P("KNOWN ANSWERS")
D, Q, D0, DM = [], [], [], []
for _ in range(40):
    m = model(Vf, s, 3e5)+rng.normal(0, .1, n); q, l = fit_A(m, Vf, s); D.append(2*(l-fit_const(m)[1])); Q.append(q)
    DM.append(2*(fit_A(m, Vf, rng.permutation(s))[1]-fit_const(m)[1]))
    c = rng.normal(-10, .1, n); D0.append(2*(fit_A(c, Vf, s)[1]-fit_const(c)[1]))
use = DM if MUT else D
check("K1", np.median(use) >= 9 and abs(np.median(Q)/3e5-1) < .1, f"mocks of model A at Q 300 km/s{' with shuffled star shares' if MUT else ''}: D median {np.median(use):+.0f} (lowest {min(use):+.0f}), Q found {np.median(Q)/1e3:.0f} km/s")
check("K2", np.median(D0) < 9, f"mocks with one constant a0: D median {np.median(D0):+.0f} (highest {max(D0):+.0f})")
V0 = float(v200(np.array([1.6e5]))[0]); Mh = V0**3/(10*G*H0); Mb = brentq(lambda m: FB*Mh-.9*m*3e5/V0-m, 0, Mh)
check("K3", abs(math.log10(1.6e5**4/(G*Mb))-model(np.array([1.6e5]), .9, 3e5)[0]) < 1e-9, "the budget solved for the mass that stays gives the formula")

P("\nROW N, the number")
V = np.array([1.6e5]); kap = lambda q, f: float(10**model(V, .9, q)[0])/CSQ[f]; wN = {}
for f in CSQ:
    a, b = kap(440e3/3.5, f), kap(3300e3, f); inn = a <= MEAN[f] <= b; wN[f] = "LANDS" if inn and b/a < 2 else "SCALE ONLY" if inn else "MISS"
    need = [brentq(lambda q: kap(q, f)-t, 1, 1e8)/1e3 if kap(1, f) < t else float("nan") for t in (MEAN[f], .5)]
    P(f"[{f}] kappa {a:.2f} to {b:.2f}, a factor {b/a:.0f}; measured {MEAN[f]}: {wN[f]}. That needs Q = {need[0]:.0f} km/s, kappa 1/2 needs {need[1]:.0f}; with no wind at all {kap(1e-9, f):.2f}")


def rows(y, Vf, s, kind="wind", fixed=None, boot=400):
    m, lc = fit_const(y); q, la = fit_A(y, Vf, s, kind, fixed); mod = model(Vf, s, q, kind, fixed=fixed); r = y-mod
    d, md = slopes(y, Vf, s)[1], slopes(mod, Vf, s)[1]
    B = [slopes(y[i], Vf[i], s[i])[1] for i in (rng.integers(0, len(y), len(y)) for _ in range(boot))]; e = np.std(B)
    return dict(a=10**m, rmsc=(y-m).std(), q=q, rmsA=math.sqrt(np.mean(r**2)), D=2*(la-lc), slope=d, err=e, pred=md, sig=(md-d)/e, r=r)


P("\nROWS M AND G, real galaxies"); R = rows(y, Vf, s)
wM = "WORSE" if R["D"] <= -9 else "BETTER" if R["D"] >= 9 else "SAME"; wG = "EXCLUDED" if abs(R["sig"]) >= 3 else "ALLOWED"
P(f"one constant: a0 = {R['a']:.3e}, scatter {R['rmsc']:.3f} dex | model A: Q = {R['q']/1e3:.0f} km/s, scatter {R['rmsA']:.3f} dex | D = {R['D']:+.1f}: {wM}")
P(f"slope of log a0 with log star share at fixed speed: data {R['slope']:+.3f} +- {R['err']:.3f}, model A {R['pred']:+.3f}, {R['sig']:+.1f} errors: {wG}")
for a, b in ((0, .3), (.3, .5), (.5, .75), (.75, 1.01)):
    i = (s >= a) & (s < b); P(f"  star share {a:.2f} to {min(b, 1):.2f}: {i.sum():3d} galaxies, median log a0 {np.median(y[i]):.3f}; model A {np.median(y[i]-R['r'][i]):.3f}")

P("\nROW Z, redshift"); z1 = float(model(V, .9, R["q"], z=1.0)[0]-model(V, .9, R["q"])[0]); wZ = "INSIDE" if -.657 <= z1 <= .206 else "OUTSIDE"
P(f"log a0 from z 0 to 1 at fixed flat speed and star share: {z1:+.3f} dex; A0ZB3 -0.239 [-0.657, +0.206]: {wZ}\n")
for f in CSQ:
    bk = (["N"] if wN[f] == "MISS" else [])+(["M"] if wM == "WORSE" else [])+(["G"] if wG == "EXCLUDED" else [])
    P(f"[{f}] LANE WORD: "+("NOT EVALUABLE" if bad else f"BREAKS ({', '.join(bk)})" if bk else "FOLLOWS" if wN[f] == "LANDS" else "SCALE ONLY"))

P("\nBESIDE THE WORD")
for t, a, kw in (("0.4 solar units", load(.4), {}), ("0.6 solar units", load(.6), {}), ("inclination 45 or more", load(inc=45), {}), ("one alpha^2 = 1.35", (Vf, s, y), dict(fixed=1.35)),
                 ("energy winds, (Q/V)^2", (Vf, s, y), dict(kind="energy")), ("wind per ordinary mass kept", (Vf, s, y), dict(kind="kept")), ("30 km/s added to V", (Vf, s, y), dict(kind="floor"))):
    v, S, Y = a; r = rows(Y, v, S, boot=200, **kw)
    P(f"{t:28s} n {len(Y):3d}: constant {r['rmsc']:.3f} dex; model {r['rmsA']:.3f}, Q {r['q']/1e3:.0f} km/s, D {r['D']:+.1f}; slope data {r['slope']:+.2f} +- {r['err']:.2f}, model {r['pred']:+.2f} ({r['sig']:+.1f})")
P("Grudic's push, kappa = g_c/(f0 c sqrt(G rho)) at f0 = 1, the least it can be: "+"; ".join(f"{f} "+" to ".join(f"{g/CSQ[f]:.1f}" for g in (4e-10, 6e-10)) for f in CSQ))
P(f"exit {int(bool(bad))}"); sys.exit(int(bool(bad)))
