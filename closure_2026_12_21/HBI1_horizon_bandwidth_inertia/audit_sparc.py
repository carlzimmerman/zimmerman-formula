"""Audit of HBI1 on SPARC. The laws, the D1 statistic, the f fit, the resampling and one full likelihood are written here afresh; only the data readers and the
likelihood core of SHO7 are shared. Nothing is imported from the lane. kappa = 1/2 stays FITTED; footings never pooled.   Run: python3 audit_sparc.py > audit_sparc.out
"""
import os, sys, math, time, warnings
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
sys.dont_write_bytecode = True
warnings.filterwarnings("ignore")
import numpy as np, mpmath as mp
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path[:0] = [os.path.join(HERE, "..", "SHO_shutoff_swing", "SHO7_shape_test"), os.path.join(ROOT, "campaign_fresh_gravity")]
import sho7_core as c7, CFG4_common as C4
T0 = time.time(); print(__doc__.split("\n")[0]); BAD = []
def ck(n, ok, d=""): print(f"  {'ok  ' if ok else 'BAD '}  {n}" + (f"  [{d}]" if d else "")); BAD.extend([] if ok else [n])
# ------------------------------------------------ the laws from closed forms (Binet), 30 digits, then a cubic spline of ln nu against ln s
mp.mp.dps = 30; F = mp.mpf; FR = math.sqrt(8*math.pi/3)
J = lambda y: (mp.log(y) - 1/(2*y) - mp.digamma(y))/2
MU = {"scalar": (lambda y: 24*y*y*J(y), 1/6), "light": (lambda y: y*y*(F(1)/24 + (1 - y*y)*J(y))*240/11, 11/60), "waves": (lambda y: y*y*(F(1)/240 + (5 - y*y)/24 + (1 - y*y)*(4 - y*y)*J(y))*1008/191, 191/1008)}
KAP = {n: v[1]*FR for n, v in MU.items()}; SPL = {}
for n, (m, A) in MU.items():
    lx = np.linspace(-12, 11, 700); mu = np.array([float(m(mp.e**F(x)*F(A))) for x in lx]); SPL[n] = CubicSpline(lx + np.log(mu), -np.log(mu))
def lnnu(n, ls):
    if n == "adopted": s = np.exp(ls); return np.log((1 + np.sqrt(1 + 4/s))/2)
    if n == "usual": return -np.log(-np.expm1(-np.exp(ls/2)))
    lo, hi = SPL[n].x[0], SPL[n].x[-1]; return np.where(ls < lo, -ls/2, np.where(ls > hi, 0, SPL[n](np.clip(ls, lo, hi))))
kof = lambda n: KAP.get(n, 0.5)
TAB = {n: (lambda t: (t, np.gradient(t, c7.DLS)))(lnnu(n, c7.LS)) for n in ("scalar", "light", "waves", "adopted", "usual")}
# ------------------------------------------------ D1
print("\nD1. weighted rms of log10(g_obs) - log10(g_law), weights (V/eV)^2, one mass-to-light value for all (bulge 1.4 times)")
gal = C4.load_sparc(); cat = lambda k: np.concatenate([q[k] for q in gal]); V, E, Vg, Vd, Vb, R = (cat(k) for k in ("Vobs", "eV", "Vgas", "Vdisk", "Vbul", "R")); KPC = 3.0857e19
def d1(n, a0, ML, w=None):
    gb = (np.sign(Vg)*Vg**2 + ML*Vd**2 + 1.4*ML*Vb**2)*1e6/(R*KPC); go = (V*1e3)**2/(R*KPC); ok = (gb > 0) & (V > 0); ls = np.log(gb[ok]/a0)
    r = np.log10(go[ok]/gb[ok]) - lnnu(n, ls)/math.log(10); ww = (np.maximum(V[ok], 1)/np.maximum(E[ok], 1))**2 if w is None else np.ones(ok.sum()); return math.sqrt((ww*r*r).sum()/ww.sum())
LANE1 = {("canonical", "scalar"): (.0997, .63), ("canonical", "light"): (.0988, .60), ("canonical", "waves"): (.0986, .59), ("alt", "scalar"): (.0988, .58), ("alt", "light"): (.0994, .55), ("alt", "waves"): (.0997, .54), ("canonical", "adopted"): (.1009, .60), ("canonical", "usual"): (.0999, .62), ("alt", "adopted"): (.0994, .55), ("alt", "usual"): (.0989, .57)}
MLs = np.round(np.arange(.50, .801, .01), 2)
for ft in ("canonical", "alt"):
    for n in ("scalar", "light", "waves", "adopted", "usual"):
        a0 = C4.A0[ft]*kof(n)/.5; v = [d1(n, a0, m) for m in MLs]; i = int(np.argmin(v)); u = [d1(n, a0, m, 1) for m in MLs]; L = LANE1[ft, n]
        print(f"  {ft:9s} {n:8s} own {v[i]:.4f} at {MLs[i]:.2f}   lane {L[0]:.4f} at {L[1]:.2f}   {'(line 0.110: pass)' if v[i] <= .110 else 'FAIL'}   every point alike: {min(u):.4f}")
        ck(f"D1 {ft} {n}", abs(v[i] - L[0]) < 6e-5 and abs(MLs[i] - L[1]) < .011)
# ------------------------------------------------ the likelihood, written again for a cross-check of the shared core
print("\nLIKELIHOOD. own code per galaxy (scipy least_squares, four nuisances with priors, Gauss-Newton determinant) against the shared core, floor 5 %, centre 0.5, canonical")
G, info = c7.load(); print(f"  {info['n_gal']} galaxies, {info['n_pts']} points")
def own(g, n, a0, f, Yc):
    s = np.sqrt(g["e"]**2 + (f*g["V"])**2); i0 = math.radians(g["inc"]); ei = math.radians(g["einc"]); sD = math.sqrt(math.log1p((g["eD"]/g["D"])**2)); w = .1*math.log(10)
    def res(t):
        st = Yc*math.exp(w*t[0])*g["d"] + 1.4*Yc*math.exp(w*t[1])*g["b"]; gb = np.maximum((g["g"] + st)/g["R"]*c7.ACC, .02*st/g["R"]*c7.ACC + 1e-16)
        gg = gb*np.exp(lnnu(n, np.log(gb/a0))); vp = np.sqrt(gg*g["R"]/c7.ACC*math.exp(sD*t[2]))*abs(math.sin(max(i0 + ei*t[3], .05)))/math.sin(i0); return np.concatenate([(g["V"] - vp)/s, t])
    r = least_squares(res, np.zeros(4), x_scale=1.0, xtol=1e-10, ftol=1e-12, gtol=1e-10); return 2*r.cost + 2*np.log(s).sum() + np.linalg.slogdet(r.jac.T@r.jac)[1]
la = lambda n, ft: math.log10(kof(n)*c7.UNIT[ft]); P = {Y: c7.Pack(G, Y) for Y in (.5, .6)}
o = {n: np.array([own(g, n, 10**la(n, "canonical"), .05, .5) for g in G]) for n in ("light", "adopted")}
s = {}
for n in o: P[.5].t[:] = 0; s[n] = P[.5].m2lnL(TAB[n], la(n, "canonical"), P[.5].sig("f", .05)).copy()
print(f"  D(light less adopted) at a fixed 5 % floor: own {(o['light'] - o['adopted']).sum():.2f}, shared core {(s['light'] - s['adopted']).sum():.2f}; largest difference of -2 ln L in one galaxy {max(abs(o[n] - s[n]).max() for n in o):.2g}")
ck("own likelihood and shared core give the same D to 1", abs((o['light'] - o['adopted']).sum() - (s['light'] - s['adopted']).sum()) < 1)
# ------------------------------------------------ D2
print("\nD2. D = -2 ln L(law, a0 fixed) + 2 ln L(adopted, kappa = 1/2); negative = this law is better. Floor fitted for each law; error from 2000 resamples of galaxies (own seed)")
FG = np.array([.03, .04, .045, .05, .055, .06, .065, .07, .08, .10]); N = len(G); rng = np.random.default_rng(77)
W = np.vstack([np.ones(N), rng.multinomial(N, np.ones(N)/N, 2000).astype(float)])
def curve(n, Y, ft="canonical", l=None):
    p = P[Y]; p.t[:] = 0; return np.array([p.m2lnL(TAB[n], la(n, ft) if l is None else l, p.sig("f", f)).copy() for f in FG])
def low(S):                                            # minimum over the floor by a cubic spline, sampled finely
    x = np.linspace(FG[0], FG[-1], 701); y = CubicSpline(FG, S, axis=0)(x); return y.min(0), x[y.argmin(0)]
LANE2 = {("scalar", .5): (-28.4, 30.9), ("scalar", .6): (-73.8, 32.9), ("light", .5): (-33.6, 45.5), ("light", .6): (-71.3, 48.8), ("waves", .5): (-29.2, 51.5), ("waves", .6): (-63.4, 54.5)}; Z = {}
for Y in (.5, .6):
    b, fb = low(curve("adopted", Y)@W.T)
    for n in ("scalar", "light", "waves"):
        a, fa = low(curve(n, Y)@W.T); d = a - b; e = .5*(np.percentile(d[1:], 84.135) - np.percentile(d[1:], 15.865)); Z[n, Y] = d[0]/e; L = LANE2[n, Y]
        print(f"  centre {Y}: {n:7s} own {d[0]:6.1f} +- {e:.1f} ({d[0]/e:+.1f})   lane {L[0]:6.1f} +- {L[1]:.1f}   floors {fa[0]:.4f} (this law), {fb[0]:.4f} (adopted)"); ck(f"D2 {n} {Y}", abs(d[0] - L[0]) < 1 and abs(e/L[1] - 1) < .08)
for n in ("scalar", "light", "waves"):
    k, h = min(Z[n, .5], Z[n, .6]), max(Z[n, .5], Z[n, .6]); print(f"  {n}: kinder centre {k:+.1f}, harsher {h:+.1f} -> {'DISFAVOURED' if k > 2 else 'PREFERRED' if h < -2 else 'NOT DISTINGUISHED'} by the frozen words")
print("\nCONTROL. a0 three times too large must fail D1 and be DISFAVOURED (canonical)")
wide = np.round(np.arange(.30, 1.201, .01), 2)
for n, L1, L2 in (("scalar", (.1246, .34), (1125.8, 1164.1)), ("light", (.1292, .32), (1341.3, 1397.5))):
    a0 = 3*C4.A0["canonical"]*kof(n)/.5; v = [d1(n, a0, m) for m in wide]; i = int(np.argmin(v)); v5 = min(d1(n, a0, m) for m in MLs); d = [low(curve(n, Y, l=la(n, "canonical") + math.log10(3))@W[:1].T)[0][0] - low(curve("adopted", Y)@W[:1].T)[0][0] for Y in (.5, .6)]
    print(f"  {n:6s} D1 {v[i]:.4f} at {wide[i]:.2f} (lane {L1[0]} at {L1[1]}), inside 0.50 to 0.80 at best {v5:.4f}: FAIL; D2 {d[0]:.0f}, {d[1]:.0f} (lane {L2[0]:.0f}, {L2[1]:.0f})"); ck(f"control {n}", abs(v[i] - L1[0]) < 1e-4 and v5 > .11 and max(abs(x/y - 1) for x, y in zip(d, L2)) < .02)
# ------------------------------------------------ against the usual relation with a0 as predicted, and the shape alone
print("\nBESIDE THE RULE. The same D against the usual relation at kappa = 1/2 (a0 fixed for both), which the lane does not print")
for Y in (.5, .6):
    b, _ = low(curve("usual", Y)@W.T)
    for n in ("scalar", "light"):
        a, _ = low(curve(n, Y)@W.T); d = a - b; e = .5*(np.percentile(d[1:], 84.135) - np.percentile(d[1:], 15.865)); print(f"  centre {Y}: {n:7s} {d[0]:6.1f} +- {e:.1f} ({d[0]/e:+.1f})")
print("\nMOCKS, own generator (nuisances from their priors, noise = quoted error plus a floor, correlated along radius), canonical, 60 per case")
DATA2 = {("scalar", .5): (-28.4, 30.9), ("scalar", .6): (-73.8, 32.9), ("waves", .5): (-29.2, 51.5), ("waves", .6): (-63.4, 54.5)}
def fake(truth, Y, f, ar, r):
    p = P[Y]; t = r.standard_normal((N, 4)); w = .1*math.log(10); i = p.id; st = Y*np.exp(w*t[:, 0])[i]*p.d + 1.4*Y*np.exp(w*t[:, 1])[i]*p.b; gb = np.maximum(p.g + st, .02*st + 1e-16)
    vt = np.sqrt(gb*np.exp(lnnu(truth, np.log(gb) - la(truth, "canonical")*math.log(10)))*p.R/c7.ACC*np.exp(p.sD*t[:, 2])[i])*np.abs(np.sin(np.maximum(p.i0 + p.ei*t[:, 3], .05)))[i]/np.sin(p.i0)[i]
    z = r.standard_normal(len(vt)); 
    for a, m in zip(p.st, p.n):
        for j in range(a + 1, a + m): z[j] = ar*z[j-1] + math.sqrt(1 - ar*ar)*z[j]
    q = c7.Pack(G, Y); q.V = np.maximum(vt + z*np.sqrt(p.e**2 + (f*vt)**2), 2.); return q
def Dm(q, n):
    r = []
    for m in (n, "adopted"): q.t[:] = 0; r.append(low(np.array([q.m2lnL(TAB[m], la(m, "canonical"), q.sig("f", f)).sum() for f in FG])[:, None])[0][0])
    return r[0] - r[1]
for f, ar in ((.05, .7), (.044, .7), (.044, 0.)):
    for n in ("scalar", "waves"):
        row = []
        for Y in (.5, .6):
            d = {t: np.array([Dm(fake(t, Y, f, ar, np.random.default_rng(1000*k + int(100*Y) + (7 if t == "adopted" else 0))), n) for k in range(60)]) for t in (n, "adopted")}; D, e = DATA2[n, Y]
            row.append(f"centre {Y}: true law {d[n].mean():+.0f} (scatter {d[n].std():.0f}), adopted true {d['adopted'].mean():+.0f} ({d['adopted'].std():.0f}); data {(D - d[n].mean())/e:+.1f} and {(D - d['adopted'].mean())/e:+.1f} by the resampling error")
        print(f"  floor {f:.3f}, correlation {ar}: {n:7s} " + "; ".join(row))
print("  (lane, 20 mocks: scalar -18 / +41 and -21 / +44, data -0.3 / -2.3 and -1.6 / -3.6; waves -52 / +101 and -58 / +107, data +0.4 / -2.5 and -0.1 / -3.1)")
print("\nD3, scalar and usual, centre 0.5: a0 fitted")
FG0, LAG = FG, np.arange(-10.13, -9.86, .045); FG = FG0[1:8]; TOP = {}
for n, L in (("scalar", -10.016), ("waves", -10.022), ("usual", -9.988)):
    S = np.array([low(curve(n, .5, l=l)@W[:1].T)[0][0] for l in LAG]); c = CubicSpline(LAG, S); x = np.linspace(LAG[0], LAG[-1], 2701); x0 = x[c(x).argmin()]; TOP[n] = c(x).min(); print(f"  {n}: log10 a0 = {x0:.3f} (lane {L}), kappa = {10**x0/c7.UNIT['canonical']:.3f} canonical, {10**x0/c7.UNIT['alt']:.3f} alt"); ck(f"D3 {n}", abs(x0 - L) < .004)
print(f"  shape alone, a0 free for both, centre 0.5: scalar less usual {TOP['scalar'] - TOP['usual']:+.1f} (lane +4.4), waves less usual {TOP['waves'] - TOP['usual']:+.1f} (lane +1.6)"); ck("shape alone", abs(TOP['scalar'] - TOP['usual'] - 4.4) < 1 and abs(TOP['waves'] - TOP['usual'] - 1.6) < 1)
print(f"\n{len(BAD)} disagreements" + (": " + "; ".join(BAD) if BAD else "")); print(f"({time.time() - T0:.0f} s)", file=sys.stderr); sys.exit(1 if BAD else 0)
