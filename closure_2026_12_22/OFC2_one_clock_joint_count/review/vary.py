"""review: X under changes the lane did not try or did not stack. Uses the lane's loaders, null tables and maps read-only; the cluster statistic is recomputed here. no vote"""
import sys, os; sys.dont_write_bytecode = True
HR = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HR))
from ofc2_core import *
import ofc2_core as K
from scipy.stats import chi2, norm
MOD = os.path.join(os.path.dirname(HR), "ofc2_model")
CD = load(); Z = np.load(MOD + "/map.npz"); H0 = curves_table(); T0 = pairs_table()
S_ = json.load(open(os.path.join(UP, "OPR6_heavy_galaxy_halo", "opr6_sparc.json")))
OB = json.load(open(os.path.join(UP, "OPR6B_blind_heavy_galaxy", "oprb_curves_fit.json")))
NN = (1., 1.25, 1.5, 2., 3.); lnP = np.log(PG)
dof = lambda S, k: float(norm.isf(chi2.sf(S, k) / 2))
trap = lambda y, x: float(np.sum(.5 * (y[1:] + y[:-1]) * np.diff(x)))

def stat(c, a0, n, rc=100., low=1., stars=1., useE=True):
    c = dict(c, star=c['star'] * stars); g, Mc = cold(c, a0); g = g[0]; Mc = Mc[0]
    Ph = integrals(g[None])[0][0]; m0 = at(Mc, rc)
    if low != 1: m0 = rc**2 * law_inv(at(g, rc) * low, a0) / G - at(c['gas'], rc) - at(c['star'], rc)
    R = np.geomspace(max(150., 1.02 * rc), c['R200'] * .99999, 60); D = []; E = []; lp = []
    xx = np.concatenate([[1e-3], X]); pp = np.concatenate([[0], Ph]); m5 = at(Mc, c['R500'])
    for r in R:
        def I(q):
            t = np.linspace(0, 1, 400) * q
            return trap(np.maximum(np.interp(r, xx, pp) - np.interp(t, xx, pp), 0)**n * t * t, t)
        M = at(Mc, r)
        if M <= 0: continue
        a, b = I(rc), I(r)
        D.append(np.log(m0 / a * b / M) if m0 > 0 else -5.)
        E.append(np.log(m5 / M) if (useE and r < c['R500'] and m5 > 0) else 0.)
        lp.append((np.log(4 * np.pi * RHO * b) - np.log(M)) / n)
    D, E, lp = map(np.array, (D, E, lp)); A = np.maximum(np.maximum(D, E), 0); o = np.full(len(PG), np.inf)
    for i in range(len(lp) - 1):
        lo, hi = sorted((lp[i], lp[i + 1])); w = (lnP >= lo) & (lnP <= hi)
        if w.any():
            t = (lnP[w] - lp[i]) / (lp[i + 1] - lp[i])
            o[w] = np.minimum(o[w], np.maximum(np.maximum(D[i] * (1 - t) + D[i + 1] * t, E[i] * (1 - t) + E[i + 1] * t), 0))
    b = ~np.isfinite(o); o[b] = np.where(abs(lnP[b] - lp[0]) < abs(lnP[b] - lp[-1]), A[0], A[-1])
    return o

# offsets and spreads of the planted halos at other core radii, relative to 100 kpc: ratios read from the addendum's Q2 rows
OFFS = {50.: (3.4, 3.), 100.: (1, 1), 150.: (.55, .5), 200.: (.41, .4)}
cache = {}
def C(f, n, cm=.2, **kw):
    key = (f, n, tuple(sorted(kw.items())))
    if key not in cache: cache[key] = np.array([stat(CD[k], A0[f], n, **kw) for k in NAMES])
    N = np.load(f"{MOD}/null_{f}_{n:g}.npz"); a, b = OFFS[kw.get('rc', 100.)]
    m = (cache[key] - a * N["off"][0]).mean(0); e = np.sqrt(((b * N["sd"][0])**2).sum(0) / 144 + cm**2)
    return np.maximum(m / e, 0)**2
def Hlaw(f):
    m = np.array([0.] + [float(k) for k in S_[f]]); return m, np.array([0.] + [1 / v['s']**2 for v in S_[f].values()])
def Hb(f):
    v = np.array(OB[f]['DS']); return H0[f][0], v - v.min()
def pal(al):
    a = K.AL; K.AL = al; o = pairs_table(); K.AL = a; return o
def edge0(f, n):
    """equal mu of a standing galaxy clock whose depth is counted from R_3 (as row C counts it from the edge), matched in extra pull at R_3/2 of 1e11"""
    a0 = A0[f]; M = 1e11; R = R3(M); p = np.geomspace(2e5, 5e8, 30); ex = []; r = np.geomspace(R / 300, R, 900)
    for P in p:
        F = np.full(len(r), G * M)
        for _ in range(80):
            g = law(F / r**2, a0); w = np.concatenate([[0], np.cumsum(.5 * (g[1:] + g[:-1]) * np.diff(r))]); d = w[-1] - w
            q = 4 * np.pi * G * RHO * (d / P)**n * r * r
            new = G * M + np.concatenate([[0], np.cumsum(.5 * (q[1:] + q[:-1]) * np.diff(r))]); F = .5 * (F + np.minimum(new, 1e3 * G * M))
        ex.append(np.interp(R / 2, r, law(F / r**2, a0)) / law(G * M / (R / 2)**2, a0) - 1)
    q = np.geomspace(.3, 18, 60); s = extra_pull(M, np.full(60, a0), np.ones(60), P_of(q), np.array([.5]))[0]
    k = np.isfinite(s) & (s > 0) & (s < 50); s, q = s[k], q[k]; o = np.argsort(s)
    return np.exp(np.interp(np.interp(lnP, np.log(p), np.log(np.maximum(ex, 1e-12))), np.log(s[o]), np.log(q[o])))
def run(lab, C_kw={}, H=None, Hs=1., T=None, Ts=1., zero=False, step=False):
    for f in FT:
        o = []
        for n in NN:
            c = C(f, n, **C_kw); h = read(H(f) if H else H0[f], E0[f, n] if zero else Z[f"{f}|{n}|half"]) * Hs
            t = (T or T0)[f]; mp = Z[f"{f}|{n}|four"]; p = read(t, mp)
            if step: p = np.where(mp > 3.5, np.interp(mp, [6.3, 10], t[1][-2:]), p)
            p = p * Ts; s = c + h + p; j = int(np.argmin(s)); o.append((s[j]**.5, dof(s[j], 2), dof(s[j], 3), mu_of(PG[j]), c[j], h[j], p[j]))
        u = o[0]
        print(f"{lab:62s} {f[:3]} n=1 X {u[0]:.2f} (2dof {u[1]:.2f}, 3dof {u[2]:.2f}; mu {u[3]:.2f}; C {u[4]:.1f} H {u[5]:.1f} P {u[6]:.1f}) | n 1.25 1.5 2 3: " + " ".join(f"{v[0]:.2f}" for v in o[1:]), flush=True)
E0 = {(f, n): edge0(f, n) for f in FT for n in NN}
run("as counted, reviewer's own cluster statistic")
run("OPR6B curves", H=Hb)
run("galaxy depth counted from R_3, as in clusters", zero=True)
run("  same, no answer outside: pairs held at mu 0", zero=True, T={f: (np.array([0, 10.]), np.array([T0[f][1][0]] * 2)) for f in FT})
run("curves moved to match the law exactly (A = 0)", H=Hlaw)
run("pairs: value at 6.3 used everywhere above 3.5", step=True)
run("pairs weigh 1.0", T=pal(1.0)); run("pairs weigh 1.2 (fresh sky)", T=pal(1.2))
run("no demand outside the edge (E = 0)", dict(useE=False))
for r in (50., 150., 200.): run(f"core radius {r:.0f}", dict(rc=r))
run("stars twice", dict(stars=2.)); run("core total mass -20%", dict(low=.8)); run("core total mass -30%", dict(low=.7))
run("without pairs", Ts=0.); run("without curves", Hs=0.)
run("stack 1: common .3, core -20%", dict(cm=.3, low=.8))
run("stack 2: common .3, curves and pairs /1.56", dict(cm=.3), Hs=1 / 1.56, Ts=1 / 1.56)
run("stack 3: stack 2 and core -20%", dict(cm=.3, low=.8), Hs=1 / 1.56, Ts=1 / 1.56)
run("stack 4: common .3, core radius 150", dict(cm=.3, rc=150.))
run("stack 5: common .3, core radius 200", dict(cm=.3, rc=200.))
run("stack 6: core 150, OPR6B, pairs weigh 1.0", dict(rc=150.), H=Hb, T=pal(1.0))
