"""Hostile review of TCL1: own loaders and own count. python3 -W ignore -B rev1.py. Canonical and alt never pooled."""
import os, json, math, glob
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from astropy.io import fits
H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, "../../../real_research/data"); XC = D + "/xcop"
G = 4.30092e-6; KPC = 3.0857e19; A = {"canonical": 9.3603e-11 * KPC / 1e6, "alt": 1.1312e-10 * KPC / 1e6}
S7 = "A1795 A2029 A2142 A2319 A644 A85 ZW1215".split(); S5 = "A1644 A2255 A3158 A3266 RXC1825".split()
MERG = ("MACS0416", "MACS0647", "MACS0717", "MACS1149"); J = json.load(open(XC + "/xcop_r500_ettori2019.json"))
ip = lambda x, r, y: math.exp(np.interp(math.log(x), np.log(r), np.log(y)))
def stars(n, r):
    t = fits.open(f"{XC}/{n}/{n}_mstar.fits")[2].data; m = np.asarray(t["MSTAR"], float); k = m > 0; return ip(r, np.asarray(t["RADIUS"], float)[k], m[k])
def xc(r, st="max"):
    s7 = {n: stars(n, r) for n in S7}; v = list(s7.values()); b = {"max": max(v), "median": np.median(v), "min": min(v)}[st]; o = []
    for n in S7 + S5:
        h = fits.open(f"{XC}/{n}/{n}_hydro_mass.fits")[1].data; f = fits.open(f"{XC}/{n}/{n}_fgas_profile.fits")[1].data; R5 = J[n]["R500"] * 1e3
        q = np.asarray(h["RADIUS"], float); M = np.asarray(h["M_FORW"], float); e = np.asarray(h["EM_FORW"], float) / M; rg = np.asarray(f["RADIUS"], float) * R5
        o.append((ip(r, q, M), np.interp(r, q, e), ip(r, rg, np.asarray(f["MGAS"], float)), s7.get(n, b), R5))
    return np.array(o)
def cl():
    T = {}
    for l in open(D + "/clash_rar_tian2020_fig2.tsv"):
        p = l.rstrip("\n").split("\t")
        try: v = [float(x) for x in p[2:7]]
        except ValueError: continue
        if len(v) == 5 and not any(m in p[1].upper().replace(" ", "") for m in MERG): T.setdefault(p[1].strip(), []).append(v)
    return {n: np.array(sorted(v)) for n, v in T.items()}
T = cl(); a_ = lambda t, c, r: np.interp(math.log(r), np.log(t[:, 0]), t[:, c])
def clash(r): return np.array([(10 ** a_(t, 2, r) * KPC / 1e6 * r * r / G, a_(t, 4, r) * math.log(10), 10 ** a_(t, 1, r) * KPC / 1e6 * r * r / G, a_(t, 3, r) * math.log(10)) for t in T.values()])
KL = lambda b: (-b + np.sqrt(b * b + 4 * b)) / 2
def k_of(M, b, a0, r, law): K = np.maximum((M - b) * G / (a0 * r * r), .05); return np.log(K / KL(b * G / (a0 * r * r))) if law else np.log(K)
def meth(M, eM, B, eB, a0, r, law, ce, scat):
    k = k_of(M, B, a0, r, law); up = k_of(M * np.exp(eM), B, a0, r, law); dn = k_of(M * np.exp(-eM), B, a0, r, law); bp = k_of(M, B * (1 + eB), a0, r, law); own = np.sqrt(((up - dn) / 2) ** 2 + (bp - k) ** 2)
    q = np.mean(M / np.maximum(M - B, 1e10)); n = len(k); st = k.std(ddof=1) / math.sqrt(n) if scat else math.sqrt((own ** 2).sum()) / n; return k.mean(), math.hypot(st, ce * q), k, own
def run(a0, r=100., law=False, st="max", cx=.2, cc=.2, scat=False, bx=1., bc=1., sub=None):
    x = xc(r, st); x = x[:7] if sub else x; c = clash(r); B = x[:, 2] + x[:, 3]; a = meth(x[:, 0] * bx, x[:, 1], B, .3 * x[:, 3] / B, a0, r, law, cx, scat); b = meth(c[:, 0] * bc, c[:, 1], c[:, 2], c[:, 3], a0, r, law, cc, scat)
    w = np.array([a[1] ** -2, b[1] ** -2]); return a, b, (w[0] * a[0] + w[1] * b[0]) / w.sum() * math.sqrt(w.sum())
for law in (False, True):
    for f, a0 in A.items():
        print("\n==", "A1 ln K/K_law" if law else "MAIN ln K", f)
        for lab, kw in (("as frozen", {}), ("borrowed stars: median of the seven", dict(st="median")), ("borrowed stars: least of the seven", dict(st="min")), ("own errors from scatter between clusters", dict(scat=True)), ("X-COP masses +10 per cent (hydrostatic bias)", dict(bx=1.1)), ("CLASH masses -10 per cent (long axis, choice)", dict(bc=.9)), ("both of these", dict(bx=1.1, bc=.9)), ("common error 0.15 and 0.10", dict(cx=.15, cc=.10)), ("common error 0.15 both", dict(cx=.15, cc=.15)), ("common error 0.25 both", dict(cx=.25, cc=.25)), ("50 kpc", dict(r=50.)), ("200 kpc", dict(r=200.))):
            a, b, C = run(a0, law=law, **kw); print(f"{lab:46s} X-COP {a[0]:.3f} +- {a[1]:.3f} ({a[0]/a[1]:.2f}; {(a[2] > 2*a[3]).sum()}/12)  CLASH {b[0]:.3f} +- {b[1]:.3f} ({b[0]/b[1]:.2f}; {(b[2] > 2*b[3]).sum()}/16)  C {C:.2f}")
        a, b, C = run(a0, law=law); print("central value above 0:", (a[2] > 0).sum(), (b[2] > 0).sum(), " scatter", a[2].std(ddof=1).round(2), b[2].std(ddof=1).round(2))
print("\nBorrowed stars at 100 kpc over own gas:", (xc(100.)[7:, 3] / xc(100.)[7:, 2]).round(2), "seven:", (xc(100.)[:7, 3] / xc(100.)[:7, 2]).round(2))
print("CLASH last radius:", sorted(int(t[-1, 0]) for t in T.values()))
print("\nK/K_law of X-COP at own R500, common 0.2")
for f, a0 in A.items():
    k = []; q = []
    for i in range(12): R5 = xc(100.)[i, 4]; x = xc(R5)[i]; B = x[2] + x[3]; k.append(float(k_of(x[0], B, a0, R5, True))); q.append(x[0] / (x[0] - B))
    print(f, f"{np.mean(k):.3f} +- {.2*np.mean(q):.3f} = {np.mean(k)/(.2*np.mean(q)):.1f} errors;", (np.array(k) > 0).sum(), "of 12 above")
print("\nHEQ4's equation as run: flux = E/(1+E) + 0.003 E. Push needed to carry K (in a0), with and without the term:")
for K in (.9, .99, 1.0, 1.39, 1.68, 2.65, 3.21): b = 1.003 - K; E = (-b + math.sqrt(b * b + .012 * K)) / .006; print(K, f"with {E:.0f}", "without", f"{K/(1-K):.0f}" if K < 1 else "none")
print("Settled bound with the term, b = 0.1, 0.2, 0.7:", [f"{bb}: {next(K for K in np.arange(0,2,1e-4) if (K+bb)/(1+K+bb)+.003*(K+bb) <= K)/KL(bb):.3f}" for bb in (.1, .2, .7)], "times K_law")
print("\nLasting radial streams at 100 kpc: E - (K+b) = (2-s) sigma_r^2/(a0 r), P as r^-s; sigma_r in km/s for b = 0.1, s = 0 / 1:")
for f, a0 in A.items(): print(f, {K: tuple(round(math.sqrt((K/(1-K)-K-.1)*a0*100/(2-s))) for s in (0, 1)) for K in (.6, .7, .8, .9)})
print("\nSPARC, stars 0.5 and 0.7, largest (V^2 - Vbar^2)/(r a0) where above 1 by n errors:")
for f, a0 in A.items():
    c = {0: 0, 2: 0, 3: 0}; c2 = 0; N = 0
    for p in glob.glob(D + "/sparc_data/*_rotmod.dat"):
        d = np.loadtxt(p, ndmin=2); r, v, e, vg, vd, vb = d.T[:6]; N += 1; g = (v*v - np.abs(vg)*vg - .5*vd**2 - .7*vb**2) / r / a0; s = 2*v*e/r/a0
        for n in c: c[n] += bool(((g - n*s) > 1).any())
        c2 += bool((((g - 2*s) > 1) & (r > 1)).any())
    print(f, N, c, "beyond 1 kpc by 2 errors", c2)
