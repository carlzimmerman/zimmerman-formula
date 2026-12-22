#!/usr/bin/env python3
"""CLD04 sections 3, 4 and 5 of PLAN.md: which treatment of the neighbours is closer to simulated haloes; how much is counted twice, form B beside the rival's halo; what neighbours do to a fitted halo mass.
    python3 -I cld04_zone.py   -> zone.json, cld04_zone.out      kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import json, math, os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from scipy.optimize import brentq, least_squares
from colossus.halo import profile_nfw, profile_composite, concentration, mass_defs
HERE = os.path.dirname(os.path.abspath(__file__)); SCR = os.environ.get("CLD04_SCRATCH", "/tmp/cld04"); sys.path.insert(0, HERE); import cld04_term as CT; sys.path.pop(0); OUT = []; RES = {}; tz = np.trapz; FG = .9 * .157
def P(s=""): print(s, flush=True); OUT.append(s)
G = np.geomspace(1e-3, 100., 3000); B1 = np.geomspace(.5, 1.4, 10); B2 = np.geomspace(1.42, 3.05, 10)
def dsig(rho, R):
    """Delta Sigma [M_sun / pc^2] of a density profile on the grid G (own projection: mass in the cylinder minus the local column)"""
    dM = .5 * (rho[1:] + rho[:-1]) * 4 / 3 * math.pi * np.diff(G ** 3); rm = np.sqrt(G[1:] * G[:-1]); M0 = rho[0] * 4 / 3 * math.pi * G[0] ** 3; o = []
    for x in np.atleast_1d(R): l = np.geomspace(1e-4, 100., 3000); S = 2 * tz(np.interp(np.sqrt(x * x + l * l), G, rho, right=0) * l, np.log(l)); cyl = M0 + (dM * np.where(rm > x, 1 - np.sqrt(np.maximum(1 - (x / np.maximum(rm, x)) ** 2, 0)), 1)).sum(); o.append((cyl / (math.pi * x * x) - S) / 1e12)
    return np.array(o)
def cum(rho): return rho[0] * 4 / 3 * math.pi * G[0] ** 3 + np.r_[0, np.cumsum(.5 * (rho[1:] + rho[:-1]) * 4 / 3 * math.pi * np.diff(G ** 3))]
h = .672; T = CT.Term(h); T7 = {}
def nfw(M2m, z, t=T, c=None): t.use(); Mh = M2m * t.h; c = concentration.concentration(Mh, "200m", z, model="diemer19") if c is None else c; return profile_nfw.NFWProfile(M=Mh, c=c, z=z, mdef="200m").density(G * 1e3 * t.h) * t.h ** 2 * 1e9, c
def ref(M2m, z, norm=1., slope=1.5, outer="pl"):
    """Diemer and Kravtsov 2014 with outer term; the input mass is scaled until everything inside R200m weighs M2m, as a mass measured in a simulation does. Mean density taken off at the end."""
    T.use(); _, c = nfw(M2m, z); b = T.b(M2m, z)
    def tot(Min):
        if outer == "pl": return profile_composite.compositeProfile("dk14", outer_names=["mean", "pl"], M=Min * h, c=c, z=z, mdef="200m", norm=norm, slope=slope).density(G * 1e3 * h) * h ** 2 * 1e9
        return profile_composite.compositeProfile("dk14", outer_names=["mean"], M=Min * h, c=c, z=z, mdef="200m").density(G * 1e3 * h) * h ** 2 * 1e9 + T.rhom(z) * b * T.xi(G, z)
    f = lambda l: math.log(T.m200m(G, cum(tot(M2m * math.exp(l))), z)[0] / M2m); return tot(M2m * math.exp(brentq(f, -.6, .3, xtol=1e-4))) - T.rhom(z)
band = lambda d, B: float(np.mean(d)); lr = lambda a, b: math.log10(a / b)
K = np.load(os.path.join(SCR, "kids_base.sum.npz")); H = json.load(open(os.path.join(HERE, "hsc_0.672.json")))["clusters"]; CASES = [(f"KiDS gas third {t + 1}", float(np.median(K["lgM200m"][0][K["T3M"] == t])), float(np.median(K["z"][0][K["T3M"] == t])), t) for t in range(3)]
for lab, lo, hi in (("HSC z1", .1, .2), ("HSC z2", .2, .4), ("HSC z3", .4, 9)): v = [q for q in H.values() if lo < q["z"] <= hi]; CASES.append((lab, float(np.median([q["lgM200m"] for q in v])), float(np.median([q["z"] for q in v])), None))
# ---------------- section 3
P("3. Which treatment is closer to simulated haloes? Band Delta Sigma over the reference (Diemer and Kravtsov 2014 + outer power law, same mass inside R200m), dex. Outer band 1.42-3.05 Mpc | inner band 0.5-1.4 Mpc")
P(f"{'case':18s} lgM200m  z     halo alone        sum (rival)       exclusion (max)   |  the reference moved: norm 0.7, 1.5, slope 1.3, 1.7, bias x correlation (outer band, dex)"); S3 = {}
for lab, lm, z, t in CASES:
    M = 10 ** lm; n, c = nfw(M, z); b = T.b(M, z); r0 = ref(M, z); ex = np.maximum(n, T.lin(G, z, b)) - T.rhom(z); o = {}
    for B, bn in ((B2, "out"), (B1, "in")): d0 = band(dsig(r0, B), B); a = band(dsig(n, B), B); tm = band(T.ds(B, z, b), B); e = band(dsig(ex, B), B); o[bn] = [lr(a, d0), lr(a + tm, d0), lr(e, d0), a, tm, e - a, d0]
    o["sweeps"] = [lr(band(dsig(ref(M, z, *k), B2), B2), o["out"][6]) for k in ((.7, 1.5), (1.5, 1.5), (1., 1.3), (1., 1.7), (1., 1.5, "cf"))]; S3[lab] = o
    P(f"{lab:18s} {lm:.2f}  {z:.2f}   " + "   ".join(f"{o['out'][k]:+.3f} | {o['in'][k]:+.3f}" for k in range(3)) + "  |  " + " ".join(f"{x:+.3f}" for x in o["sweeps"]))
mean = [float(np.mean([abs(o["out"][k]) for o in S3.values()])) for k in range(3)]; sg = [float(np.mean([o["out"][k] for o in S3.values()])) for k in range(3)]; w = "UNDECIDED" if abs(mean[1] - mean[2]) < .01 else "SUM CLOSER" if mean[1] < mean[2] else "EXCLUSION CLOSER"
P(f"mean distance from the reference in the outer band: halo alone {mean[0]:.3f} ({sg[0]:+.3f}), sum {mean[1]:.3f} ({sg[1]:+.3f}), exclusion {mean[2]:.3f} ({sg[2]:+.3f}): {w}"); ws = []
for j in range(5): q = [np.mean([abs(o["out"][k] - o["sweeps"][j]) for o in S3.values()]) for k in (1, 2)]; ws.append("UNDECIDED" if abs(q[0] - q[1]) < .01 else "SUM CLOSER" if q[0] < q[1] else "EXCLUSION CLOSER")
P("same word with the reference moved (norm 0.7, 1.5, slope 1.3, 1.7, bias x correlation): " + "; ".join(ws)); RES["zone"] = dict(cases=S3, mean=mean, signed=sg, word=w, sweeps=ws)
# ---------------- section 4
P("\n4. Halo density over the linear expectation, rho_mean (1 + b xi), at 1.5, 2, 3, 5 R200c (medians of the KiDS gas thirds): is the same mass counted twice in both models?"); r = K["r"]; DR6 = {0: (3.668, 1.836, .684, .253), 1: (3.030, 1.769, .609, .287), 2: (2.572, 1.748, .626, .327)}; ka = []
X9 = (1.5, 2., 3., 5.)
for t in range(3):
    I = np.where(K["T3M"] == t)[0]; fb, rv, sh, shr = [], [], [], []
    for i in I[::3]:
        z, b, R2, M = float(K["z"][0, i]), float(K["b"][0, i]), float(K["R200"][0, i]), K["M"][0, i].astype(float); rho = np.gradient(M, r) / (4 * math.pi * r ** 2); lin = T.lin(r, z, b); fb.append([np.interp(x * R2, r, rho) / np.interp(x * R2, r, lin) for x in X9]); n, _ = nfw(10 ** float(K["lgM200m"][0, i]), z); L2 = T.lin(G, z, b); rv.append([np.interp(x * R2, G, n) / np.interp(x * R2, G, L2) for x in X9])
        for dens, g, out in ((rho, r, sh), (n, G, shr)): l2 = T.lin(g, z, b); u = np.where((dens < l2) & (g > .5 * R2))[0]; rx = g[u[0]] if len(u) else g[-1]; ins = T.rhom(z) * b * T.xi(G, z) * (G <= rx); out.append((band(dsig(ins, B2), B2) / band(T.ds(B2, z, b), B2), rx / R2))
    fb, rv = np.median(fb, 0), np.median(rv, 0); ka.append(max(abs(fb[1:] / np.array(DR6[t])[1:] - 1))); a, c = np.median(sh, 0), np.median(shr, 0)
    P(f"  third {t + 1}: form B " + " ".join(f"{x:.2f}" for x in fb) + "   DR6 stored " + " ".join(f"{x:.2f}" for x in DR6[t]) + "   the rival's NFW at the same mass " + " ".join(f"{x:.2f}" for x in rv) + f";  halo denser out to {a[1]:.2f} R200 (NFW {c[1]:.2f}); part of the linear term's 1.42-3.05 Mpc signal that comes from inside there: {a[0]:.2f} (NFW {c[0]:.2f})"); RES[f"ratio third {t + 1}"] = dict(formb=fb.tolist(), nfw=rv.tolist(), dr6=DR6[t], inside=[float(a[0]), float(c[0])], edge=[float(a[1]), float(c[1])])
P(f"KA3 form B's density ratios at 2, 3, 5 R200 against DR6's: largest difference {max(ka):.2f}: {'PASS' if max(ka) <= .15 else 'FAIL'}"); RES["ka3"] = float(max(ka))
# ---------------- form B's own profile beside the reference at the same M200m
P("\nform B's own profile (no neighbours) over the same reference at the same mass inside R200m, dex: outer band | inner band | density at 1.5, 2, 3, 5 R200c (ratio)")
for t in range(3):
    I = np.where(K["T3M"] == t)[0]; q = []
    for i in I[4::12]: z, R2, M = float(K["z"][0, i]), float(K["R200"][0, i]), K["M"][0, i].astype(float); rho = np.interp(G, r, np.gradient(M, r) / (4 * math.pi * r ** 2), right=0); r0 = ref(10 ** float(K["lgM200m"][0, i]), z); q.append([lr(band(dsig(rho, B2), B2), band(dsig(r0, B2), B2)), lr(band(dsig(rho, B1), B1), band(dsig(r0, B1), B1))] + [np.interp(x * R2, G, rho) / np.interp(x * R2, G, r0 + T.rhom(z)) for x in X9])
    q = np.median(q, 0); P(f"  third {t + 1}: {q[0]:+.3f} | {q[1]:+.3f} | " + " ".join(f"{x:.2f}" for x in q[2:])); RES[f"formb over reference third {t + 1}"] = q.tolist()
# ---------------- section 5
P("\n5. What neighbours in the shear do to a fitted NFW mass (M500, dex), weights as shape noise in log bins; two treatments of the added matter"); T.use()
def fitM(M5, z, lo, hi, free, conc="diemer19"):
    Mh = M5 * h; c5 = concentration.concentration(Mh, "500c", z, model=conc); p = profile_nfw.NFWProfile(M=Mh, c=c5, z=z, mdef="500c"); n = p.density(G * 1e3 * h) * h * h * 1e9; M2 = mass_defs.changeMassDefinition(Mh, c5, z, "500c", "200m")[0] / h; b = T.b(M2, z); R = np.geomspace(lo, hi, 10); w = R / R.mean(); d0 = dsig(n, R); R5 = p.RDelta(z, "500c") / 1e3 / h; o = []
    for add in (T.ds(R, z, b), dsig(np.maximum(n, T.lin(G, z, b)) - T.rhom(z), R) - d0):
        def m(x): MM = Mh * 10 ** x[0]; cc = c5 * 10 ** x[1] if free else concentration.concentration(MM, "500c", z, model=conc); q = profile_nfw.NFWProfile(M=MM, c=cc, z=z, mdef="500c"); return q, q.deltaSigma(R * 1e3 * h) * h * 1e-6
        s = least_squares(lambda x: w * (m(x)[1] - d0 - add) / d0[0], [0., 0.] if free else [0.]).x; s = s if free else [s[0], 0]; q = m(s)[0]; o.append((float(s[0]), math.log10(q.enclosedMass(R5 * 1e3 * h) / p.enclosedMass(R5 * 1e3 * h))))
    return o
RES["fits"] = {}
for lab, M5, z, lo, hi, free in (("LoCuSS (0.1-3 / h Mpc, c free)", 6e14, .23, .15, 4.3, True), ("CCCP (0.5-2 Mpc, c from relation)", 6e14, .25, .5, 2., False), ("CLASH (0.2-2 / h Mpc, c free)", 9e14, .35, .29, 2.86, True), ("SPT x HST (0.5-1.5 Mpc, c from relation)", 5e14, .8, .5, 1.5, False), ("XXL (0.3-3 / h comoving, c free)", 1e14, .30, .33, 3.3, True), ("XXL, light end", 5e13, .30, .33, 3.3, True), ("eFEDS 2e14 (0.5-3.5 / h Mpc, c from relation)", 2e14, .35, .71, 5., False), ("eFEDS 5e13", 5e13, .35, .71, 5., False), ("HSC-like stack 2e14 (check)", 2e14, .22, .5, 3.05, False)):
    o = fitM(M5, z, lo, hi, free, "diemer15" if "eFEDS" in lab else "diemer19"); RES["fits"][lab] = o; P(f"  {lab:46s} sum {o[0][1]:+.3f}   exclusion {o[1][1]:+.3f}   (mass inside the true R500)")
json.dump(RES, open(os.path.join(HERE, "zone.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "cld04_zone.out"), "w").write("\n".join(OUT) + "\n")
