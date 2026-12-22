#!/usr/bin/env python3
"""CLD06 pieces 5 and 6: (a) what HSC's cosmic-shear redshift shifts (+0.115 at 0.9 to 1.2, +0.192 above 1.2) do to the cluster signal of the eRASS1-HSC source selection; (b) what the same-lens-galaxy slopes
(arXiv 2506.21677 v2, read once, numbers copied) say about HSC over KiDS at cluster redshifts.
    python3 -I cld06_dz.py -> dz.json, dz.out     Parent n(z) of both surveys recalled, not on disk: tomographic densities only.   kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import json, math, os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq, least_squares
from scipy.special import erf
HERE = os.path.dirname(os.path.abspath(__file__)); L = []; R = {}
def P(s=""): print(s, flush=True); L.append(s)
z = np.arange(.005, 4, .01); E = np.sqrt(.3 * (1 + z) ** 3 + .7); chi = np.cumsum(1 / E) * .01 - .5 * .01 / E; X = lambda a: np.interp(a, z, chi)                       # comoving distance in c/H0, flat 0.3
def smail(edges, dens):
    f = lambda q, x: math.exp(q[0]) * x ** 2 * np.exp(-(x / math.exp(q[1])) ** math.exp(q[2])); g = lambda q: [np.trapz(f(q, u := np.linspace(a, b, 60)), u) for a, b in zip(edges[:-1], edges[1:])]
    s = least_squares(lambda q: (np.array(g(q)) - dens) / dens, [3, math.log(.5), math.log(1.2)]); return f(s.x, z), g(s.x)
nH, gH = smail((.3, .6, .9, 1.2, 1.5), np.array([3.77, 5.07, 4.00, 2.12])); nK, gK = smail((.1, .3, .5, .7, .9, 1.2), np.array([.62, 1.18, 1.85, 1.26, 1.31]))
P("CLD06 pieces 5 and 6. kappa = 1/2, 5.41 and L* FITTED; adopts nothing"); P("source counts per arcmin^2 returned by the smooth curves: HSC " + " ".join(f"{q:.2f}" for q in gH) + f" (total {nH.sum() * .01:.1f}); KiDS " + " ".join(f"{q:.2f}" for q in gK) + f" (total {nK.sum() * .01:.1f})")
def hsc(zl, s=.05, shift=(.115, .192), top=9., cut=.1):
    """density selected, effective source redshift, and <1/Sigma_crit>(true) over <1/Sigma_crit>(assumed) with weights <1/Sigma_crit>(assumed)^2"""
    ok = (z * (1 - 2.054 * s) - 2.054 * s > zl + cut); a, w = z[ok], nH[ok]; k = np.linspace(-3, 3, 41); g = np.exp(-k ** 2 / 2); g /= g.sum(); d = np.where((a > .9) & (a <= 1.2), shift[0], np.where((a > 1.2) & (a <= top), shift[1], 0.)); b = lambda zz: np.maximum(0, 1 - X(zl) / X(zz))
    zz = a[:, None] + s * (1 + a[:, None]) * k; use = (b(np.maximum(zz, .01)) * g).sum(1); tru = (b(np.maximum(zz + d[:, None], .01)) * g).sum(1); W = w * use ** 2; return w.sum() * .01, (W * a).sum() / W.sum(), (W * tru / use).sum() / W.sum()
def kids(zl): ok = (z > zl + .2) & (z <= 1.2); b = np.maximum(0, 1 - X(zl) / X(z)); W = nK * b ** 2 * ok; return (nK * ok).sum() * .01, (W * z).sum() / W.sum()
P("\nlens z   HSC sources per arcmin^2   effective source z HSC / KiDS   HSC signal over true, dex: central (errors of the two shifts)   scatter 0.04 / 0.07   no shift above 1.5   stricter cut that returns the paper's density"); R["dz"] = {}
for zl in (.1, .15, .2, .25, .3, .35, .4, .5, .6, .8):
    n, ze, b = hsc(zl); e = math.hypot(*[math.log10(hsc(zl, shift=q)[2]) - math.log10(b) for q in ((.170, .192), (.115, .280))]); nk, zk = kids(zl) if zl < .85 else (0, 0); br = [math.log10(hsc(zl, s=q)[2]) for q in (.04, .07)] + [math.log10(hsc(zl, top=1.5)[2])]; lb = math.log10(b); want = 11 - 9.5 * (zl - .1) / .7; cu = brentq(lambda q: hsc(zl, cut=q)[0] - want, -.05, 1.5); br.append(math.log10(hsc(zl, cut=cu)[2])); R["dz"][zl] = dict(n=n, zH=ze, zK=zk, s=lb, e=max(e, max(abs(x - lb) for x in br)), br=br); P(f"  {zl:.2f}     {n:5.1f}                      {ze:.2f} / {zk:.2f}                      {lb:+.4f} (+- {e:.4f})                                       {br[0]:+.4f} / {br[1]:+.4f}      {br[2]:+.4f}               {br[3]:+.4f} (density {want:.1f}, cut z_l + {cu:.2f})")
P("  density check FAILS as planned: 15.8 at lens z 0.1 and 4.2 at 0.8 against about 11 and 1.5 in the paper's figure (their redshift curves are broader than 0.05). The last column makes the cut stricter until the density fits; the spread is in the error")
SL = {"0.2-0.3": (.121, .062, .077), "0.3-0.4": (.152, .056, .052), "0.4-0.6": (.235, .071, None)}; mid = {"0.2-0.3": .25, "0.3-0.4": .35, "0.4-0.6": .5}; P("\nsame lens galaxies: amplitude slope with source redshift x difference of effective source redshift, dex of HSC over KiDS"); R["same"] = {}; vv = []
for k, (s, e, x) in SL.items():
    q = min(R["dz"], key=lambda a: abs(a - mid[k])); D = R["dz"][q]["zH"] - R["dz"][q]["zK"]; c = s * D; sl = e * D; xs = 0 if x is None else x * math.sqrt(2 / 3); er = math.hypot(sl, xs); R["same"][k] = [math.log10(1 + c), er / math.log(10) / (1 + c)]; P(f"  lens z {k}: difference {D:+.2f}, HSC / KiDS - 1 = {c:+.3f} +- {sl:.3f} (slope) +- {xs:.3f} (scatter between source bins) = {R['same'][k][0]:+.4f} +- {R['same'][k][1]:.4f} dex")
    if x is not None: vv.append(R["same"][k])
v = np.array(vv); w = 1 / v[:, 1] ** 2; m = float((w * v[:, 0]).sum() / w.sum()); s = float(1 / math.sqrt(w.sum())); sc = float(np.mean([(.077, .052)[i] for i in (0, 1)]) * math.sqrt(2 / 3) / math.log(10)); R["same"]["use"] = [m, max(s, sc)]; R["same"]["formal"] = [m, s]
P(f"  used (lens z 0.2 to 0.4): {m:+.4f} +- {max(s, sc):.4f} dex (formal {s:.4f}; the source bins are the same in both slices, so their scatter does not average down). It bounds a scale common to all lenses; it says nothing on errors that only clusters make")
json.dump(R, open(os.path.join(HERE, "dz.json"), "w"), indent=1); open(os.path.join(HERE, "dz.out"), "w").write("\n".join(L) + "\n")
