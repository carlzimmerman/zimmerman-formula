#!/usr/bin/env python3
"""Audit of OVL1 light: the lane's own fit() with (a) a finer angular transform and (b) kinder variations of R and of the matter power. chi^2 differences against Newton's web with the SAME freedom.
   python3 -W ignore -B light_kind.py      prints only"""
import os, sys, math
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.join(HERE, ".."); FN = os.path.join(LANE, "ovl1_light.py"); sys.argv = ["x"]
src = open(FN).read(); g = {"__file__": FN, "__name__": "lib"}; exec(compile(src[:src.index('P("\\n== 1. Known answers")')], FN, "exec"), g)
import numpy as np
from scipy.special import jv
from scipy.optimize import minimize
KK, Z, KEEP, DAT, COV, MU, S8, model, pmat, fit = (g[k] for k in ("KK", "Z", "KEEP", "DAT", "COV", "MU", "S8", "model", "pmat", "fit")); one = np.ones_like(KK); IS, IA = g["IS"], g["IA"]
def show(t, a): print(f"{t}: chi^2 {a['chi2']:.1f}, sigma8 {a['sigma8']:.3f}, log T {a['logT']:.2f}, alignment {a['A']:.2f}, largest shift {a['shift']:.1f}", flush=True)
# (a) finer transform: linear steps in l, 30 per e-fold below, never more than 0.15 / theta apart
LN, EDGE = g["LN"], g["EDGE"]; HP0, HM0 = g["HP"].copy(), g["HM"].copy()
def hank(nu):
    H = []
    for lo, hi in zip(EDGE[:-1], EDGE[1:]):
        th = np.linspace(lo, hi, 40) * math.pi / 10800; w = th / th.sum(); st = 0.15 / th[-1]; l = [1.0]
        while l[-1] < 1e5: l.append(l[-1] + min(st, l[-1] / 200))
        l = np.minimum(np.array(l), 1e5); dl = np.gradient(l); tap = np.where(l < 5e4, 1, 0.5 * (1 + np.cos(np.pi * (l - 5e4) / 5e4))); K = np.zeros(len(l))
        for a, b in zip(th, w): K += b * jv(nu, l * a)
        p = np.interp(np.log(l), np.log(LN), np.arange(len(LN))); i = np.minimum(p.astype(int), len(LN) - 2); q = K * l * dl / (2 * math.pi) * tap; H.append(np.bincount(i, q * (1 - p + i) * (LN[i] / l) ** 2, len(LN)) + np.bincount(i + 1, q * (p - i) * (LN[i + 1] / l) ** 2, len(LN)))
    return np.array(H)
R1 = g["Rgrid"]("first", "canonical"); Ra = g["Rgrid"]("first", "alt"); err = np.sqrt(np.diag(COV)); HP1, HM1 = hank(0), hank(4)
for t, R in (("R = 1", one), ("R first canonical", R1)):
    a = model(MU, .5, pmat(S8, 7.8), R); g["HP"], g["HM"] = HP1, HM1; b = model(MU, .5, pmat(S8, 7.8), R); g["HP"], g["HM"] = HP0, HM0; print(f"{t}: finer transform over the lane's, xi+ mean by angle " + ", ".join(f"{(b / a)[(IS == 0) & (IA == i)].mean():.3f}" for i in range(9)) + "; xi- " + ", ".join(f"{(b / a)[(IS == 1) & (IA == i)].mean():.3f}" for i in range(9)) + f"; largest change {np.abs((b - a) / err)[KEEP].max():.3f} errors")
b0 = fit(one); f1 = fit(R1); show("lane, R = 1, tied", b0); show("lane, first canonical, tied", f1); g["HP"], g["HM"] = HP1, HM1; b1 = fit(one); q = fit(R1); print(f"finer transform everywhere: d {q['chi2'] - b1['chi2']:+.1f} (lane {f1['chi2'] - b0['chi2']:+.1f})", flush=True); g["HP"], g["HM"] = HP0, HM0
pr = ((f1["sigma8"] - S8) / .02) ** 2; print(f"of the lane's d, the amplitude prior alone is {pr:.1f}; the data {f1['chi2'] - pr - b0['chi2'] + ((b0['sigma8'] - S8) / .02) ** 2:+.1f}")
bf = fit(one, free=True); print(f"amplitude free: canonical {fit(R1, free=True)['chi2'] - bf['chi2']:+.1f}")
# (b) kinder R
zz = np.broadcast_to(Z, KK.shape)
VAR = [("R = 1 above k 0.5", lambda R: np.where(KK > .5, 1, R)), ("R = 1 above k 0.3", lambda R: np.where(KK > .3, 1, R)), ("R = 1 below k 0.5", lambda R: np.where(KK < .5, 1, R)), ("R only below z 0.3", lambda R: np.where(zz > .3, 1, R)), ("R only below z 0.2", lambda R: np.where(zz > .2, 1, R)), ("a quarter of the extra", lambda R: 1 + (R - 1) / 4), ("a tenth of the extra", lambda R: 1 + (R - 1) / 10), ("R = 1 above k 0.5 and above z 0.3", lambda R: np.where((KK > .5) | (zz > .3), 1, R))]
for t, v in VAR:
    out = []
    for f, R in (("canonical", R1), ("alt", Ra)): a, b = fit(v(R)), fit(v(R), free=True); out.append(f"[{f}] tied {a['chi2'] - b0['chi2']:+.1f} (sigma8 {a['sigma8']:.3f}), free {b['chi2'] - bf['chi2']:+.1f} (sigma8 {b['sigma8']:.3f})")
    print(f"{t}: " + "; ".join(out), flush=True)
# (c) freer matter power: feedback beyond the survey's range (a suppression 1 - s k^2/(k^2 + k1^2), 0 <= s <= 0.9, k1 0.3 to 10) and a free tilt of the spectrum
CI = np.linalg.inv(COV[np.ix_(KEEP, KEEP)])
def ffit(R, free, sup=True, tilt=False):
    def f(x):
        Pm = pmat(x[8], x[7]) * ((1 - x[9] * KK ** 2 / (KK ** 2 + math.exp(2 * x[10]))) if sup else 1) * ((np.clip(KK, 1e-3, 50) / .2) ** x[11] if tilt else 1); r = (DAT - model(x[:6], x[6], Pm, R))[KEEP]; return float(r @ CI @ r) + float(((x[:6] - MU) ** 2).sum()) + (0 if free else ((x[8] - S8) / .02) ** 2)
    bd = [(m - 5, m + 5) for m in MU] + [(-6, 6), (7.3, 8.3), (.4, 1.1), (0, .9), (math.log(.3), math.log(10)), (-.6, .6)]; best = None
    for s0, u in ((S8, .3), (.6, .6), (.6, .05)):
        r = minimize(f, np.r_[MU, .5, 7.8, s0, u, 0., 0.], method="L-BFGS-B", bounds=bd, options=dict(maxiter=500, maxfun=40000, ftol=1e-10)); best = r if best is None or r.fun < best.fun else best
    return best
for t, kw in (("feedback of any strength, amplitude tied", dict(free=False)), ("feedback of any strength, amplitude free", dict(free=True)), ("feedback of any strength, amplitude and tilt free", dict(free=True, tilt=True))):
    n0 = ffit(one, **kw); out = []
    for f, R in (("canonical", R1), ("alt", Ra)): r = ffit(R, **kw); out.append(f"[{f}] {r.fun - n0.fun:+.1f} (sigma8 {r.x[8]:.3f}, suppression {r.x[9]:.2f} beyond k {math.exp(r.x[10]):.2f}, tilt {r.x[11]:+.2f}, alignment {r.x[6]:.2f})")
    print(f"{t}: Newton's web {n0.fun:.1f}; " + "; ".join(out), flush=True)
