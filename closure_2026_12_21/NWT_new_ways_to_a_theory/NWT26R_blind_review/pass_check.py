#!/usr/bin/env python3
"""NWT26R: pass table redone with the reviewer's own lambda growth, and with other definitions. Uses NWT26's static and growth functions (rerun identical).
Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(HERE, "..", "NWT26_shrinking_reach", "nwt26.py")).read()
a, b = src.index('P("\\n== 0. Controls")'), src.index('P("\\n== 1. Static limits'); pre = src[:a]
ns = {"__file__": os.path.join(HERE, "x.py"), "__name__": "x"}; exec(compile(pre, "nwt26-part", "exec"), ns)
np, brentq = ns["np"], ns["brentq"]; MS, A0, En, ratio, grow, mroot, FOOT = [ns[q] for q in ("MS", "A0", "En", "ratio", "grow", "mroot", "FOOT")]
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
OWN = {(0.05, "z2"): .00636, (0.05, "z0"): .00709, (0.2, "z2"): .00559, (0.2, "z0"): .00632}     # blind_check.out, fixed curvature
STO = {k: .014 for k in OWN}; ZERO = {k: 0. for k in OWN}
def ex(a0, xi, n, sh, fac=1.0): return float(np.max([np.asarray(grow(a0, k, xi, n, fac=fac)[z][0]) - 1 + s for (k, z), s in sh.items()]))
def lim(M, R, a0, cut): return mroot(lambda l: float(ratio(M * MS, 10 ** l, a0, R)[0]) - cut, 1, 13)
def gas(a0, xi, n): r = grow(a0, 3.0, xi, n); return max(float(r[z][1]) - 1 for z in ("z4.2", "z3", "z2.2"))
def window(f, n, sh, cut=.9, zl=.2, R=1.0, cutd=None, line=.02):
    a0 = A0[f]; hi_l = LIM[(f, R, cut)] / En(zl, n); hi_d = LIM[(f, .01, cutd or cut)] / En(2.5, n); hi = min(hi_l, hi_d)
    g = mroot(lambda l: ex(a0, 10 ** l, n, sh) - line, 1, 9); s = mroot(lambda l: gas(a0, 10 ** l, n) - .05, -3, 9); return max(g, s), hi, "lenses" if hi_l < hi_d else "discs"
LIM = {}
for f in FOOT:
    for R, M in ((1.0, 1e11), (0.75, 1e11), (0.5, 1e11), (.01, 1e10)):
        for c in (.95, .9, .8): LIM[(f, R, c)] = lim(M, R, A0[f], c)
P("== Windows in xi for tests 1 to 4 (low edge: growth or gas; high edge: lenses or discs). Width = high/low - 1, per cent; negative = shut")
for nm, sh in (("stored 1.4", STO), ("own value, per k and z", OWN)):
    for f in FOOT:
        r = []
        for n in (4, 6, 8, 10, 12): lo, hi, w = window(f, n, sh); r.append(f"n {n}: {lo:.3g} to {hi:.3g} ({100*(hi/lo-1):+.0f}, top {w})")
        P(f"[{f}] {nm}: " + "; ".join(r))
P("\n== Same with other definitions, own value: open powers and width in per cent")
for nm, kw in (("frozen", {}), ("5 per cent loss", dict(cut=.95)), ("20 per cent loss", dict(cut=.8)), ("lens z 0.1", dict(zl=.1)), ("lens z 0.3", dict(zl=.3)), ("lens z 0.4", dict(zl=.4)), ("reach 0.75 Mpc", dict(R=.75)), ("reach 0.5 Mpc", dict(R=.5)), ("growth line 1 per cent", dict(line=.01)), ("growth line 1.5", dict(line=.015))):
    for f in FOOT:
        r = []
        for n in (4, 6, 8, 10, 12): lo, hi, w = window(f, n, OWN, **kw); r.append(f"n {n} {100*(hi/lo-1):+.0f}")
        P(f"[{f}] {nm}: " + ", ".join(r))
P("\n== Cosmic eta mixes with K (left out of the lane's growth equation): mass term lowered by H^2 E^0 (n^2 Oc^2 + 3 Om n Oc)/(2 lambda) at each time; upper bound, inertia of eta (opposite sign) left out")
for f in FOOT:
    for n in (6, 8, 10, 12):
        xi = min(LIM[(f, 1.0, .9)] / En(.2, n), LIM[(f, .01, .9)] / En(2.5, n)); oc = .2659; d = (n * n * oc ** 2 + 3 * .315 * n * oc) / 2 / 9.2e-4 / 4.5
        P(f"[{f}] n {n}: relative drop of the mass term today {d/xi:.3f}; growth with xi lowered by that at all times {100*ex(A0[f], xi*(1-d/xi), n, OWN):.2f} per cent, as in the lane {100*ex(A0[f], xi, n, OWN):.2f}")
open(os.path.join(HERE, "pass_check.out"), "w").write("\n".join(OUT) + "\n")
