#!/usr/bin/env python3
"""GAP1 post hoc (written AFTER the graded numbers were seen; sets no word). python3 -B gap1_posthoc.py [wide] -> gap1_posthoc[_wide].out
1 ring data per bin. 2 Linear amplitude A (signal over the law's at N = 1), whose error cannot collapse at a grid edge. 3 One constant N for all bins, and a line in log M. 4 Lenses common to both samples. Adopts nothing."""
import os, sys, io, contextlib; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); FI = "filled" in sys.argv; W = "wide" in sys.argv or FI; src = open(os.path.join(HERE, "gap1_grade.py")).read(); src = src[:src.index("# ---- known answers and twins")]; g = {"__file__": os.path.join(HERE, "gap1_grade.py")}
sys.argv = ["x"] + (["filled"] if FI else ["wide"] if W else []); exec(compile(src, "gap1_grade", "exec"), g); import numpy as np
from scipy.stats import chi2 as C2
Samp, bins, mid, LN, NP, MB, PAIRS, matched, A0 = (g[k] for k in ("Samp", "bins", "mid", "LN", "NP", "MB", "PAIRS", "matched", "A0")); L = []
def P(s): print(s, flush=True); L.append(s)
i1 = int(np.argmin(np.abs(LN)))
def amp(s, ft, cut=1000.):
    m = s.model(ft, cut)[:, i1]; Ci = np.linalg.inv(s.C); a = np.einsum("pi,ij,pj->p", m, Ci, s.d) / np.einsum("pi,ij,pj->p", m, Ci, m); return a
je = lambda j: float(np.sqrt((NP - 1) / NP * np.sum((j - j.mean()) ** 2)))
P(f"sample {'WIDE with the blank star masses put back' if FI else 'WIDE' if W else 'DESI'}")
for i, b in enumerate(bins):
    if b.sum() < 40: continue
    s = Samp(b); a = amp(s, "canonical"); P(f"  {MB[i]}-{MB[i + 1]}: signal {np.round(s.d[0], 1)} +- {np.round(np.sqrt(np.diag(s.C)), 1)}, law at N 1 {np.round(s.model('canonical')[0][i1], 1)} Msun/pc^2 -> A {a[0]:.2f} +- {je(a[1:]):.2f}")
    o = Samp(b, R=[(9, 10), (10, 11), (11, 12)]); P(f"       outer rings 250-400, 400-630, 630-1000 kpc: {np.round(o.d[0], 1)} +- {np.round(np.sqrt(np.diag(o.C)), 1)}")
for ft in A0:
    P(f"[{ft}] pairs on the linear amplitude")
    for nm, a_, b_ in PAIRS:
        wa, wb = matched(a_, b_); x, y = amp(Samp(a_, wa), ft), amp(Samp(b_, wb), ft); d = x - y; P(f"  {nm}: n {int(a_.sum())} / {int(b_.sum())}: A {x[0]:.2f} +- {je(x[1:]):.2f} against {y[0]:.2f} +- {je(y[1:]):.2f}, difference {d[0]:.2f} +- {je(d[1:]):.2f} = {d[0] / je(d[1:]):.1f} sigma")
    ss = [Samp(b) for b in bins if b.sum() >= 40]; x = np.array([np.median(mid[b]) for b in bins if b.sum() >= 40]) - 11.2; M = [s.model(ft)[0] for s in ss]; Ci = [np.linalg.inv(s.C) * (NP - 5) / (NP - 1) for s in ss]; c = np.array([np.einsum("ni,ij,nj->n", s.d[0] - m, q, s.d[0] - m) for s, m, q in zip(ss, M, Ci)]); t = c.sum(0); k = t.argmin(); rg = LN[t <= t[k] + 1]
    sl = np.arange(-1, 3.01, .02); T = np.array([[sum(np.interp(a0 + q * xx, LN, cc) for xx, cc in zip(x, c)) for a0 in np.arange(0, 1.5, .01)] for q in sl]); u = T.min(1); n = 3 * len(ss)
    P(f"[{ft}] one N for all bins: {10 ** LN[k]:.2f} [{10 ** rg[0]:.2f}, {10 ** rg[-1]:.2f}], chi2 {t[k]:.1f} / {n - 1} (p {C2.sf(t[k], n - 1):.2f}); N = M^slope: slope {sl[u.argmin()]:+.2f} [{sl[u <= u.min() + 1][0]:+.2f}, {sl[u <= u.min() + 1][-1]:+.2f}], chi2 {u.min():.1f}, better than constant by {t[k] - u.min():.1f}")
    st = []
    for e in range(1, len(ss)): lo, hi = c[:e].sum(0), c[e:].sum(0); st.append((lo.min() + hi.min(), MB[e], 10 ** LN[lo.argmin()], 10 ** LN[hi.argmin()]))
    st = min(st); P(f"[{ft}] best single step: at log M* {st[1]}, N {st[2]:.2f} below and {st[3]:.2f} above, chi2 {st[0]:.1f}, better than constant by {t[k] - st[0]:.1f} (two more numbers fitted)")
if FI:
    red = g["ur"] > 2.2                                           # one colour cut at every mass (g["red"] changes its cut at 11.3 and would mix the two when masses are shifted)
    for ft in A0:
        for sh in (0., .1, .2, .3):                               # blue star masses lowered by sh: the law's prediction and the matching both move
            m2 = np.where(red, mid, mid - sh); g["mid"] = m2; ok = (m2 >= 10.6) & (m2 < 11.3); a_, b_ = red & ok, ~red & ok; wa, wb = matched(a_, b_); x, y = amp(Samp(a_, wa, mass=m2), ft), amp(Samp(b_, wb, mass=m2), ft); d = x - y; P(f"[{ft}] blue star masses lowered by {sh} dex: red {x[0]:.2f}, blue {y[0]:.2f}, {d[0] / je(d[1:]):.1f} sigma"); g["mid"] = mid
        for lo, hi in ((10.6, 10.9), (10.9, 11.1), (11.1, 11.3)):
            ok = (mid >= lo) & (mid < hi); wa, wb = matched(red & ok, ~red & ok); f1, f2 = Samp(red & ok, wa).fit(ft), Samp(~red & ok, wb).fit(ft); P(f"[{ft}] {lo}-{hi}: N red {10 ** f1['logN']:.2f} [{10 ** f1['lo']:.2f}, {10 ** f1['hi']:.2f}] (n {int((red & ok).sum())}), blue {10 ** f2['logN']:.2f} [{10 ** f2['lo']:.2f}, {10 ** f2['hi']:.2f}] (n {int((~red & ok).sum())})")
open(os.path.join(HERE, f"gap1_posthoc{'_filled' if FI else '_wide' if W else ''}.out"), "w").write("\n".join(L) + "\nPost hoc: sets no word. kappa = 1/2 FITTED.\n")
