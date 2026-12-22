#!/usr/bin/env python3
"""BRC4 checks of the law itself (no data): a lone point gives the law; pulls equal differences of the energy; H is monotone.   nice -n 10 python3 -W ignore -B brc4_check.py [MUTATE] -> brc4_check[_MUTATE].out
MUTATE here leaves D's push out of the solved H (H = law - b): the lone point must then miss the law, exit 1. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; MU = "MUTATE" in sys.argv[1:]; sys.argv = sys.argv[:1]
from brc4_lib import *
OUT, BAD = [], []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
P(f"BRC4 checks{' MUTATE (H not solved)' if MU else ''}. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED\n\n== 1. A lone point, X = 0")
F = tab(1); P("H over the law's extra at y = 1e-6, 1e-4, 1e-2, 1, 100, 1e6: " + str((np.interp(np.log([1e-6, 1e-4, 1e-2, 1, 100, 1e6]), LY, F.K / h1)).round(3).tolist()) + ". H is not monotone: it peaks at %.3f a0 (y = %.2g), sinks to %.3f and ends at %.3f" % (F.peak[1], F.peak[0], F.peak[2], F.peak[3]))
x = np.geomspace(.3, 3e4, 60)
for f in FEET:
    for Mb in (1e8, 1e11, 1e14):
        o = Opt(sig=0, X1=0, solved=not MU); g = GK * Mb / x ** 2; w = A0[f] * (law(g / A0[f]) - g / A0[f]); q = extra(x, Matter(Mb), NONE, 0., f, o); e = np.log10((g + q["t1"] + q["p1"]) / (g + w)); check(f"lone_T1 {f} {Mb:.0e}", np.abs(e).max() < .003, f"worst {np.abs(e).max():.4f} dex of the whole pull")
        for s in (.02, .05, .16):
            o = Opt(sig=s, t1=False, X2=0, solved=not MU); y = g / A0[f]; w = A0[f] * np.maximum(law(s * y) - y, 0) * (y < ystar(s)); q = extra(x, Matter(Mb), NONE, 0., f, o); d = (q["t2"] + q["p2"] - w) / (g + w); i = y > 1.5 * ystar(s); j = y < ystar(s) / 1.5
            check(f"lone_T2 {f} {Mb:.0e} sigma {s}", np.abs(d[j]).max() < .01, f"outside the switch radius worst {np.abs(d[j]).max():.4f} of the pull; inside it, where K2 may not go below zero, leftover pull at most {(np.abs(d[y >= ystar(s) / 1.5]).max() if (y >= ystar(s) / 1.5).any() else 0):.3f} of the pull")
P("\n== 2. Pulls against differences of the energy: every shell of one kind moved by a smooth pattern, work against change of T1 + T2")
hh = halo(m200(3e10), .3, 400); gas = Matter(0., np.geomspace(3, 900, 200), 3e12 * (np.geomspace(3, 900, 200) / 920) ** 1.2); cl = halo(6e13, .1, 400)
def pat(r, c, w): return np.exp(-(np.log(r / c)) ** 2 / (2 * w * w))
import brc4_lib as B
def fine(d):                                                                   # finer ball radii for this test only
    B.R_ = np.exp(np.arange(math.log(LCUT), math.log(4e5), d)); B.DR = B.R_ * d; B.S_ = B.R_ ** 2 / F_; B.N0 = (2 * math.pi * B.S_) ** -1.5
fine(.004)
for f in FEET:
    for lab, ob, co, z in (("lens 3e10 as extended disc", Matter(0., np.geomspace(.3, 40, 200), 3e10 * (1 - np.exp(-np.geomspace(.3, 40, 200) / 6))), hh, .3), ("group", gas, cl, .1)):
        for on, o in (("T1", Opt(sig=0, X1=100)), ("T2", Opt(sig=.05, t1=False)), ("T1 with X 1", Opt(sig=0, X1=1))):
            for kind in ("ordinary", "cold"):
                src = ob if kind == "ordinary" else co; w = []
                for c in (np.exp(np.average(np.log(src.rs), weights=src.m)), src.rs[-1] * .6):
                    e = 2e-3; pt = pat(src.rs, c, .5); mv = lambda s: Matter(0., src.e * (1 + s * e * pat(src.e, c, .5)), src.C); T = [extra(1., mv(s) if kind == "ordinary" else ob, mv(s) if kind == "cold" else co, z, f, o, True) for s in (1, -1)]; q = extra(src.rs, ob, co, z, f, o); g = on_light(q, o) if kind == "ordinary" else on_cold(q, o)
                    a, b = -(T[0] - T[1]) / (2 * e), float((src.m * g * src.rs * pt).sum()); w.append((a, b))
                r = max(abs(a - b) / max(abs(a), abs(b), 1e-300) for a, b in w); tiny = max(abs(v) for p in w for v in p) < 1e-6 * (src.m * GK * (ob.tot + co.tot) / src.rs).sum(); check(f"work {f} {lab} {on} {kind}", r < .03 or tiny, f"worst {r:.4f}" + (" (nothing acts)" if tiny else ""))
P(f"\nchecks failed: {BAD}"); open(os.path.join(HERE, f"brc4_check{'_MUTATE' if MU else ''}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
