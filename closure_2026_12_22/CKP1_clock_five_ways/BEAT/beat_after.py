"""CKP1 BEAT, after wave9 was seen (no vote): the push as a wave with k d of order 3 between two halos. How far out does the law hold at that k? python3 -B beat_after.py"""
import sys; sys.argv = ["x"]; import io, contextlib, os
src = open("beat_window.py").read().split('P("1. Largest')[0]; exec(src); L = []
P("Largest k per Mpc that leaves the law within 5 (10, 20) per cent, by where the halo ends; M_b 1e10, 6e10, 2e11")
for f, a in A0.items():
    for Re in (30., 50., 100., 170., 300.):
        o = []
        for t in (.05, .1, .2):
            v = []
            for m in MB:
                def h(k):
                    q = halo(m, a, k, Re); return t - (1. if q is None else q[0])
                v.append(brentq(h, .05, 200, xtol=1e-3))
            o.append(" ".join(f"{x:5.2f}" for x in v))
        P(f"  {f:9s} end {Re:3.0f} kpc: " + "   |   ".join(o))
P("Miss of the law at k = 9 per Mpc: " + "; ".join(f"{f} end {Re:.0f} kpc " + " ".join("no solution" if (q := halo(m, a, 9., Re)) is None else f"{q[0]:.2f}" for m in MB) for f, a in A0.items() for Re in (50., 100., 170.)))
P("Point push between halos in step, cos x + x sin x, x = k d: at x 1, 2, 2.5, 2.8, 3, 4, 5: " + " ".join(f"{math.cos(x)+x*math.sin(x):.2f}" for x in (1, 2, 2.5, 2.8, 3, 4, 5)))
P("Termination line: CKP1 BEAT; information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."); open("beat_after.out", "w").write("\n".join(L) + "\n")
