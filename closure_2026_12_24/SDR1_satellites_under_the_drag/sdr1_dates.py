"""SDR1, beside: where each chosen satellite was, if it was dragged along whole all the time. For each: when it last crossed the edge inward; how often in 12 Gyr it was inside; farthest distance 2, 4, 8 Gyr ago (kpc);
the time until it sinks to 8 kpc; next to published infall estimates (Gyr ago). python3 -B sdr1_dates.py -> sdr1_dates.out. No vote. Information only; adopts nothing."""
import numpy as np, os
import sdr1_orbits as o
from sdr1 import BC
FI = dict(draco_1=10.4, ursa_minor_1=10.7, sculptor_1=9.9, sextans_1=8.4, carina_1=9.9, fornax_1=10.7, leo_1=2.3, leo_2=7.8, segue_1=10.8, willman_1=10.7, ursa_major_1=1.5, ursa_major_2=10.7, coma_berenices_1=10.2, bootes_1=10.7, tucana_2=9.5, reticulum_2=10.2, hydrus_1=9.4, hercules_1=6.6, canes_venatici_1=9.4, aquarius_2=1.6, carina_2=7.9, leo_4=10.4)
L = []
def say(s): print(s, flush=True); L.append(s)


def sink(z, H, k):
    X = o.follow(z["X"], -z["V"], Rev(H), k, T=12); r = np.linalg.norm(X[:, 1:4], axis=1); i = np.argmax(r < 8) if (r < 8).any() else -1; return X[i, 0] * o.TU if i > 0 else 99.


class Rev:   # forward in time: turn the velocity round and the drag's sign
    def __init__(s, H): s.H = H
    def acc(s, x): return s.H.acc(x)
    def dens(s, x): return -s.H.dens(x)


for foot in o.A0:
    H = o.Host(foot); say("%s: edge %.0f kpc" % (foot, H.edge)); C = []
    for z in o.satellites():
        P = o.follow(z["X"], z["V"], H, 75., T=12); r = np.linalg.norm(P[:, 1:4], axis=1); t = P[:, 0] * o.TU; ins = r < H.edge; n = int((np.diff(ins.astype(int)) == 1).sum() + ins[0])
        A = o.arrival(P, H); T = A[-1, 0] * o.TU if hasattr(A, "shape") else np.nan; m = [r[(t > a - 1) & (t < a + 1)].max() if (t > a - 1).any() else 999 for a in (2, 4, 8)]
        s = sink(z, H, 75.); C.append((T, s, BC.get(z["name"], np.nan), n))
        say("  %-18s last came in %.2f Gyr ago; times inside in 12 Gyr %d; farthest about 2, 4, 8 Gyr ago %3.0f %3.0f %3.0f kpc; sinks in %s; published infall: %s (near end of 68 per cent %s), %s" % (z["name"], T, n, *m, "%.1f Gyr" % s if s < 99 else "more than 12", "", BC.get(z["name"], "none"), FI.get(z["name"], "none")))
    C = np.array(C); say("  last came in less than 1, 2, 3 Gyr ago: %d %d %d of %d; will sink within 0.5, 1, 2, 4 Gyr: %d %d %d %d; near end of published infall is longer ago than the last entry: %d of %d" % (*((C[:, 0] < a).sum() for a in (1, 2, 3)), len(C), *((C[:, 1] < a).sum() for a in (.5, 1, 2, 4)), (C[:, 2] > C[:, 0]).sum(), np.isfinite(C[:, 2]).sum()))
    X, V = o.lmc_now(); g = o.follow(X, V, H, 0., T=4); a = o.arrival(g, H); say("  Large Magellanic Cloud: came in %.2f Gyr ago, met %.2f, so its speed was cut by a share of %.2f at most" % (a[-1, 0] * o.TU, o.met(a, H), 1 - np.exp(-.075 * o.met(a, H))))
say("SDR1; information only; adopts nothing; footings never pooled"); open("sdr1_dates.out", "w").write("\n".join(L) + "\n")
