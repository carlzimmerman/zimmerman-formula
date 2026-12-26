"""AFTER THE READING, exploratory, no word rests on it. Why is the stream weaker in the clusters OCL1 had not read? By the old catalogue's own marks of quality: how clearly the cluster stands out (CST), how good its colour diagram is (CMDCl50), the chance that it is bound (probJ)."""
import sys, os; LANE = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path.insert(0, LANE)
from tid1_flow import *
c, m = flowload(); T = table(); C = c.set_index("id"); z = np.load(os.path.join(BIG, "flow_read.npz")); U = C.loc[z["id"]]; G, E, n = z["G"], z["E"], z["n"]; A = flowasked("fore").loc[z["id"]]; D = U.distance_50.values; r = np.nan_to_num(U.radial_velocity_error.values, nan=5.) / D; M = (U.age.values > 8) & (D < 2000); s = U.seen.values; o = U.o.values; Q = {k: T[k][o].astype(float) for k in ("CST", "CMDCl50", "probJ")}
def line(lab, k): b, d = Stack(G[k], E[k], A[k], r[k]).read(80); print(f"{lab:58s} n {k.sum():3d} F {b[0]:+.2f} +- {d[0]:.2f}  H {b[1]:+.2f} +- {d[1]:.2f}  growth {1e3 * b[2]:+.1f}", flush=True)
line("read by OCL1", M & s); line("not read by OCL1", M & ~s)
for k in Q: print(f"{k}: middle of those read {np.nanmedian(Q[k][M & s]):.2f}, not read {np.nanmedian(Q[k][M & ~s]):.2f}")
print(f"stars used: {np.median(n[M & s]):.0f} / {np.median(n[M & ~s]):.0f}; distance {np.median(D[M & s]):.0f} / {np.median(D[M & ~s]):.0f} pc; mass {np.median(U.M.values[M & s]):.0f} / {np.median(U.M.values[M & ~s]):.0f}; size over tidal radius {np.median((U.R / U.RJ).values[M & s]):.2f} / {np.median((U.R / U.RJ).values[M & ~s]):.2f}")
for k, cuts in (("CST", (0, 10, 15, 25, 1e9)), ("CMDCl50", (0, .5, .8, .95, 1.01)), ("probJ", (0, .8, .95, .999, 1.01))):
    for a, b in zip(cuts[:-1], cuts[1:]):
        i = M & (Q[k] >= a) & (Q[k] < b)
        if i.sum() > 25: line(f"{k} {a} to {b}", i)
        j = i & ~s
        if j.sum() > 25: line(f"   of these not read by OCL1", j)
line("not read, good: CST > 10 and CMDCl50 > 0.8", M & ~s & (Q["CST"] > 10) & (Q["CMDCl50"] > .8)); line("not read, the rest", M & ~s & ~((Q["CST"] > 10) & (Q["CMDCl50"] > .8)))
for a, b in ((0, 1000), (1000, 1500), (1500, 2000)):
    for q, lab in ((s, "read"), (~s, "not read")):
        i = M & q & (D >= a) & (D < b)
        if i.sum() > 25: line(f"{a} to {b} pc, {lab}", i)
