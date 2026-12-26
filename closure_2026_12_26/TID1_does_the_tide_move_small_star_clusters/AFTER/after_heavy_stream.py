"""AFTER THE READING, exploratory, no word rests on it. The stream again, with the heavier made-up clusters of after_heavy.py above 600 suns (tid1_flow_ask.py heavy <part> 4 suf=big)."""
import sys, os; LANE = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path.insert(0, LANE)
from tid1_flow import *
c, m = flowload(); C = c.set_index("id"); a, h = flowasked("fore"), flowasked("heavy"); z = np.load(os.path.join(BIG, "flow_read.npz")); ids = z["id"]; U = C.loc[ids]; D = U.distance_50.values; r = np.nan_to_num(U.radial_velocity_error.values, nan=5.) / D; M = (U.age.values > 8) & (D < 2000); big = (U.M.values > 600) & np.isin(ids, h.index); A0_ = a.loc[ids]; A1 = A0_.copy(); g = [k for k in A0_.columns if k in h.columns]; A1.loc[ids[big], g] = h.loc[ids[big], g].values; Q = table()["CST"][U.o.values].astype(float)
for lab, k in (("all 664", M), ("over 600 suns", M & big), ("up to 600 suns", M & ~big), ("CST over 15", M & (Q >= 15)), ("CST under 15", M & (Q < 15)), ("read by OCL1", M & U.seen.values), ("not read by OCL1", M & ~U.seen.values)):
    o = []
    for A in (A0_, A1): b, d = Stack(z["G"][k], z["E"][k], A[k], r[k]).read(150); o.append(f"F {b[0]:+.2f} +- {d[0]:.2f} H {b[1]:+.2f} +- {d[1]:.2f}")
    print(f"{lab:18s} n {k.sum():3d} | library used: {o[0]} | heavier ones above 600 suns: {o[1]}", flush=True)
