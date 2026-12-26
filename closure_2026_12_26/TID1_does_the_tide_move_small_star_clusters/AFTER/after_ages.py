"""AFTER THE READING, exploratory, no word rests on it. OCL3 read 0.27 km/s in the middle of its fresh small clusters, this lane 0.247: is that the ages?"""
import sys, os; LANE = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path.insert(0, LANE)
s = open(os.path.join(LANE, "tid1_read.py")).read(); s = s[:s.index("OLD = lambda U")]; sys.argv = ["x"]; exec(s)
U, o = get(lambda U: (U.NJ <= 250) & ~U.seen); w = np.array([10 ** best(p)[0] for p in widths(o)]); a = U.age.values
for lab, k in (("all ages", a > 0), ("over 100 million years", a > 8), ("30 to 100", (a > 7.5) & (a <= 8)), ("under 30", a <= 7.5)): print(f"small clusters not read before by OCL1, nearer than 2 kpc, {lab:24s} n {k.sum():3d}: middle speed {np.median(w[k]):.3f} km/s, Newton's plain formula {np.median(spread(U.M.values[k], U.R.values[k])):.3f}")
