"""AFTER THE READING, exploratory, no word rests on it. Clusters that stand out clearly in the old catalogue (CST over 15) and the rest: the speeds and their pattern. python3 -B -W ignore after_clear.py [fake seed]"""
import sys, os; LANE = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path.insert(0, LANE); A = sys.argv[1:]
s = open(os.path.join(LANE, "tid1_read.py")).read(); s = s[:s.index("OLD = lambda U")]; sys.argv = ["x"] if not A else ["x", "fake", "tide", A[1]]; exec(s)
T_ = table(); U, o = get(lambda U: U.age > 8); cst = T_["CST"][U.o.values].astype(float); small = (U.NJ <= 250).values; M = U.M.values; t = test(U, o)
def sub(k): i = np.flatnonzero(k); return test(U.iloc[i].reset_index(drop=True), [o[j] for j in i])
print("made-up sky " + A[1] if A else "REAL")
for lab, k in (("small, CST over 15", small & (cst >= 15)), ("small, CST under 15", small & (cst < 15)), ("all, CST over 15", cst >= 15), ("all, CST under 15", cst < 15)):
    x = sub(k); q, d = x.slopes(20); Z = np.stack([0 * x.T + 1, np.log10(x.U.M.values), np.log10(x.U.R.values), np.log10(x.U.distance_50.values)], 1); a = np.linalg.lstsq(Z, x.T, rcond=None)[0][1:]; v = x.rivals(); b0 = v["Newton and tide (none)"][0]
    print(f"{lab:20s} n {k.sum():3d} middle mass {np.median(M[k]):4.0f} | B {x.B()[0]:+.3f} +- {x.dB(n=20):.3f} | slope with mass {q[0]:+.2f} +- {d[0]:.2f} (asked {a[0]:+.2f}), size {q[1]:+.2f} +- {d[1]:.2f} ({a[1]:+.2f}) | log likelihood less that of the tide: steady speed {v['Newton and a steady speed'][0] - b0:+.1f} [{10 ** v['Newton and a steady speed'][1]:.2f} km/s], Newton x number {v['Newton x number'][0] - b0:+.1f}, law with smaller a0 {v['law with smaller a0'][0] - b0:+.1f}", flush=True)
    print("     B by mass: " + ", ".join(f"{a_}-{b_}: {sub(k & (M >= a_) & (M < b_)).B()[0]:+.2f} ({(k & (M >= a_) & (M < b_)).sum()})" for a_, b_ in ((20, 160), (160, 300), (300, 600), (600, 1200), (1200, 99999)) if (k & (M >= a_) & (M < b_)).sum() > 12), flush=True)
