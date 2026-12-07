"""Unit checks of rvv2_score.calibrate2 (R3 pooling) on synthetic chi2 values; no data read."""
import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import rvv2_score as V

rng = np.random.default_rng(1)
def make(counts):
    g, c, d = [], [], []
    for (lo, hi), n in counts:
        g += list(rng.uniform(lo, hi, n)); dd = rng.integers(10, 40, n); d += list(dd); c += list(rng.chisquare(dd))
    return np.array(c, float), np.array(d, float), np.array(g, float)
ok = True
# 1: every 0.25 bin >= 100 -> no pooling, 14 bins
c, d, g = make([((4 + i, 5 + i), 200) for i in range(8)] + [((12 + 0.25 * i, 12.25 + 0.25 * i), 150) for i in range(6)])
cal, pooled = V.calibrate2(c, d, g); ok &= len(cal) == 14 and not pooled; print("1 no pooling:", len(cal), pooled)
# 2: 13.25-13.5 has 40 and 13.0-13.25 has 50 -> pooled twice into 12.75-13.5 (40 + 50 + 150 = 240)
c, d, g = make([((4 + i, 5 + i), 200) for i in range(8)] + [((12, 12.25), 150), ((12.25, 12.5), 150), ((12.5, 12.75), 150),
                ((12.75, 13.0), 150), ((13.0, 13.25), 50), ((13.25, 13.5), 40)])
cal, pooled = V.calibrate2(c, d, g)
last = cal[-1]; ok &= len(cal) == 12 and last[0] == 12.75 and last[1] == 13.5 and last[3] == 240
print("2 faint end pooled:", [b[:2] + [b[3]] for b in cal[8:]], pooled)
# 3: a merged bin still under 100 keeps pooling brighter (30 + 30 + 30 -> 12.75-13.5 = 90 < 100 -> merges with 12.5-12.75)
c, d, g = make([((4 + i, 5 + i), 200) for i in range(8)] + [((12, 12.25), 150), ((12.25, 12.5), 150), ((12.5, 12.75), 150),
                ((12.75, 13.0), 30), ((13.0, 13.25), 30), ((13.25, 13.5), 30)])
cal, pooled = V.calibrate2(c, d, g)
ok &= cal[-1][0] == 12.5 and cal[-1][1] == 13.5 and cal[-1][3] == 240; print("3 repeated pooling:", [b[:2] + [b[3]] for b in cal[8:]])
# 4: a 1-mag bin under 10 keeps f = 1; the 1-mag factors equal rvv1_lib.calibrate's
c, d, g = make([((4, 5), 5)] + [((5 + i, 6 + i), 200) for i in range(7)] + [((12 + 0.25 * i, 12.25 + 0.25 * i), 150) for i in range(6)])
cal, _ = V.calibrate2(c, d, g); v1 = V.R.calibrate(c, d, g)
ok &= cal[0][2] == 1.0 and max(abs(a[2] - b[2]) for a, b in zip(cal[:8], v1[:8])) < 1e-12
print("4 under-10 bin f = 1; 1-mag factors = rvv1_lib.calibrate:", cal[0][2], max(abs(a[2] - b[2]) for a, b in zip(cal[:8], v1[:8])))
print("RESULT:", "4 of 4 PASS" if ok else "FAIL")
