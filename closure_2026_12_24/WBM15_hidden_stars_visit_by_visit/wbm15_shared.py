#!/usr/bin/env python3
"""WBM15, added after gate 3 failed (no vote): do the two stars of a pair share a lasting false bend, or only the errors of the same visits?   python3 -B wbm15_shared.py (after wbm15_half.py)
Bends in units of their own errors; product between the two stars, same half of the visits against opposite halves. Lasting = both; shared visits = same half only."""
from wbm15_count import *
H = np.load(os.path.join(O, "half.npy")); u = lambda i, a: H[i][:, a:a + 2] / np.sqrt((H[i][:, a + 2] + H[i][:, a + 4]) / 2)[:, None]; i, j = A2.T
for lab, prs in (("same half", ((0, 0), (6, 6))), ("opposite halves", ((0, 6), (6, 0)))):
    p = [(lambda x, y: np.where((np.hypot(*x.T) < 4) & (np.hypot(*y.T) < 4), (x * y).sum(1) / 2, np.nan))(u(i, a), u(j, b)) for a, b in prs]; m = np.nanmean(np.array(p), 0); m = m[np.isfinite(m)]; print("%-16s %.4f +- %.4f (%d pairs)" % (lab, m.mean(), m.std() / len(m) ** .5, len(m)))
