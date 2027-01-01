#!/usr/bin/env python3
"""WDS1, beside the grade of wds1_falls4.py, written after it: what lies inside 2 kpc (and 10) of the merged galaxy, by kind, when 0.15 falls into 0.85 at 1e11 Msun, with the way-down line and without it.
Mean of the 11 stored pictures of the last billion years. python3 -B wds1_falls4_inner.py"""
import os, numpy as np
X = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "_external_data", "wds1", "falls2")
KIND = ("stars of the big", "stars of the small", "calm, the big one's", "calm, the small one's", "broken")
def pictures(f):
    b = open(f, "rb").read(); n = int(np.frombuffer(b[:112], "f8")[1]); s = 112 + 32 * n; assert len(b) % s == 0
    for j in range(len(b) // s): yield np.frombuffer(b[j*s:j*s+112], "f8"), np.frombuffer(b[j*s+112:(j+1)*s], "f4").reshape(n, 8)
print("WDS1, the fall of 0.15 into 0.85 at 1e11 Msun: inside 2 kpc of the merged galaxy's middle, mean of the last billion years. Alt. No vote. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled")
print("mass, 1e9 Msun: %s, all | number of cold bits (3.04e8 Msun each): the small one's calm, broken | the same numbers inside 10 kpc" % ", ".join(KIND)); S = {}
for w, t in (("with", ""), ("without", "_noline")):
    for d in ("", "_draw2", "_draw3"):
        R = []
        for h, a in pictures(os.path.join(X, "1e11_small_heal%s%s.snap" % (t, d))):
            if h[0] < 2.95: continue
            c = a[:, 7].round().astype(int); s = (c == 1) | (c == 11); p = a[:, :3].astype(float); z = h[2:5].copy()
            for q in (20., 8., 4., 2.5, 2.5):                                   # the middle: of the big one's bits, in ever smaller balls
                i = s & (((p - z) ** 2).sum(1) < q * q); z = np.average(p[i], axis=0, weights=a[i, 6])
            r = np.sqrt(((p - z) ** 2).sum(1)); g = (c == 1, c == 2, c == 11, c == 12, c // 10 == 2)
            R.append([[a[k & (r < e), 6].sum() / 1e9 for k in g] + [a[r < e, 6].sum() / 1e9, (g[3] & (r < e)).sum(), (g[4] & (r < e)).sum()] for e in (2., 10.)])
        m = np.mean(R, 0); S.setdefault(w, []).append(m); assert len(R) == 11
        print("  %-7s draw %s  %s | %4.1f %4.1f | %4.1f %4.1f" % (w, d[-1:] or 1, " ".join("%6.2f" % v for v in m[0][:6]), *m[0][6:], *m[1][6:]))
for w in S: m = np.mean(S[w], 0); print("  %-7s mean    %s | %4.1f %4.1f | %4.1f %4.1f" % (w, " ".join("%6.2f" % v for v in m[0][:6]), *m[0][6:], *m[1][6:]))
a, b = (np.mean(S[w], 0)[0] for w in ("with", "without")); print("  with less without, 1e9 Msun: " + "; ".join("%s %+.2f" % z for z in zip(KIND + ("all",), a[:6] - b[:6])))
