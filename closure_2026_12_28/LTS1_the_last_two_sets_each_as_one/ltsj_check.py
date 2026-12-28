"""LTS1, known answer 5: the force of the shape against the slope of its energy, and the energy against HOD2's formula.   python3 -W ignore -B ltsj_check.py"""
import sys; sys.dont_write_bytecode = True
from ltsj import *; from ltsj import _
LG = []; g = np.random.default_rng(1); n = 4000; x = g.normal(size=(n, 3)) * 20; v = g.normal(size=(n, 3)) * 3 + x[:, [1, 2, 0]].copy() * .3; v = np.ascontiguousarray(v); nb = np.ascontiguousarray(cKDTree(x).query(x, 33)[1][:, 1:]).astype(np.int64); w = g.uniform(1, 2, n); a = g.normal(size=(n, 3, 3)) * .15 + np.eye(3); H = np.einsum("nki,nkj->nij", a, a); h = np.ascontiguousarray(np.stack([H[:, 0, 0], H[:, 1, 1], H[:, 2, 2], H[:, 0, 1], H[:, 0, 2], H[:, 1, 2]], 1))
def go(x, w, h, dt, m=None): h = h.copy(); f = np.zeros((n, 3)); e = np.zeros(1); _.jel(N_(0), N_(m or n), I_(32), P_(nb), P_(x), P_(v), P_(w), P_(h), D_(dt), P_(f), P_(e)); return f, e[0]
f, e = go(x, w, h, 0.); d = 1e-6; W = float((f * v).sum()); F = -(go(x, w, h, d)[1] - go(x, w, h, -d)[1]) / (2 * d); q = abs(W - F) / abs(W); LG.append("%s 5. work of the shape's force against the fall of its energy, 4,000 bits with drawn shapes and motion: %.1e apart (line 1e-5); all forces add up to %.0e of their size" % ("PASS" if q < 1e-5 else "FAIL", q, np.abs(f.sum(0)).max() / np.abs(f).sum()))
bad = 0.
for k in range(200):
    hn, h1, h2, hx = *g.uniform(.7, 1.4, 3), g.uniform(-.3, .3); y = np.ascontiguousarray(np.array([0, 0, 5.]) + g.normal(size=(n, 3)) * 1e-9); e = go(y, np.ones(n), np.tile([h1, h2, hn, 0., hx, 0.], (n, 1)), 0., 1)[1]; s = (h1 - h2) ** 2 / (8 * h1 * h2) + hx ** 2 / (2 * (hn * h1 - hx ** 2)); bad = max(bad, abs(e - s) / s)
LG.append("%s 5. S^2 against HOD2's formula on 200 drawn shapes round about an axis: %.1e apart" % ("PASS" if bad < 1e-6 else "FAIL", bad)); print("\n".join(LG)); open(ME + "/ltsj_check.out", "w").write("\n".join(LG) + "\n" + END + "\n")
