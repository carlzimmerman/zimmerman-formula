"""LTS3, known answers K2 and K3.   python3 -W ignore -B lts3_check.py"""
import sys, os; sys.dont_write_bytecode = True; os.environ.setdefault("NT", "1"); import numpy as np, lts3, lts2; g = np.random.default_rng(11); LOG = []
def P(ok, s): LOG.append("%s %s" % ("PASS" if ok else "FAIL", s)); print(LOG[-1], flush=True)
L = lts3.load(False); G = L["G"]; n, M, b = 100000, 1e12, 20.; r = b / np.sqrt(g.random(n) ** (-2 / 3) - 1); r = np.minimum(r, 1000.); ve2 = 2 * G * M / np.sqrt(r * r + b * b); f = np.zeros(n); k = g.random(n) < .02; f[k] = np.where(g.random(k.sum()) < .5, .97, 1.03)
h = L["hold"](r, f * f * ve2, np.full(n, M / n), np.zeros(n)); right = (h == (f < 1))[k].mean(); P(right > .99 and h[~k].all(), "K2. a round heap of %d bits with a known potential: of %d bits set 3 per cent under or over the speed of escape %.2f per cent are told right; of the bits at rest %d are not held" % (n, k.sum(), 100 * right, (~h[~k]).sum()))
c = g.normal(0, 10, (30000, 3)) + [200., 0, 0]; r2 = np.r_[r, np.sqrt((c ** 2).sum(1))]; h = L["hold"](r2, np.r_[np.zeros(n), np.full(30000, 1e6)], np.full(n + 30000, M / n), np.zeros(n + 30000)); P(h[:n].all() and not h[n:].any(), "K2. a second clump of 30,000 bits 200 kpc out that flies past at 1,000 km/s: %d of it held, %d of the heap not held" % (h[n:].sum(), (~h[:n]).sum()))
for s in "PJ":
    R = []
    for mod in (lts2, lts3):
        Z = mod.load(s == "J"); x, v, m, NS = Z["begin"]("1e11", 20000); out, cnt = Z["move"](x, v, m, NS, (500., 150.), Z["Town"](s), seed=2, T=.2, join=1, lam=Z["LAM"][s]); R.append((out, cnt))
    a, b_ = R; same = a[1] == b_[1] and all(p[q] == w[q] for p, w in zip(a[0], b_[0]) for q in p); P(same, "K3. set %s, LTS2's change 1, 20,000 charges, 0.2 billion years, %d meetings: LTS2's program and this one give the same numbers to the last digit" % (s, sum(a[1][:21])))
    out, cnt = Z["move"](x, v, m, NS, (500., 150.), Z["Town"](s), seed=2, T=.2, join=3, lam=Z["LAM"][s]); print("beside: the same start with the rule of this lane: held %.3f of the calm charge, let go %d, greatest height at letting go %.3g, gone over %.4f" % (out[-1]["held"], cnt[21], out[-1]["let"], out[-1]["share"][1]), flush=True)
open(lts3.ME + "/lts3_check.out", "w").write("\n".join(LOG) + "\n")
