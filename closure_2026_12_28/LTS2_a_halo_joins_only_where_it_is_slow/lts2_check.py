"""LTS2, known answer K5 on 200,000 drawn pairs, and what the mended middle does.   python3 -W ignore -B lts2_check.py"""
import sys; sys.dont_write_bytecode = True; import numpy as np, lts2; L = lts2.load(False); g = np.random.default_rng(7); n = 400000; LOG = []
for k in ("_", "P_", "I_", "D_", "N_", "bar", "nrm3"): globals()[k] = L[k]
def P(ok, s): LOG.append("%s %s" % ("PASS" if ok else "FAIL", s)); print(LOG[-1])
st = g.integers(0, 3, n).astype(np.int64); U = np.array([700., 0, 0]); base = np.repeat(g.normal(0, 450, (n // 2, 3)), 2, 0) + U * g.integers(0, 2, n // 2).repeat(2)[:, None]; v = base + g.normal(0, 1, (n, 3)) * g.uniform(20, 500, n // 2).repeat(2)[:, None]; wc, wg = nrm3(v), nrm3(v - U)
Hg, Hc = g.uniform(-4e5, 1e5, n), g.uniform(-2e6, 1e5, n); rg, rc = (g.random(n) < .3).astype(float), (g.random(n) < .1).astype(float); y = np.full(n, 1e4); op = np.array([750., .15, 0., 1, 1, 0, 1]); nb = (np.arange(n) ^ 1)[:, None].astype(np.int64); odds = np.where(np.arange(n) % 2 == 0, 2., 0.); order = np.arange(n, dtype=np.int64)
def own(a, b): w, s, c = np.ascontiguousarray(v.copy()), st.copy(), np.zeros(24); _.seed(N_(5)); _.own(N_(n), P_(order), I_(1), P_(nb), P_(odds), P_(w), P_(s), P_(rg), P_(rc), P_(a), P_(b), P_(y), P_(y), P_(op), P_(c)); return w, s
lo, se, ga = (np.full(n, q) for q in (.3, .4, .1)); sg, ln = np.full(n, 500.), np.full(n, 200.)
def sea(a, b): w, s, c = np.ascontiguousarray(v.copy()), st.copy(), np.zeros(24); _.seed(N_(6)); _.sea(N_(n), P_(np.full(n, 2.)), P_(w), P_(s), P_(rg), P_(rc), P_(a), P_(b), P_(y), P_(y), P_(lo), P_(se), P_(ga), P_(sg), P_(ln), P_(y), D_(.5), D_(1.25), D_(1.), P_(op), P_(c)); return w, s
for nm, f, m in (("two of the galaxy's own bits", own, 2), ("a bit and the cluster's charge", sea, 1)):
    w0, s0 = f(Hg, Hc)
    for j in (1, 2):
        w1, s1 = f(*bar(st, wc, wg, Hg, Hc, j, 750.)); in2, in1 = (s1 == 2) & (st != 2), (s1 == 1) & (st != 1); bad = (in2 & (wc >= 750)).sum() + (in1 & (wg >= 750)).sum() + (0 if j == 1 else ((in2 & (st == 1)) | (in1 & (st == 2))).sum())
        J2, J1 = (s0 == 2) & (st != 2), (s0 == 1) & (st != 1); stop = (J2 & ((wc >= 750) if j == 1 else (wc >= 750) | (st == 1))) | (J1 & ((wg >= 750) if j == 1 else (wg >= 750) | (st == 2))); free = ~stop
        if m == 2: free = free & free[np.arange(n) ^ 1]
        same = (s1 == s0) & (np.abs(w1 - w0).max(1) < 1e-9); P(bad == 0 and same[free].all() and stop.sum() > 1000, "K5. change %d, %s: %d joinings without it, %d of them stopped, %d wrong ones left; of the %d meetings it does not concern %d end differently" % (j, nm, (J2 | J1).sum(), stop.sum(), bad, free.sum() // m, (~same[free]).sum() // m))
# M1 on made-up stars: a core and torn-off stars to one side
for f in (.3, .45, .6):
    k = int(8000 * f); p = np.r_[g.normal(0, 4, (8000 - k, 3)), g.normal(0, 15, (k, 3)) + [60., 0, 0]]; c = np.median(p, 0); a = p[((p - c) ** 2).sum(1) < 100].mean(0); c = np.zeros(3) + 1.
    for i in range(30): c = p[((p - c) ** 2).sum(1) < 100].mean(0)
    print("beside: %.0f per cent of the stars torn off to one side: LTS1's middle is %.1f kpc off, the mended one %.1f" % (100 * f, np.linalg.norm(a), np.linalg.norm(c)))
open(lts2.HERE + "/lts2_check.out", "w").write("\n".join(LOG) + "\n")
