"""CXC3: what can this count see? Made-up tables with a known answer, the same clusters, errors and distances as the real one, graded by the same rule.
  python3 -B cxc3_power.py [N] -> cxc3_power.out
Truth 1: the halos are one clock (every cluster its own run of the list). The grade must not say SHUT. Truth 2: the halos are bodies that pass through each other. How often is the clock then SHUT?
No real offset is used here: only D, the errors e and es, and which halves count. Not a vote; not in the page's rules. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, json; sys.dont_write_bytecode = True
import numpy as np, cxc3_grid as G
from scipy.stats import chi2
N = int(sys.argv[1]) if len(sys.argv) > 1 else 400; rng = np.random.default_rng(3); DT = json.load(open(G.HERE + "/cxc3_data.json"))["count"]; LG = []; P = lambda s: (print(s, flush=True), LG.append(s)); T = G.TILT[:10]
def stack(runs, D, dD):
    """all looks of all runs at all tilts whose distance fits: s0, x0, s1, x1 (kpc), number of the run"""
    o = []
    for k, r in enumerate(runs):
        F = r["F"]; F = F[(F[:, 3] < 2) & (F[:, 21] > .99)]
        if not len(F): continue
        A = 1000 * F[:, [5, 7, 13, 15]][:, None, :] * T[None, :, None]; ok = np.abs(1000 * F[:, 1:2] * T[None] / D - 1) <= dD; q = A[ok]; o.append(np.c_[q, np.full(len(q), k)])
    q = np.concatenate(o); q[:, 1] = np.maximum(q[:, 1], 0); q[:, 3] = np.maximum(q[:, 3], 0); return q
C, B = G.load(), G.load("bodies"); SC = {c: stack(C, d["D"], d["dD"]) for c, d in DT.items()}; SB = {c: stack(B, d["D"], d["dD"]) for c, d in DT.items()} if B else {}; P("clock runs %d, runs of bodies %d; looks that fit, by cluster: %s" % (len(C), len(B), ", ".join("%s %d" % (c, len(q)) for c, q in SC.items())))
def draw(S, c, H, small):
    """a look with all its counted halves at 100 kpc or more, one run at random first, then one look of it"""
    q = S[c]; q = np.r_[q, q[:, [2, 3, 0, 1, 4]]]; q = q[(q[:, 0] >= 100) & ((q[:, 2] >= 100) | (len(H) < 2))]; k = rng.choice(np.unique(q[:, 4])); q = q[q[:, 4] == k]; z = q[rng.integers(len(q))]; return [(max(100., z[2 * i] + small * h["es"] * rng.normal()), z[2 * i + 1] + small * h["e"] * rng.normal()) for i, h in enumerate(H)], k
def grade(tab, S, R=None):
    X = 0.
    for c, d in DT.items():
        H = list(d["halves"].values()); q = S[c]; q = np.r_[q, q[:, [2, 3, 0, 1, 4]]]; v = 0.
        for i, h in enumerate(H): s, x = tab[c][i]; v = v + np.maximum(0, q[:, 2 * i + 1] - max(0, x)) ** 2 / (h["e"] ** 2 + 400) + (q[:, 2 * i] - s) ** 2 / (h["es"] ** 2 + (.2 * s) ** 2)
        X += v.min()
    return X
nu = sum(len(d["halves"]) for d in DT.values()); t = {c: draw(SC, c, list(d["halves"].values()), 0.)[0] for c, d in DT.items()}; P("known answer: a table read off the clock's own runs without errors: X %.4f (must be 0)" % grade(t, SC))
for lab, S in (("one clock", SC), ("bodies that pass", SB)):
    if not S: continue
    X = np.array([grade({c: draw(S, c, list(d["halves"].values()), 1.)[0] for c, d in DT.items()}, SC) for _ in range(N)]); p = chi2.sf(X, nu); p2 = chi2.sf(X + 72.5, nu + 4); P("truth: %s, %d made-up tables: X median %.1f (16 to 84 per cent: %.1f to %.1f) for %d halves; W1 SHUT %.2f, CANNOT TELL %.2f, WINDOW %.2f; with the Bullet's 72.5 SHUT %.2f" % (lab, N, np.median(X), *np.quantile(X, (.16, .84)), nu, (p < 5.733e-7).mean(), ((p >= 5.733e-7) & (p <= 2.7e-3)).mean(), (p > 2.7e-3).mean(), (p2 < 5.733e-7).mean()))
P("CXC3; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(G.HERE + "/cxc3_power.out", "w").write("\n".join(LG) + "\n")
