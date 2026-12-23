"""Review of CXC3, claims 1 and 3: the count, own code, from the stored looks. No vote.
nice -n 10 python3 -B review_count.py > review_count.out"""
import json, copy, numpy as np
from scipy.stats import chi2, norm
import review_average as A
DT = json.load(open(A.H + "/../cxc3_data.json"))["count"]; COS = np.cos(np.radians(np.arange(0, 46, 5))); C = [o for o in A.read("clock") if not o["bad"]]; B = [o for o in A.read("bodies") if not o["bad"]]; NU = 12
sig = lambda X, n=NU: norm.isf(chi2.sf(X, n) / 2)
def bank(S, sm=1):
    """for each cluster: every look, tilt and order that fits the distance; run number, start speed, R, s and x of both halves in kpc"""
    out = {}
    for c, d in DT.items():
        r = []
        for k, o in enumerate(S):
            f = o["f"]; D = 1000 * f[:, 1][:, None] * COS; i, j = np.nonzero(np.abs(D / d["D"] - 1) <= d["dD"]); q = 1000 * f[i][:, [5, 6 + sm, 13, 14 + sm]] * COS[j][:, None]; m = np.full((len(i), 3), (k, o["v"], o["R"])); r += [np.c_[m, q], np.c_[m, q[:, [2, 3, 0, 1]]]]
        out[c] = np.concatenate(r)
    return out
def cost(q, H, two):
    v = 0
    for i, h in enumerate(H):
        s, x = q[:, 3 + 2 * i], q[:, 4 + 2 * i]; d = x - h["x"] if two else np.maximum(0, np.maximum(x, 0) - max(h["x"], 0)); v = v + d ** 2 / (h["e"] ** 2 + 400) + (s - h["s"]) ** 2 / (h["es"] ** 2 + (.2 * h["s"]) ** 2)
    return v
def grade(T, K, two, vmax=9, R=None):
    r = {}
    for c, d in T.items(): q = K[c]; q = q[(q[:, 1] <= vmax) & ((q[:, 2] == R) if R else True)]; r[c] = cost(q, list(d["halves"].values()), two).min() if len(q) else np.nan
    return r
def fake(K, rng, vmax=9, R=None):
    T = copy.deepcopy(DT)
    for c, d in T.items():
        H = list(d["halves"].values()); q = K[c]; q = q[(q[:, 1] <= vmax) & ((q[:, 2] == R) if R else True)]; g = q[(q[:, 3] >= 100) & ((q[:, 5] >= 100) | (len(H) < 2))]; q = g if len(g) else q; q = q[q[:, 0] == rng.choice(np.unique(q[:, 0]))]; z = q[rng.integers(len(q))]
        for i, h in enumerate(H): h["s"] = max(100., z[3 + 2 * i] + h["es"] * rng.normal()); h["x"] = z[4 + 2 * i] + h["e"] * rng.normal()
    return T
if __name__ == "__main__":
    rng = np.random.default_rng(11); KC, KB = {s: bank(C, s) for s in (0, 1, 2)}, {s: bank(B, s) for s in (0, 1, 2)}; Rs = (.3, .4, .5, .7, 1.); tot = lambda r: sum(r.values())
    print("runs %d clock, %d bodies; lines for 12 numbers: CANNOT TELL from %.1f, SHUT from %.1f" % (len(C), len(B), chi2.isf(2.7e-3, 12), chi2.isf(5.733e-7, 12)))
    for two in (False, True):
        print("two-sided" if two else "one-sided")
        for v in (9, 2.3, 1.6, 1.1): X = tot(grade(DT, KC[1], two, v)); print("   clock, starts up to x%g, each cluster free: %.2f (%.1f errors)" % (v, X, sig(X)))
        print("   bodies, starts up to 2.2, 1.5, 1: " + ", ".join("%.2f" % tot(grade(DT, KB[1], two, v)) for v in (9, 1.6, 1.1)))
    print("one size for all, starts up to 2.2, two-sided; maps of 100 / 50 / 150; then maps of 100 without each cluster (errors, fewer numbers)")
    for lab, K, rr in (("clock", KC, Rs), ("bodies", KB, (.3, .5, .7))):
        for R in rr:
            g = [grade(DT, K[s], True, 2.3, R) for s in (1, 0, 2)]; print("   %s R %.1f: " % (lab, R) + " / ".join("%.1f (%.1f)" % (tot(q), sig(tot(q))) for q in g) + "; without " + ", ".join("%s %.1f" % (c, sig(tot(g[0]) - g[0][c], NU - len(DT[c]["halves"]))) for c in DT) + "; by cluster " + " ".join("%.1f" % g[0][c] for c in DT))
    T = copy.deepcopy(DT); T["Abell 2034"]["halves"]["S"]["x"] = 173; print("Abell 2034 S counted toward the gas (the amendment's rule 2 for a side that is not published): one-sided %.2f, two-sided %.2f" % (tot(grade(T, KC[1], False)), tot(grade(T, KC[1], True))))
    print("one size, up to 2.2, two-sided, Abell 2034 S at +173: " + ", ".join("R %.1f %.1f" % (R, sig(tot(grade(T, KC[1], True, 2.3, R)))) for R in Rs) + "; bodies " + ", ".join("R %.1f %.1f" % (R, sig(tot(grade(T, KB[1], True, 2.3, R)))) for R in (.3, .5, .7)))
    T = copy.deepcopy(DT)
    for c in T:
        for h in T[c]["halves"].values(): h["x"] = 0
    print("hardest table the one-sided count can meet (every lens peak exactly on its galaxies, seen gas lags): %.1f; starts up to 1.5: %.1f" % (tot(grade(T, KC[1], False)), tot(grade(T, KC[1], False, 1.6))))
    n = 400; q = lambda v: "median %.1f, 84 per cent %.1f, largest %.1f; over 3 errors %.3f, over 5 errors %.3f" % (np.median(v), np.quantile(v, .84), max(v), np.mean(np.array(v) > chi2.isf(2.7e-3, 12)), np.mean(np.array(v) > chi2.isf(5.733e-7, 12)))
    print("made-up tables, %d each" % n)
    F = [fake(KB[1], rng) for _ in range(n)]; print("   truth bodies: page's count of the clock: " + q([tot(grade(t, KC[1], False)) for t in F])); print("   truth bodies: two-sided, all starts: " + q([tot(grade(t, KC[1], True)) for t in F])); print("   truth bodies: two-sided, starts up to 2.2, kindest one size: " + q([min(tot(grade(t, KC[1], True, 2.3, R)) for R in Rs) for t in F]))
    for R in Rs: F = [fake(KC[1], rng, 2.3, R) for _ in range(150)]; print("   truth a clock of R %.1f, starts up to 2.2: two-sided, that size: " % R + q([tot(grade(t, KC[1], True, 2.3, R)) for t in F]), flush=True)
    for R in (.3, .5, .7): F = [fake(KB[1], rng, 9, R) for _ in range(150)]; print("   truth bodies of R %.1f: two-sided, clock starts up to 2.2, kindest one size: " % R + q([min(tot(grade(t, KC[1], True, 2.3, r)) for r in Rs) for t in F]), flush=True)
    print("W2 with X = 0: %.1f errors with 72.5, %.1f with 49.0; the Bullet alone, 4 numbers: %.1f and %.1f" % (sig(72.5, 16), sig(49, 16), sig(72.5, 4), sig(49, 4)))
    print("CXC3 review; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
