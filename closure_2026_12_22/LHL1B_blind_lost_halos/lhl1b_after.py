"""LHL1B after the fact, no vote: what t from source S hangs on. python3 -B lhl1b_after.py -> .out"""
import lhl1b_s as L; from lhl1b_s import *; np.seterr(all="ignore"); L.LG.clear(); U, CU, rank = um(); S, CS = simba(rank, U["V"]); L.LG.clear()
def fitf(y, e, SU, sf, use=slice(None)):
    m = np.array([lns(SU, t) for t in TT]); d = (y - m)[:, use]; w = 1 / e[use] ** 2; A = (d * w).sum(1) / (w.sum() + 1 / sf ** 2); c = ((d - A[:, None]) ** 2 * w).sum(1) + (A / sf) ** 2; i = c.argmin(); k = c < c[i] + 1; return f"t {TT[i]:+.2f} ({TT[k].min():+.2f} to {TT[k].max():+.2f}), factor {np.exp(A[i]):.3f}, chi-square {c[i]:.1f}"
def one(lab, kS, kU, q="main", sf=.05):
    tS, n = table(S, kS, "one"); e = np.maximum(jk(tS, 0.)[1], 1 / np.sqrt(6 * n)); tU, _ = table(U, kU, q); y = lns(tS.sum(1), 0.); P(f"{lab}: n {n.tolist()}, s {f_(np.exp(y))}, UM's non-orphans {f_(np.sqrt([np.mean(U['s2'][kU & ~U['o'] & (U['x'] >= a) & (U['x'] < b)]) for a, b in zip(RB[:-1], RB[1:])]))} | {fitf(y, np.hypot(e, jk(tU, .7)[1]), tU.sum(1), sf)}")
for c in CLS:
    kS, kU = cls(S, c), cls(U, c); P(f"class {c}"); one("  as frozen", kS, kU); one("  common factor held at 1", kS, kU, sf=1e-4); one("  common factor free", kS, kU, sf=10.)
    for a, b in ((12, 13), (13, 13.5), (13.5, 14.8)): h = lambda T: (np.log10(T["M"]) > a) & (np.log10(T["M"]) < b); one(f"  hosts of log halo mass {a} to {b} in both", kS & h(S), kU & h(U))
    w = lambda T: T["ls"] < T["lh"]; one("  satellite lighter than its central", kS & w(S), kU & w(U))
    e = lambda T: T["s2"] < 4.; one("  s above 2 left out (satellites passing by)", kS & e(S), kU & e(U)); one("  hosts below log star mass 11.2 only (where q was measured)", kS & (S["lh"] < 11.2), kU & (U["lh"] < 11.2)); one("  hosts above 11.2, q main", kS & (S["lh"] > 11.2), kU & (U["lh"] > 11.2))
d = lambda T: cls(T, "A") & ~cls(T, "P"); one("class A without P's pairs", d(S), d(U))
h = lambda T: d(T) & (T["ls"] < 10.6); one("satellites below 10.6", h(S), h(U)); h = lambda T: cls(T, "A") & (T["ls"] > 10.6) & (T["lh"] - T["ls"] > .5); one("satellites above 10.6 more than 0.5 dex below the central", h(S), h(U))
open(HERE + "/lhl1b_after.out", "w").write("\n".join(L.LG) + "\n")
