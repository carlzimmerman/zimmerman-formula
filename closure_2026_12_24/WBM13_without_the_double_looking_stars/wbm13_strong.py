#!/usr/bin/env python3
"""WBM13 part A: strong pairs (pull above 4 a0, canonical value), three wide lists. Which red pairs are fast: those with one star redder than its partner allows (a double), or those where both are red (metals)?
groups   R1: a star more than 0.1 mag too red, probability of a showing double above 0.8;  R2: a star more than 0.1 too red, probability below 0.2;  R0: no star more than 0.05 too red, probability below 0.2.
number: ln of (middle speed of the group / middle speed of the same pairs on skies without hidden stars), differences between groups.
python3 -B wbm13_strong.py try      made-up skies only (what `main` and `blind` skies would show)
python3 -B wbm13_strong.py read     the real pairs"""
import sys, json
from wbm13_lib import *
Z = np.load(os.path.join(O13, "showing.npz")); C = np.load(os.path.join(O13, "red.npz")); GN = ("R0", "R2", "R1")


def groups(z):
    p, r = Z[z + "any"], C[z + "_red"]; st = C[z + "_gN"] > 4 * A0["canonical"]; ok = C[z + "_MGmin"] > 4; return {"R0": st & ok & (p < .2) & (r < .05), "R2": st & ok & (p < .2) & (r > .1), "R1": st & ok & (p > .8) & (r > .1)}


def lev(v, b, k):
    """ln middle of v over ln middle of the bare skies b, for the pairs k"""
    return float(np.median(np.log(np.maximum(v[k], 1e-4))) - np.median(np.log(np.maximum(b[:, k], 1e-4))))


def joint(d, e): w = {z: 1 / e[z] ** 2 for z in d}; t = sum(w.values()); return sum(w[z] * d[z] for z in d) / t, t ** -.5


bare = {z: sky("bare", z, "N", 48) for z in ZA}; G = {z: groups(z) for z in ZA}
print("pairs", {z: {n: int(k.sum()) for n, k in G[z].items()} for z in ZA})
def boot(v, b, g, k1, k2, n=200):
    r = np.random.default_rng(g); i, j = np.flatnonzero(k1), np.flatnonzero(k2); x = np.log(np.maximum(v, 1e-4)); return np.std([np.median(x[r.choice(i, len(i))]) - np.median(x[r.choice(j, len(j))]) for _ in range(n)], ddof=1)
def table(V, many):
    o = {}
    for a, b in (("R1", "R0"), ("R2", "R0"), ("R1", "R2")):
        d, e = {}, {}
        for z in ZA:
            if many: q = [lev(v, bare[z], G[z][a]) - lev(v, bare[z], G[z][b]) for v in V[z]]; d[z], e[z] = np.mean(q), np.std(q, ddof=1)
            else: d[z] = lev(V[z], bare[z], G[z][a]) - lev(V[z], bare[z], G[z][b]); e[z] = boot(V[z], None, 3, G[z][a], G[z][b])
        o[a + "-" + b] = dict(near=(d["U"], e["U"]), far=(d["R"], e["R"]), new=(d["N"], e["N"]), all=joint(d, e))
    return o
if __name__ == "__main__":
    sh = lambda o: [print("   %s  " % k, "  ".join("%s %+.3f +- %.3f" % (n, *x) for n, x in v.items())) for k, v in o.items()]
    for case in ("main", "blind", "more", "fewer"):
        V = {z: sky(case, z, "N", 48) for z in ZA}; print("made-up skies `%s` (one sky's error):" % case); sh(table(V, True)); print("   level of R0, near / far / new:", " ".join("%+.3f" % np.mean([lev(v, bare[z], G[z]["R0"]) for v in V[z]]) for z in ZA), "| of all strong pairs:", " ".join("%+.3f" % np.mean([lev(v, bare[z], C[z + "_gN"] > 4 * A0["canonical"]) for v in V[z]]) for z in ZA))
    if sys.argv[1] == "read":
        V = {z: real(z) for z in ZA}; o = table(V, False); print("REAL PAIRS"); sh(o); print("   level of R0, near / far / new:", " ".join("%+.3f" % lev(V[z], bare[z], G[z]["R0"]) for z in ZA), "| of all strong pairs:", " ".join("%+.3f" % lev(V[z], bare[z], C[z + "_gN"] > 4 * A0["canonical"]) for z in ZA))
        a, b, c = (o[k]["all"] for k in ("R1-R0", "R2-R0", "R1-R2")); w = "THE DOUBLES ARE THE FAST ONES" if a[0] >= 2.5 * a[1] and c[0] >= 2.5 * c[1] else "REDNESS ITSELF" if b[0] >= 2.5 * b[1] and c[0] < 2 * c[1] else "CANNOT TELL"; print("PART A:", w); json.dump(dict(word=w, **o), open(os.path.join(H13, "wbm13_strong.json"), "w"), indent=1)
