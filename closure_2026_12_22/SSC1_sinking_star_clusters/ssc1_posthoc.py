#!/usr/bin/env python3
"""SSC1 POST HOC checks (D12), no word: (a) bins without the two brightest clusters; (b) all 33 clusters one by one, p(R | mass) from the pools;
(c) how much sinking is needed: friction of S times 1 to 12, of L times 0.67 to 3; canonical unless said.   kappa = 1/2 FITTED. Adopts nothing."""
import json, os
import numpy as np
from ssc1_compare import load, table, pval, SS, D0, HERE
d = json.load(open(os.path.join(HERE, "ssc1_data.json"))); B = d["bins"]; L, R = np.array(d["L_1e5"]) * 1e5, np.array(d["R_kpc"]) / 1.9; rng = np.random.default_rng(8); y = np.log([b[3] / 1.9 for b in B]); E = np.linspace(0, 2, 21)
def one(w, foot, var, use, boot=2000):
    """-2 ln L of the clusters one by one (histogram of R/Re in 20 cells, clusters of the pool within 0.3 in ln mass, one count per cell added), best s, p by drawing"""
    P = load(w, foot, var); best = None
    for s in SS:
        lm = np.log(P[s]["m"]); lp = []; Z = []
        for l, r in zip(L[use], R[use]):
            q = P[s]["P"][abs(lm - np.log(max(2 * l, 1.25e5))) < 0.3].ravel(); q = q[q < 2]; n = len(q); h = (np.histogram(q, E)[0] / 20 + 0.05); h = h / h.sum() / 0.1; lp.append(np.log(h[min(int(r / 0.1), 19)])); Z.append(np.log(h[np.minimum((q[rng.integers(0, n, boot)] / 0.1).astype(int), 19)]))
        t = -2 * sum(lp); z = -2 * np.sum(Z, 0)
        if best is None or t < best[0]: best = (t, s, float(np.mean(z >= t)))
    return best
if __name__ == "__main__":
    al = np.ones(len(L), bool); no2 = L < 4.82e5
    for foot in ("canonical", "alt"):
        T = {w: table(load(w, foot, "base"), [tuple(b[:3]) for b in B], 26.5, rng) for w in "LHS"}; full = {w: pval(T[w], y) for w in "LHS"}; Tn = {w: {s: (T[w][s][0][1:], T[w][s][1][1:], T[w][s][2][1:]) for s in SS} for w in "LHS"}; part = {w: pval(Tn[w], y[1:]) for w in "LHS"}
        for nm, q in (("all four bins", full), ("(a) without the two brightest", part)): print(f"{foot} {nm}: " + "; ".join(f"{w} p {q[w][0]:.3f} chi2 {q[w][3]:.1f} s {q[w][2]}" for w in "LHS") + f" | S worse than L by {q['S'][1] - q['L'][1]:.1f}, than H by {q['S'][1] - q['H'][1]:.1f}")
        for nm, u in (("(b) one by one, all 33", al), ("(b) one by one, without the two brightest", no2)): q = {w: one(w, foot, "base", u) for w in "LHS"}; print(f"{foot} {nm}: " + "; ".join(f"{w} p {q[w][2]:.3f} s {q[w][1]}" for w in "LHS") + f" | S worse than L by {q['S'][0] - q['L'][0]:.1f}, than H by {q['S'][0] - q['H'][0]:.1f}; L worse than H by {q['L'][0] - q['H'][0]:.1f}")
    for w, F in (("S", ("base", "ln1.5", "ln2", "ln3", "ln5", "ln8", "ln12")), ("H", ("ln0.67", "base", "ln1.5")), ("L", ("ln0.67", "base", "ln1.5", "ln2", "ln3"))):
        for v in F:
            if os.path.exists(os.path.join(D0, f"pool_{w}_canonical_{v}.npz")): p = pval(table(load(w, "canonical", v), [tuple(b[:3]) for b in B], 26.5, rng), y); q = one(w, "canonical", v, al); print(f"(c) {w}, friction x {v[2:] if v != 'base' else 1}: bins p {p[0]:.4f} chi2 {p[3]:.1f} (s {p[2]}), -2lnL {p[1]:.1f}; one by one p {q[2]:.3f}, -2lnL {q[0]:.1f} (s {q[1]})")
