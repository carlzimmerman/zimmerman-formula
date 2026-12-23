#!/usr/bin/env python3
"""THQ1 after the fact: how much of the word hangs on the spread? Written after the main count was read. Changes no word.
  python3 -B thq1_after.py [row]
a  as frozen;  b  the spread left out;  c  spread one-sided as in DSC2: only a model that spreads more than the discs do is charged
Every way gets its own limits and ranges from the same 40 made-up samples per truth as the main count.
Information only. Adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* FITTED; not theory closed."""
import sys, os, json
sys.dont_write_bytecode = True
import thq1 as H, numpy as np


def one_sided(b, T, V):
    """a step whose discs spread more than the model says does not count in the spread; settled by turns, for every star-mass error apart"""
    best = None
    full = b.S0f, b.Jf, b.Qf, b.eg
    for i in range(0, len(b.eg), 2):
        b.S0f, b.Jf, b.Qf, b.eg = (a[i:i + 1] for a in full)
        q = b.fit(T, V, (0, 2))
        for _ in range(8):
            U = V.copy()
            on = q["r"][:, 1] < 0
            U[~on, 1, :] = U[~on, :, 1] = 0
            U[~on, 1, 1] = 1e6
            q2 = b.fit(T, U)
            if (np.sign(q2["r"][:, 1]) == np.sign(q["r"][:, 1])).all():
                q = q2
                break
            q = q2
        if best is None or q["C"] < best["C"]:
            best = q
    b.S0f, b.Jf, b.Qf, b.eg = full
    return best


WAY = dict(a=lambda b, T, V: b.fit(T, V), b=lambda b, T, V: b.fit(T, V, (0, 2)), c=one_sided)
NAME = dict(a="as frozen", b="the spread left out", c="spread one-sided")
if __name__ == "__main__":
    say, row = H.P.Out(), sys.argv[1] if len(sys.argv) > 1 else "main"
    H.skies()
    lab, t, st, B = H.setup(row)
    F = {w: {m: [] for m in B} for w in WAY}
    for a, tr in enumerate(B):
        for i in range(40):
            v, eps = B[tr].fake(np.random.default_rng([700 + (0 if row == "main" else int(row[1:])), a, i]))
            S = {m: H.seen(B[m], v, eps) for m in B if not (tr[:3] == "law" and m[:3] == "law" and m != tr)}
            for w in WAY:
                F[w][tr].append({m: WAY[w](B[m], *s)["C"] for m, s in S.items()})
    R = {}
    say(f"{row}: {lab}; after the fact, changes no word")
    for w in WAY:
        L = H.limits(F[w])
        Q = {m: WAY[w](b, *H.seen(b, t["v"])) for m, b in B.items()}
        C = {m: q["C"] for m, q in Q.items()}
        say(f" {NAME[w]}: " + "; ".join(f"{m} C {C[m]:.1f} (99: {L[m]['p99']:.1f}, 99.9: {L[m]['p999']:.1f}), star-mass error {Q[m]['e']:.2f}, penalties {Q[m]['pen']:.1f}" for m in B))
        for m in B:
            say(f"    {m:14s} unknowns " + " ".join(f"{k} {x:+.1f}" for k, x in zip(B[m].keys, Q[m]["z"])))
        R[w] = dict(C=C, e={m: q["e"] for m, q in Q.items()})
        for ft in H.FTS:
            o = R[w][ft] = H.words(C, F[w], L, ft)
            say(f"   [{ft}] " + "; ".join(f"G({m}) {o[m]['G']:+.1f} (law true {o[m]['law_true'][0]:+.0f} to {o[m]['law_true'][2]:+.0f}, sky true {o[m]['sky_true'][0]:+.0f} to {o[m]['sky_true'][2]:+.0f}) {o[m]['word']}" for m in ("simba", "um")) + f"; would read: {o['word']}")
    H.save(R, say, "thq1_after_" + row)
