#!/usr/bin/env python3
"""ENV3 step 4, section 6: do we understand the rule? Predicted light bending of list V8 = measured ALL less (made ALL less made list); against the measured list, joined over the bins, three ranges. Errors: 60 sky patches (same draws for ALL and list, so the overlap is in them) and the quarters of the made sky.
nice -n 10 python3 -B env3_rule.py -> env3_rule.out, .json (after env3_check.py). Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from env3_stack import *
P = Out("env3_rule"); RES = {}; P(__doc__.split("\n")[0]); J = json.load(open(os.path.join(HERE, "env3_check.json"))); A = J["use_A"]; info = J["word"] == "NOT GOOD ENOUGH"; Q = measured(); ya, ea = prof(Q["all"]); yl, el = prof(Q["list"]); c = 1 / el ** 2; da, dl = draws(Q["all"]), draws(Q["list"]); P(f"section 5 said {J['word']}; factor on the surroundings used here: {A:.3f}")
def rule(A, title, **k):
    M = made(Q, **k); f = lambda s, i: M[s, "own"][i] + M[s, "star"][i] + A * M[s, "sur"][i]; D, Dq = f("all", 0) - f("list", 0), f("all", 1) - f("list", 1); pr = ya - D; p, m, a = ranges(pr, c), ranges(yl, c), ranges(ya, c); es = half(ranges(da - dl, c)); em = spread(np.array([[ranges(Dq[i, j], c) for j in range(4)] for i in range(3)])); e = np.hypot(es, em); n = (p - m) / e
    small = e <= .20 * a; w = "RULE NOT UNDERSTOOD" if np.any(np.abs(n) > 3) else "RULE UNDERSTOOD" if np.all(np.abs(n) <= 2) and np.all(small) else "CANNOT TELL"; P(f"\n{title}: {w}")
    for i, q in enumerate(KN): P(f"   {q:7s} measured ALL {a[i]:.2f}; made ALL {ranges(f('all', 0), c)[i]:.2f}, made list {ranges(f('list', 0), c)[i]:.2f}; predicted list {p[i]:.2f}, measured list {m[i]:.2f}: difference {p[i] - m[i]:+.2f} +- {e[i]:.2f} (sky {es[i]:.2f}, made sky {em[i]:.2f}) = {n[i]:+.1f} errors; error over ALL {e[i] / a[i]:.2f}")
    return dict(pred=p, meas=m, all=a, err=e, n=n, word=w), pr, M
R, pr, M = rule(A, "MAIN"); RES["main"] = R; RES["word"] = R["word"] if not info else "(information only) " + R["word"]
for b in range(4): r = ranges(pr[b:b + 1], c[b:b + 1]), ranges(yl[b:b + 1], c[b:b + 1]); P(f"   bin {b + 1}: predicted | measured  " + "   ".join(f"{q} {r[0][i]:.2f} | {r[1][i]:.2f}" for i, q in enumerate(KN)))
P("\nThe list itself, made sky directly (own halo, stars, surroundings) against measured, joined over bins: " + ", ".join(f"{q} {v:.2f} | {x:.2f} +- {z:.2f}" for q, v, x, z in zip(KN, ranges(M["list", "own"][0] + M["list", "star"][0] + A * M["list", "sur"][0], c), ranges(yl, c), half(ranges(dl, c)))))
P("\nRows, no word of the lane")
for t, k, a in (("satellites not cut", dict(uncut=True), A), ("matter outside halos left out", dict(light=1.), A), ("concentration 0.8", dict(cf=.8), A), ("concentration 1.2", dict(cf=1.2), A)) + (() if A == 1 else (("no factor", {}, 1.),)) + (((f"with the factor {J['A']:.3f} of section 5 although it did not pass", {}, J["A"]),) if info else ()): RES[t] = rule(a, t, **k)[0]
P(f"\nSECTION 6: {RES['word']}"); P.save(RES)
