"""ALS1, AFTER THE FACT: (a) the third paper on the same 147 galaxies (Li and others 2021, D 0.22 to 0.32, five interpolation rules); (b) how large a dipole do only 147 of our discs show, when misses are dealt out again and the best direction is picked? -> als1_after.out"""
from als1_lib import *
for ft in ("canonical", "alt"):
    Q = sets(ft)
    for k, l, b_, D0, e0 in (("standard", 155.97, -12.65, .32, .03), ("simple", 172.53, -15.76, .26, .04), ("toy", 198.83, -19.46, .22, .05), ("exponential", 160.90, -13.13, .31, .04), ("RAR", 171.42, -15.44, .27, .04)):
        p = gal(l, b_); f = fit(Q, lambda q: [q.u @ p, q.y], nb=200, side=80.); D, s = f["b"][0] * np.log(10), f["err"][0] * np.log(10); t = np.sqrt(s * s + .028 ** 2 + e0 ** 2); say(f"{ft:9s} Li 2021, {k:11s} claim {D0:.2f} +- {e0:.2f}: here {D:+.3f} +- {s:.3f}, {(D0 - D) / t:.1f} errors below (0.028 and the claim's error counted)")
    if ft == "canonical":
        E, R, X = table_(Q, lambda q: list(q.u.T)); rng = np.random.default_rng(4); A = []
        for _ in range(2000): i = rng.choice(len(E), 147, replace=False); A.append(np.linalg.norm(np.linalg.lstsq(R[i], E[i][rng.permutation(147)], rcond=None)[0]) * np.log(10))
        say(f"147 of our discs, misses dealt out again, best direction picked: size of dipole, middle {np.median(A):.2f}, 95 per cent {np.quantile(A, .95):.2f}; 0.25 or more in {np.mean(np.array(A) >= .25):.2f} of the tries")
save("als1_after.out")
