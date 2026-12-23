#!/usr/bin/env python3
"""LGL1 step 8, after the reading (sets no word): how unusual the measured D is if the law or simulated halos were true; the second word in every row; law and halos with the same freedom; how sure the signal itself is; how many lenses would settle it. python3 -W ignore -B lgl1_after.py -> lgl1_after.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
from lgl1_real import *; O.clear()
if __name__ == "__main__":
    P(__doc__.split("python3")[0]); s = Set(); e = errors(s); y = s.signal(); j0 = int(np.argmin(abs(GB))); at = lambda q: int(np.argmin(abs(GA - np.log(q)))); H = {k: halos(s, no=k) for k in ("0", "0.1", "0.2")}; J = json.load(open(os.path.join(HG, "lgl1_real.json"))); w = 1 / cut_(e, MAINR) ** 2; v = cut_(y, MAINR); P(f"signal against none: chi-square {(v * v * w).sum():.0f} for 20")
    for f in FT:
        G = s.law(f, heldof(s, f)); r = np.random.default_rng(8); D0 = J[f]["main"]["D"]; P(f"\n[{f}] measured D {D0:+.1f}")
        def tries(t_, n, k=1.):
            q = []
            for _ in range(n): Y = G[at(t_), int(np.argmin(abs(GB - r.normal(0, SB))))] if isinstance(t_, float) else H[t_] * (1 + r.normal(0, SA)); E = e / np.sqrt(k); j = judge(Y + E * r.standard_normal(e.shape), E, G, [H["0"], H["0.1"]]); q.append((j["D"], j["word"]))
            return np.array([a for a, _ in q]), np.array([b for _, b in q])
        for t_ in (.69, .76, 1., "0", "0.1", "0.2"):
            d, _ = tries(t_, 1500); P(f"  truth {('law, level %.2f' % t_) if isinstance(t_, float) else 'halos, %s dex' % t_:18s} D as low {np.mean(d <= D0):.3f}, as high {np.mean(d >= D0):.3f}, within 2 of it {np.mean(abs(d - D0) < 2):.3f}")
        a, b, c = fit(y, e, G, list(MAINR)); g0 = ((v[None] - cut_(G[:, j0], MAINR)) ** 2 * w).sum(1); g1 = ((v[None, None] - cut_(G, MAINR)) ** 2 * w).sum(-1); P(f"  same freedom, noise only: law with a free level {g0.min():.1f} (19), law with free level and slope {g1.min():.1f} (18); " + "; ".join(f"halos {k} dex with a free level {((v - (A := (v * cut_(h, MAINR) * w).sum() / (cut_(h, MAINR) ** 2 * w).sum()) * cut_(h, MAINR)) ** 2 * w).sum():.1f} (19, at {A:.2f})" for k, h in H.items()))
        P(f"  second word (stars alone less stars and gas, chi-square): main {J[f]['main']['stars'] - J[f]['main']['both']:+.1f}; rows: " + ", ".join(f"{k}: {x['stars'] - x['both']:+.1f}" for k, x in J[f]["rows"].items()))
        P("  with more lenses of the same kind, right word if law 0.76 / halos 0 dex / halos 0.1 dex are true: " + "; ".join(f"{k} times: " + " / ".join(f"{np.mean(tries(t_, 300, k)[1] == x):.2f}" for t_, x in ((.76, "ONE CURVE OF THE LAW"), ("0", "ORDINARY HALOS"), ("0.1", "ORDINARY HALOS"))) for k in (1, 2, 4)))
    open(os.path.join(HG, "lgl1_after.out"), "w").write("\n".join(O) + "\n")
