"""WGH1, after the fact, sets no word: the score without the widest pairs (as MGP1 did), and the weight at which each verdict would turn. python3 -B wgh1_after.py -> wgh1_after.out"""
from wgh1_score import *; J = json.load(open(HERE + "/wgh1_real.json"))["all"]; al, er = J["alpha"], J["total"]; z = np.load(OUTD + "/score.npz"); D, p = z["D"], np.log(z["p"]); lp = p - p[:, :, :1]; L = []; f3 = lambda x: x[..., :3]
def low(i, t, k, a, s, g=lambda x: x): return min([score(g(D[r, k, 0]), g(D[r, k, 1]), g(lp[i, 0, t, k]), a, s) for r in range(len(DR))] + [score(g(D[0, k, 0]), g(D[0, k, 1]), g(lp[i, r, t, k]), a, s) for r in range(1, len(FR))])
def both(i, t, a, s, g=lambda x: x): v = [low(i, t, k, a, s, g) for k in SD]; return min(v[0], np.mean(v[1:]))
a, s = .5 * math.log(al), .5 * er / al
for i, f in enumerate(FT): L.append(f"{f}, without the widest ring (350 to 500 kpc), weakest row, milder of draw and mean: " + ", ".join(f"mu_K {m}: {both(i, t, a, s, f3):.2f}" for t, m in enumerate(MS[1:], 1)))
for i, f in enumerate(FT):
    x = {}
    for t, m in ((1, 0), (3, .76), (4, .95), (5, 2)): g = np.arange(.7, 2.6, .01); v = np.array([both(i, t, .5 * math.log(b), .5 * er / al) for b in g]); x[m] = (g[v >= 5].max(), v.min(), g[v.argmin()])
    L.append(f"{f}: at the same relative error, ruled out while alpha is below " + ", ".join(f"{x[m][0]:.2f} (mu_K {m})" for m in x) + "; lowest score at any weight from 0.7 to 2.6: " + ", ".join(f"{x[m][1]:.2f} at {x[m][2]:.2f} (mu_K {m})" for m in x))
g = np.arange(.7, 2.6, .01); n = np.array([score(D[0, 0, 0], D[0, 0, 1], np.zeros(4), .5 * math.log(b), .5 * er / al) for b in g]); L.append(f"no slow fall: best at alpha {g[n.argmin()]:.2f}; strained above {g[(n >= 3) & (g > 1)].min():.2f}"); L.append(f"weight the slow fall at mu_K 0 asks for (best A, main row, published draw): " + ", ".join(f"{f} {math.exp(2 * np.average(D[0, 0, 0] - lp[i, 0, 1, 0], weights=1 / (D[0, 0, 1] ** 2 + .05 ** 2))):.2f}" for i, f in enumerate(FT)) + f"; the measured weight is {al:.2f} +- {er:.2f}")
print("\n".join(L)); open(HERE + "/wgh1_after.out", "w").write("\n".join(L) + "\n")
