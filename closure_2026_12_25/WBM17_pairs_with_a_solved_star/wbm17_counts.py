"""WBM17: counts, and the test on distances: the two parallaxes of a pair must agree within their errors if the solved star's place is honest. No speeds."""
from wbm17_lib import *
D = dict(np.load(OUT / "table.npz")); kin = np.where((D["ka"] == 1) | (D["kb"] == 1), 1, 2); y = P.G * D["M"] * P.MSUN / (D["s"] * P.KAU) ** 2 / W.A0["can"]; e = np.array([0, .5, 1, 2, 4, 10, 1e9]); z = D["zplx"]
f = lambda q: "%5d  scatter %.2f  beyond 3: %.3f" % (q.sum(), np.median(abs(z[q] - np.median(z[q]))) / .6745, np.mean(abs(z[q]) > 3))
for k, nm in ((1, "solved orbit in the main table"), (2, "short orbits only")):
    for w, fr in ((0, "near"), (1, "far")):
        q = (kin == k) & (D["far"] == w); print(nm, fr, f(q), "| errors under 0.10 and s > 2: ", np.histogram(y[q & (D["err"] < .1) & (D["s"] > 2)], e)[0])
        for a, b in (((0, 100), (100, 500), (500, 1000), (1000, 1500), (1500, 2000), (2000, 1e9)) if k == 1 else ((0, 3), (3, 10), (10, 30), (30, 100))): t = q & (D["per"] >= a) & (D["per"] < b); print("      period %5d to %5d d  %s" % (a, min(b, 99999), f(t) if t.sum() > 30 else t.sum()))
z7 = np.load(REPO / "_external_data/wbm7/pairs7.npz"); ks = [k for k in z7.files if "id1" in k or k.endswith("source_id1")]; z8 = np.load(OLD / "pairs8.npz"); me = list(zip(D["id1"].tolist(), D["id2"].tolist())); old = set()
for zz, ps in ((z8, [k for k in z8.files if k.endswith("id1")]), (z7, ks)):
    for k in ps: a, b = zz[k].tolist(), zz[k.replace("id1", "id2")].tolist(); old |= set(zip(a, b)) | set(zip(b, a))
print("read in an earlier lane (WBM2 to WBM14):", sum(m in old for m in me), "of", len(me), "; earlier lists hold", len(old) // 2)
g = (D["G2"] > 17); print("pairs with the fainter star beyond G 17:", int(g.sum()), "; both stars solved", int((D["sa"] & D["sb"]).sum()))
