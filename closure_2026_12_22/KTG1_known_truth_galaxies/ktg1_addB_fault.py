"""KTG1 addendum B, after the fact: which part of the paper's way keeps the fast stars from spoiling the pull? h277's own stars, whole ring, true 53.8. Carries no word.   python3 -B ktg1_addB_fault.py DATA        kappa = 1/2, 5.41, L* FITTED; footings never pooled; adopts nothing."""
import sys
src = open("ktg1_addB.py").read(); src = src[:src.index('if MODE == "bk1":')]; sys.argv = [sys.argv[0], sys.argv[1], "none"]; exec(src)
Q = np.load(D + "/h277_snapshot/stars.npz"); s = C.cyl(Q["x"].T.astype(float), Q["v"].T.astype(float), {}); s["age"] = Q["age"]; b = ring({a: s[a] for a in ("R", "z", "vz", "th", "age")}); z = b["z"] - np.median(b["z"][np.abs(b["z"]) < 1]); L = []; full = src
def hist(k): return np.histogram2d(np.abs(z[k]), np.abs(b["vz"][k]), (ZE, VE))[0]
old = b["age"] > 1; bins = [(1, 3), (3, 5), (5, 7), (7, 9), (9, 14)]
for lab, po in (("with the fast-star share", "(-9, 0)"), ("without it", "(-9, -8.99)")):
    exec(full[full.index("def fit("):full.index("def grid(")].replace("(-9, 0)", po).replace("[-3.]", "[-8.995]" if po != "(-9, 0)" else "[-3.]")); one = float(K(fit(hist(old), 1, 200.))); hs = [hist((b["age"] >= a) & (b["age"] < c)) for a, c in bins]; k = [float(K(fit(h, 1, 100.))) for h in hs]; L.append(f"{lab:<26} all stars as one population: {one:.0f}; split by age, averaged: {np.average(k, weights=[h.sum() for h in hs]):.0f}  (" + " ".join(f"{x:.0f}" for x in k) + ")")
print("\n".join(L)); open("ktg1_addB_fault.out", "w").write("\n".join(L) + "\n")
