"""CLF1 part C, second program: pulls disc by disc against the first program's (edges.npz), and the words side by side. Line: medians within 30 per cent and the same word at k_max. CLF1_SCRATCH=<folder of fitA.py's second_*.npz> python3 -B second/compare.py"""
import os, sys, re, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); SC = os.environ["CLF1_SCRATCH"]; Z = np.load(H + "/../edges.npz"); KS = list(Z["KS"]); L = []; bad = 0
word = lambda p, pat: re.search(pat, open(p).read()).group(1)
for i, f in enumerate(("canonical", "alt")):
    for k in ("1.5", "2", "3"):
        s = np.load(f"{SC}/second_{f}_{k}.npz"); j = KS.index(float(k)); a = np.linalg.norm(Z["dA"][:, :, j, i].astype(float), axis=2); c = Z["nc"][:, :, j] > 0; m = np.array([np.median(x[y]) if y.any() else 0 for x, y in zip(a, c)]); b = (m > 0) & (s["med"] > 0); r = s["med"][b] / m[b]
        w1 = word(f"{H}/../clf1_fit_C{k}_real_{f}.out", r"WORD \w+ \| C k [\d.]+: ([A-Z ]+?)  "); w2 = word(f"{H}/fit_{f}_k{k}.out", r"SECOND PROGRAM WORD \w+ k [\d.]+: ([A-Z ]+?)  "); ok = abs(np.median(r) - 1) < 0.3 and w1 == w2; vote = k == "2"; bad += vote and not ok
        L.append(f"{f} k {k}: {int(b.sum())} discs covered in both; second pull over first, median {np.median(r):.3f} (16/84 per cent {np.percentile(r,16):.2f}, {np.percentile(r,84):.2f}); word {w1} / second {w2}" + (f"  -> k_max {'STANDS' if ok else 'FRAGILE'}" if vote else ""))
print("\n".join(L)); open(H + "/compare.out", "w").write("\n".join(L) + "\n"); sys.exit(bad > 0)
