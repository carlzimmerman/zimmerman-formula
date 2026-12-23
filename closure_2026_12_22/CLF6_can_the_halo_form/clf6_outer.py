"""CLF6: where the charge ends up, inside and outside the edge. No word. python3 -B clf6_outer.py -> .out"""
from clf6_grid import *
L = []; P = lambda t: (L.append(t), print(t)); RR = np.array([20, 40, 60, 80, 100, 150, 200, 300, 400, 600.])
P("Charge inside r in units of M_b (59.5 fell in or is still falling). Averaged over the end state's shells, today. 'law' is the charge the law asks for inside the edge."); P(f"{'run':34s} edge  law  | " + " ".join(f"{x:6.0f}" for x in RR) + " kpc")
for k, (M, f, m, model, kw) in jobs().items():
    r = k.split("_")[0]
    if r not in ("main", "none", "one") or not os.path.exists(os.path.join(OUT, k + ".npz")): continue
    z = np.load(os.path.join(OUT, k + ".npz")); q = np.array([np.sum(z["r"] < x) for x in RR]) * float(z["m"]) / M; ed, qe = edges(f, 0.8, m, [M])[0]
    P(f"{k:34s} {ed:4.0f} {qe:5.1f} | " + " ".join(f"{x:6.1f}" for x in q))
open(os.path.join(HERE, "clf6_outer.out"), "w").write("\n".join(L) + "\n")
