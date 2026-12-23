"""KTP1 amendment A2, point 6, no vote: P from pairs of two central galaxies only, and from pairs with a satellite. First kick, five seeds of the mock sky. python3 -B ktp1_central.py. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from ktp1_lib import *; O = X + "/out"; D = dict(np.load(X + "/desi.npz")); D["W"] = 1000.; c = ML.simbase()["cen"]; L = []; NS = 5
def one(f, m):
    z = np.load(f"{O}/main_{f}_{'none' if m is None else m}.npz"); B = np.zeros((len(z["x"]), 12)); B[:, :6] = z["x"]; B[:, 10] = z["alive"]; r = []
    for k in range(1, NS + 1):
        q = sky(B, float(z["a"]), seed=k); two = c[q["a"]] & c[q["b"]]; row = []
        for s in (two, ~two): T = dict({x: q[x][s] for x in ("R", "dv", "l1", "l2")}, W=1000.); row.append(ML.widths(T, ML.weights(T, D))[0][0])
        r.append(row + [[(two & (q["R"] >= ML.RG[i]) & (q["R"] < ML.RG[i + 1])).sum() / max(((q["R"] >= ML.RG[i]) & (q["R"] < ML.RG[i + 1])).sum(), 1) for i in range(4)]])
    return np.array(r)
t = lambda x, p=0: " ".join(f"{v:.{p}f}" for v in x); n = one("canonical", None); L.append(f"no slow fall: two centrals {t(n[:, 0].mean(0))} km/s, with a satellite {t(n[:, 1].mean(0))}; share of pairs of two centrals per ring {t(n[:, 2].mean(0), 2)}")
for f in FT:
    for m in (0, WIN[f], 2):
        w = one(f, m); r = w[:, :2] / n[:, :2]; L.append(f"{f} mu_K {m}: P two centrals {t(w[:, 0].mean(0) / n[:, 0].mean(0), 2)} (+- {t(r[:, 0].std(0, ddof=1) / NS ** .5, 2)}); with a satellite {t(w[:, 1].mean(0) / n[:, 1].mean(0), 2)} (+- {t(r[:, 1].std(0, ddof=1) / NS ** .5, 2)}); share of two centrals {t(w[:, 2].mean(0), 2)}")
print("\n".join(L)); open(HERE + "/ktp1_central.out", "w").write("\n".join(L) + "\n")
