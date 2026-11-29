"""HRE1 independent check of T-S (no sympy algebra reused): random smooth positive M(r) profiles with falling segments,
slaved polarization r^2 K P = M r^2/(r^2+M) (static, G = a0 = 1, K = 4 pi), div P and N_dust by finite differences on a
fine grid. Count grid points with div P <= 0 and N_dust >= 0 (T-S says: none). Seeded, deterministic.
Usage: nice -n 19 python3 -I -B hre1_check.py OUT.json
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import sys, json, math
import numpy as np
rng = np.random.default_rng(20261122)
res = {"profiles": 0, "points_divP_le0": 0, "violations": 0, "min_margin": None}
mins = []
for i in range(400):
    r = np.linspace(0.5, 50.0, 20001)
    amp = rng.uniform(0.05, 0.9, 4); kk = rng.uniform(0.1, 2.0, 4); ph = rng.uniform(0, 6.3, 4)
    base = rng.uniform(1.0, 30.0)
    M = base * (1 + sum(a * np.sin(k * r + p) for a, k, p in zip(amp, kk, ph)) / (1 + amp.sum()))   # positive, wiggles up and down
    q = M * r**2 / (r**2 + M)                          # r^2 K P (polarization charge enclosed)
    Mp = np.gradient(M, r); qp = np.gradient(q, r)
    KdivP_r2 = qp; KNd_r2 = Mp - qp
    sel = (KdivP_r2 <= 0)[5:-5]; nd = KNd_r2[5:-5][sel]
    res["profiles"] += 1; res["points_divP_le0"] += int(sel.sum()); res["violations"] += int((nd >= 0).sum())
    if nd.size: mins.append(float(nd.max()))
res["max_KNd_r2_where_divP_le0"] = max(mins)
res["word"] = "T-S CONFIRMED" if res["violations"] == 0 else "T-S VIOLATED"
print(json.dumps(res, indent=1))
json.dump(res, open(sys.argv[1], "w"), indent=1)
