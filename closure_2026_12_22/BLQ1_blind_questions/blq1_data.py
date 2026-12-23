#!/usr/bin/env python3
"""BLQ1: makes the scrubbed data tables for question 4 and the planted twin, and holds the two halves apart.
python3 -B blq1_data.py   Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import os, json, hashlib, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); D = os.path.join(REPO, "real_research", "data")
G = 4.30091e-6; LAM, RS = 1471.0, 2.9            # speed^2 per kpc and kpc in one scrubbed unit; no meaning
def load():
    M = {}; O = []
    for l in open(os.path.join(D, "SPARC_Lelli2016c.mrt")):
        q = l.split()
        if len(q) >= 18 and q[0] not in M:
            try: M[q[0]] = dict(inc=float(q[5]), L=float(q[7]) * 1e9, MHI=float(q[13]) * 1e9, Q=int(q[17]))
            except ValueError: pass
    for n, m in M.items():
        f = os.path.join(D, "sparc_data", n + "_rotmod.dat")
        if not os.path.exists(f) or m["Q"] > 2 or m["inc"] < 30: continue
        d = np.loadtxt(f, ndmin=2); r, V, e = d[:, 0], d[:, 1], d[:, 2]; k = (r > 0) & (V > 0) & (e < 0.1 * V)
        a = (0.5 * d[:, 4] * abs(d[:, 4]) + 0.7 * d[:, 5] * abs(d[:, 5])) / np.maximum(r, 1e-9); b = d[:, 3] * abs(d[:, 3]) / np.maximum(r, 1e-9); k &= (a > 0) & (a + b > 0)
        if k.sum() < 3 or m["MHI"] <= 0: continue
        O.append(dict(n=n, r=r[k] / RS, a=a[k] / LAM, b=b[k] / LAM, y=(V ** 2 / np.maximum(r, 1e-9))[k] / LAM, A=0.5 * m["L"] * G / LAM / RS ** 2, B=1.33 * m["MHI"] * G / LAM / RS ** 2))
    return O
half = lambda n: int(hashlib.sha256(("BLQ1" + n).encode()).hexdigest(), 16) % 2      # 0 shown, 1 held back
POWER = 1.5
def twin(O, seed=20261222, power=None):
    """the same places and maps, but y made from a known rule: y^2/(a1 + y) = a + b with a1 = 3.0 (A/(A+B))^POWER; errors 0.10 dex per object on y, 0.10 on a + b, 0.04 per point"""
    g = np.random.default_rng(seed); T = []
    for o in O:
        x = (o["a"] + o["b"]) * 10 ** g.normal(0, .1); a1 = 3.0 * (o["A"] / (o["A"] + o["B"])) ** (POWER if power is None else power); y = 0.5 * (x + np.sqrt(x * x + 4 * a1 * x)); T.append(dict(o, y=y * 10 ** (g.normal(0, .1) + g.normal(0, .04, len(y)))))
    return T
def table(O, f, seed):
    g = np.random.default_rng(seed); g.shuffle(O := list(O)); L = ["object r a b A B y"]
    for i, o in enumerate(O):
        L += [f"{i+1} " + " ".join(f"{v:.4g}" for v in (o["r"][j], o["a"][j], o["b"][j], o["A"], o["B"], o["y"][j])) for j in range(len(o["r"]))]
    open(f, "w").write("\n".join(L) + "\n"); return len(O), len(L) - 1
if __name__ == "__main__":
    O = load(); T = twin(O); Q = os.path.join(HERE, "questions"); s = [o for o in O if half(o["n"]) == 0]; t = [o for o in T if half(o["n"]) == 0]
    print("objects", len(O), "shown (objects, rows)", table(s, os.path.join(Q, "table_p.txt"), 11), "twin shown", table(t, os.path.join(Q, "table_m.txt"), 12), "held back", len(O) - len(s))
