#!/usr/bin/env python3
"""LDR2 post hoc, no word: word D again with the need's grid opened downwards (0.02 to 40 in place of 0.25 to 40, whose floor caught one cell), and a check that the three classes do not move. python3 -W ignore -B ldr2_cells.py <foot> <class> | join -> tmp/cells_*.json, ldr2_cells.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
from ldr2_core import *; import ldr1_core; ldr1_core.NS_ = np.exp(np.linspace(np.log(.02), np.log(40), 24))
if __name__ == "__main__":
    if sys.argv[1] == "join":
        O = []; P = lambda s: (print(s), O.append(s)); P(__doc__.split("python3")[0])
        for f in FT:
            c = [x for n in CL for x in json.load(open(os.path.join(T2, f"cells_{f}_{n}.json")))]; P(f"[{f}]")
            for x in c: P(f"   {x['n']:7s} {x['m']:12s} q {x['q']:5.2f} [{x['lo']:.2f}, {x['hi']:.2f}]  hosts {x['hosts']:4d} pairs {x['pairs']:4d}  central speed {x['s']:.0f}")
            k = [x for x in c if x["m"] != "10.9-11.8"]; y = np.log([x["q"] for x in k]); e = np.array([x["e"] for x in k]); lm = np.array([x["lm"] for x in k]) - 11.2; ls = np.log(np.array([x["s"] for x in k]) / 200); I3 = np.array([[x["n"] == n for n in CL] for x in k], float); one = np.ones(len(k))
            for nm, A in (("class only", I3), ("class and mass", np.c_[I3, lm]), ("central speed only", np.c_[one, ls]), ("mass only", np.c_[one, lm]), ("speed and mass", np.c_[one, ls, lm])):
                w = 1 / e ** 2; C = np.linalg.inv(A.T @ (A * w[:, None])); b = C @ (A.T @ (w * y)); chi = float((w * (y - A @ b) ** 2).sum()); P(f"   {nm:20s} chi-square {chi:5.1f} for {len(k) - A.shape[1]}" + (f"; last coefficient {b[-1]:+.2f} +- {C[-1, -1] ** .5:.2f}" if nm != "class only" else "") + (f", power of speed {b[1]:+.2f} +- {C[1, 1] ** .5:.2f}" if nm == "speed and mass" else ""))
        open(os.path.join(H2, "ldr2_cells.out"), "w").write("\n".join(O) + "\n"); sys.exit()
    f, n = sys.argv[1:3]; S = sky("fresh"); LH = lnH(S, f); x = S["has"] & classes(S)[n]; inf = json.load(open(os.path.join(T2, "ka.json")))["infl"][CL.index(n)]; o = []
    for p, q in [(10.9, 11.8)] + list(zip(MB[:-1], MB[1:])):
        u = x & (S["lm"] >= p) & (S["lm"] < q)
        if u.sum() < 25: continue
        d, r = q_of(S, u, LH, f, inf, nb=100); o.append(dict(n=n, m=f"{p:.1f}-{q:.1f}", q=float(np.exp(d[0])), lo=float(np.exp(np.percentile(d[1:], 16))), hi=float(np.exp(np.percentile(d[1:], 84))), e=float(d[1:].std()), hosts=r["hosts"], pairs=r["pairs"], lm=float(S["lm"][r["H"]].mean()), s=float(S["sg"][r["H"]].mean())))
    json.dump(o, open(os.path.join(T2, f"cells_{f}_{n}.json"), "w"))
