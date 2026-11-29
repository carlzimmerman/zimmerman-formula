#!/usr/bin/env python3
"""JNC1 summary of jnc1_account.json for RESULT.md's accounting table (reads only this lane's JSON).
  nice -n 19 python3 -I -B jnc1_summary.py -> jnc1_summary.out
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, json
HERE = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(HERE, "jnc1_account.json"))); OUT = []
def P(s): print(s); OUT.append(s)
def rng(v, f="+.4f"): return f"[{min(v):{f}}, {max(v):{f}}]" if v else "none"
for ft in ("canonical", "alt"):
    for J in ("FZS1", "XJ1", "BJ1", "H"):
        R = d["rows"][ft][J]; q = [x["dQk"] for x in R]; zz = [x["dQzv"] for x in R]
        P(f"{ft} {J}: rows {len(R)}; charge at R_k / reference - 1 {rng(q)} (inward {sum(v > 1e-9 for v in q)}, outward {sum(v < -1e-9 for v in q)}); at R_zv {rng(zz)}")
        if J == "BJ1":
            u = [x for x in R if x["branch"] == "under"]; o = [x for x in R if x["branch"] == "over"]
            P(f"   under {len(u)}: at R_k {rng([x['dQk'] for x in u], '+.1e')}, at R_zv {rng([x['dQzv'] for x in u], '+.1e')}; "
              f"over {len(o)}: at R_k {rng([x['dQk'] for x in o])}, at R_zv {rng([x['dQzv'] for x in o])}, R_set/R_k {rng([x['Rs_Rk'] for x in o], '.2f')}")
    X = d["rows"][ft]["XJ1"]
    P(f"   XJ1 rows with t < 0.01: {sum(x['t'] < 0.01 for x in X)} (min t {min(x['t'] for x in X):.2e}); R_zv/R_k {rng([x['Rzv_Rk'] for x in X], '.2f')}")
    F = d["rows"][ft]["FZS1"]
    P(f"   FZS1 rows with |s - 1| <= 1e-3: {[(x['z'], x['k'], round(x['lMb'], 3), round(x['s'], 5)) for x in F if abs(x['s'] - 1) <= 1e-3]}")
    Hh = d["rows"][ft]["H"]
    P(f"   H distinct from XJ1 (R_h = R_zv < r_ta): {sum(x['distinct'] for x in Hh)} of {len(Hh)}")
open(os.path.join(HERE, "jnc1_summary.out"), "w").write("\n".join(OUT) + "\n")
