import os, sys, json, math, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
EVP1 = os.path.abspath(os.path.join(HERE, "..", "..", "..", "closure_2026_12_28", "EVP1_every_part_at_once"))
sys.path.insert(0, EVP1)
import evp1_lib as E

src = json.load(open(os.path.join(EVP1, "evp1_search_canonical.json")))["with row 1b, without part 7"]["set"]
P = dict(src)
t0 = time.time(); g, v = E.grade(P, "canonical", raw=True); print("full grade seconds:", round(time.time() - t0, 2))
print({k: round(float(g[k]), 4) for k in E.NAMES})

# supply sensitivity of part 1: constant X
for X in (0.0, 0.05, 0.2, 1.0, 3.0, 10.35, 100.0, np.inf):
    Q = dict(P, X0=X, a=0.0, b=0.0)
    t0 = time.time()
    p1 = E.part1(Q, "canonical")
    p1b = E.part1b(Q, "canonical")
    print(f"X={X:8.2f}  p1={p1:.4f} ({p1/0.066:.3f} of line)  p1b mean={p1b[1]:+.4f} n>2e={p1b[3]}  ({round(time.time()-t0,2)}s)")
