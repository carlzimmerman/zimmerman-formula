#!/usr/bin/env python3
"""LDR3 halo-line check: does the shared library give the lane's own line back, and do the mass definitions convert as they should? kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
from hl_lib import *; import time
if __name__ == "__main__":
    for nm in "BC":
        S = simx(nm, 0.); t = time.time(); q = fitline(S, nm)[0]; l = json.load(open(os.path.join(T3, f"line_sim_{nm}_0_2650_-11.json")))["canonical"][0]; print(f"{nm}, no extra noise: a {q[0]:+.4f} b {q[1]:+.4f}; the lane's file {l[0]:+.4f} {l[1]:+.4f}; {time.time() - t:.0f} s", flush=True)
    for k in ("200m", "200c", "100c"): print(k, "12, 13, 14 -> virial at z = 0.1:", np.round(tovir([12., 13., 14.], k), 3))
