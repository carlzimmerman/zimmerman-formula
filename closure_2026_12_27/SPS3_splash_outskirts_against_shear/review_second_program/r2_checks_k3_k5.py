"""Checks K3 (pull solver vs SPS1 table) and K5 (R->1 as dM->0), timing."""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import r2_halomodel as hm
G, MSUN, KPC = hm.G, hm.MSUN, hm.KPC
a0 = 1.2e-10
for M, rsp in [(1e15, 2.0), (1e12, 0.3)]:
    r = 2 * rsp * 1000 * KPC
    y = G * M * MSUN / (r**2 * a0)
    x = hm.solve_x(1.0, y)
    print(f"K3 M={M:.0e} rsp={rsp} Mpc: M_lens(<2rsp)/M = {x/y:.3f}")
k = np.geomspace(1e-4, 200, 300); kh = k / hm.H
t = time.time()
R = hm.R_of_kz(0.3, 9.3603e-11, kh)
print("time per z", time.time() - t)
Rz = hm.R_of_kz(0.3, 9.3603e-11, kh, zero=True)
print("K5 zero extra max|R-1| =", np.max(abs(Rz - 1)))
Rs = hm.R_of_kz(0.3, 9.3603e-11 * 1e-12, kh)
print("K5 a0->1e-12 a0 max|R-1| =", np.max(abs(Rs - 1)))
for kk in [0.01, 0.1, 0.3, 1, 3, 10]:
    print(kk, np.interp(np.log(kk), np.log(k), R))
