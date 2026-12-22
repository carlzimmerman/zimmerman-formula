"""RLH1: own equilibrium temperature of gas of hydrogen and helium under the ultraviolet background, against the published table. Usage: python3 -I rlh1_temperature.py
Rates: Hui & Gnedin 1997, Katz, Weinberg & Hernquist 1996; background rates: Haardt & Madau 2012 (z = 0); HM01 hydrogen rate from Rahmati et al. 2013, its other rates scaled with it."""
import math, os
import numpy as np
from scipy.optimize import brentq
E = 1.602e-12; K = 1.380649e-16; Y = .0825
BG = {"HM12": (2.28e-14, 8.89e-14 * E, 1.24e-14, 1.12e-13 * E, 5.55e-16, 1.14e-14 * E)}; q = 8.34 / 2.28; BG["HM01"] = tuple(z * q for z in BG["HM12"])
def rates(T):
    s = 1 + math.sqrt(T / 1e5); l1, l2, l3 = 315614 / T, 570670 / T, 1263030 / T; rec = lambda l: 1.269e-13 * l ** 1.503 / (1 + (l / .522) ** .47) ** 1.923; rcool = lambda l: 1.778e-29 * T * l ** 1.965 / (1 + (l / .541) ** .502) ** 2.697
    aH, aHe, aHeII = rec(l1), 3e-14 * l2 ** .654 + 1.9e-3 * T ** -1.5 * math.exp(-470000 / T) * (1 + .3 * math.exp(-94000 / T)), 2 * rec(l3); r = math.sqrt(T)
    return aH, aHe, aHeII, 1.17e-10 * r * math.exp(-157809 / T) / s, 2.38e-11 * r * math.exp(-285335 / T) / s, 5.68e-12 * r * math.exp(-631515 / T) / s, rcool(l1), 1.5 * K * T * aHe, 8 * rcool(l3)
def net(T, n, bg, shield=1.):                                                                        # heating minus cooling per volume
    G1, h1, G2, h2, G3, h3 = (z * shield for z in bg); aH, a2, a3, b1, b2, b3, c1, c2, c3 = rates(T); ne = n
    for _ in range(200):
        x = aH / (aH + b1 + G1 / ne); u = (b2 + G2 / ne) / a2; w = (b3 + G3 / ne) / a3; he1 = 1 / (1 + u * (1 + w)); he2 = u * he1; he3 = w * he2; new = n * (1 - x) + n * Y * (he2 + 2 * he3); ne, old = .5 * (ne + new), ne
        if abs(ne / old - 1) < 1e-10: break
    H1, H2, He1, He2, He3 = n * x, n * (1 - x), n * Y * he1, n * Y * he2, n * Y * he3; s = 1 + math.sqrt(T / 1e5); r = math.sqrt(T); gff = 1.1 + .34 * math.exp(-(5.5 - math.log10(T)) ** 2 / 3)
    cool = c1 * ne * H2 + c2 * ne * He2 + c3 * ne * He3 + 1.24e-13 * T ** -1.5 * math.exp(-470000 / T) * (1 + .3 * math.exp(-94000 / T)) * ne * He2
    cool += (7.5e-19 * math.exp(-118348 / T) * H1 + 5.54e-17 * T ** -.397 * math.exp(-473638 / T) * He2 + 1.27e-21 * r * math.exp(-157809 / T) * H1 + 9.38e-22 * r * math.exp(-285335 / T) * He1 + 4.95e-22 * r * math.exp(-631515 / T) * He2) * ne / s
    cool += 1.42e-27 * gff * r * (H2 + He2 + 4 * He3) * ne + 5.41e-36 * ne * (T - 2.725); heat = H1 * h1 + He1 * h2 + He2 * h3; return heat - cool, 1.5 * (n * (1 + Y) + ne) * K * T / max(cool, 1e-60) / 3.156e16, x
if __name__ == "__main__":
    t = np.loadtxt(os.path.join(os.path.dirname(os.path.abspath(__file__)), "gas_curve.tsv")); print("log n   table T    own T, HM01-like   own T, HM12   cooling time Gyr (HM12)")
    for a, b in t[::2]:
        if a < -4.5: continue
        T = {k: brentq(lambda z: net(z, 10 ** a, BG[k])[0], 3e3, 2e5) for k in BG}; print(f"{a:5.1f}  {10 ** b:8.0f}   {T['HM01']:8.0f} ({T['HM01'] / 10 ** b:.2f})   {T['HM12']:8.0f} ({T['HM12'] / 10 ** b:.2f})   {net(T['HM12'], 10 ** a, BG['HM12'])[1]:.3g}")
