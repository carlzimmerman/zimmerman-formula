#!/usr/bin/env python3
"""SLQ1, known answer 4: the class map's own balance solver (its scratch script, copied here line by line for `solve`, `system` and `prof`) against slq1_lib.balance on the map's three systems. Input: NWT33's MAP.tsv. Information only."""
import os, csv, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROWS = list(csv.DictReader(open(os.path.join(HERE, "..", "..", "closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT33_wanted_share", "MAP.tsv")), delimiter="\t"))
G, RC0, CF = 4.30092e-6, 136.0, 5.41 / 6.41; mn = lambda x: np.log1p(x) - x / (1 + x); rc = lambda z: RC0 * (0.315 * (1 + z) ** 3 + 0.685); NODE = np.arange(-1, 7.01, 1.0); r = np.geomspace(3, 6000, 500)
CEN = {"canonical": (4.56, 2.79, 2.89), "alt": (4.87, 2.78, 2.89)}
def lump(M, r, z): c = 5.71 * (M / (2e12 / 0.7)) ** -0.084 * (1 + z) ** -0.47; R = (3 * M / (800 * math.pi * rc(z))) ** (1 / 3); return CF * M * mn(np.minimum(r, R) * c / R) / mn(c)
def Rd(M, z, d): x = np.geomspace(10, 5000, 4000); return float(np.interp(-d, -(lump(M, x, z) / CF) / (4 / 3 * np.pi * x ** 3 * rc(z)), x))
def system(f, s, ws, z):
    o = []
    for w, d in ws: q = [x for x in ROWS if x["footing"] == f and x["law"] == "law" and x["system"].startswith(s) and x["where"].startswith(w)][0]; M = 10 ** float(q["lg_M200"]); R = d * Rd(M, z, 500) if s == "X-COP" else Rd(M, z, d); C = float(q["share"]) * float(lump(M, R, z)); o.append((R, C, C / float(q["cold_per_Mb"])))
    return np.array(o)
def prof(a): x, y = np.log(a[:, 0]), np.log(a[:, 2]); s0 = (y[1] - y[0]) / (x[1] - x[0]); s1 = (y[-1] - y[-2]) / (x[-1] - x[-2]); l = np.log(r); m = np.interp(l, x, y); m = np.where(l < x[0], y[0] + s0 * (l - x[0]), m); return np.exp(np.where(l > x[-1], y[-1] + s1 * (l - x[-1]), m))
def solve(lc, lr0, Mb):
    lr = lr0; Mc = 4 / 3 * np.pi * r[0] ** 3 * RC0 * math.exp(lr0); out = np.empty(len(r)); out[0] = Mc
    for i in range(1, len(r)):
        dr = r[i] - r[i - 1]; c2 = math.exp(2 * np.interp(lr / math.log(10), NODE, lc)); m = .5 * (Mb[i] + Mb[i - 1]) + Mc; lr = max(lr - G * m * dr / (r[i] * r[i - 1]) / c2, -30); Mc += 4 * np.pi / 3 * (r[i] ** 3 - r[i - 1] ** 3) * RC0 * math.exp(lr); out[i] = Mc
    return out
def compare(f, mine, c):
    S = [system(f, "X-COP", [("0.1", .1), ("0.2", .2), ("0.3", .3), ("0.5", .5), ("0.7", .7)], .07), system(f, "groups, lighter", [("R2500", 2500), ("R500", 500)], .02), system(f, "groups, heavier", [("R2500", 2500), ("R500", 500)], .02)]; B = np.array([prof(a) for a in S]); l = np.array(CEN[f]) * math.log(10); a = mine(np.log(c), l, B); b = np.array([solve(np.log(c), l[i], B[i]) for i in range(3)]); return float(np.abs(np.log10(a / b)).max())
