"""LGF1, AFTER THE FACT, after the blind report's attack 1 and 2; no word uses it. mu_K = 0 only: each galaxy holds rule 6's halo and no more, further charge Qx lies in a smooth ball of radius d round the pair's middle.
Ordinary matter is pulled by it, held charge is not (clock and gravity cancel): closing pull G/d^2 [(M1+M2)(1-K) + Qx/2 (b1/M1 + b2/M2)]. Also the blind comparison. python3 -B lgf1_posthoc.py"""
import sys, io, contextlib; from lgf1_lib import *; L = []
src = open(HERE + "/lgf1_grade.py").read().split('word = lambda s')[0]
def P(s): L.append(s); print(s, flush=True)
for foot in FT:
    sys.argv = ["x", foot]; g = {}; exec(src, g)
    for h in ("always", "late"):
        r, r0 = {}, {}
        for nm, row in g["ROWS"].items():
            b = np.array(row.get("b", g["B0"])); Q = b * np.array([m6(x, foot) for x in b]); M = b + Q; K = Q.prod() / M.prod(); mg = row.get("mg", m6(1e8, foot)); t = HIST[h] - row.get("lag", 0.0); best = []
            for Qx in np.linspace(0, MCEN - M.sum(), 13):
                Mt = M.sum() + Qx; Ke = 1 - (M.sum() * (1 - K) + Qx / 2 * (b / M).sum()) / Mt; Kg = (Q.sum() + Qx) / Mt * mg / (1 + mg); g["model"] = lambda row, s, mu, tl, fb=1.0, Mt=Mt, Ke=Ke, Kg=Kg, t=t: (Mt, Ke, Kg, 0.0, t)
                p, e = g["zpair"](row, 1, 0, t), g["zedge"](row, 1, 0, t); best.append((math.hypot(p[0], e[0]), Qx, p[1], e[1]))
            r[nm] = min(best)
        k = min(r, key=lambda n: r[n][0]); P(f"{foot} {h}, mu_K 0, extra charge between the galaxies: main {r['main'][0]:.2f} (A {r['main'][2]:.3f}, edge {r['main'][3]:.0f} kpc, extra {r['main'][1]:.2e} Msun); kindest {k} {r[k][0]:.2f}")
bl = {}
for l in open(HERE + "/blind/blind_report.md"):
    c = [x.strip().replace("*", "").replace("−", "-") for x in l.strip().strip("|").split("|")]
    if len(c) >= 5 and c[0] in ("A", "B"): bl[len(bl)] = c
me = [re_ for re_ in open(HERE + "/lgf1_setpoints.out")]; import re; n = bad = 0
for i, l in enumerate(me):
    v, a, e = [float(x) for x in re.findall(r"today\s+(\S+) km/s; lambda\s+(\S+); still distance\s+(\S+) kpc", l)[0]]; c = bl[i]; nums = [re.findall(r"[-+]?\d+\.?\d*", x) for x in c[-3:]]; ok = c[0] == l[0] and abs(float(nums[1][0]) / a - 1) < .01 and abs(float(nums[2][0]) / e - 1) < .01 and (v != v or abs(float(nums[0][0]) - v) < 2); bad += not ok; n += 1; P(f"{'PASS' if ok else 'FAIL'} {l[:18]}: speed {v:.2f} / {c[-3]}; lambda {a:.4f} / {c[-2]}; still distance {e:.1f} / {c[-1]}")
P(f"blind: {n - bad} of {n} set points agree (2 km/s, 1 per cent)"); open(HERE + "/lgf1_posthoc.out", "w").write("\n".join(L) + "\n"); sys.exit(bad > 0)
