#!/usr/bin/env python3
"""TTG1: how much harder the real (non-linear) web bends light when the law acts on ordinary matter, read off the boxes of ttg1_box.py.
R(k, z) = power of the pull on light in the run with the law / power of Newton's pull in the run without it, same random numbers.   TTG1_SCRATCH=<boxes> python3 -B ttg1_web.py -> ttg1_web.json, .out
Beside it, for the error on G14 (scratch, web_<tag>.json): each set of random numbers alone (s1, s2), the pull 20 per cent weaker and stronger (x0.8, x1.2), and with a 125 Mpc box between the two sizes (L125, if it was run).
Information only; footings never pooled. kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math, json, glob
sys.dont_write_bytecode = True
from ttg1_lib import *
OUT, BAD = [], []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
KG = np.geomspace(0.02, 6.0, 40); AS = ("0.400", "0.500", "0.667", "0.800", "1.000"); Q = {}
for f in glob.glob(os.path.join(SCR, "box_*_N128_M256_s[12].npz")):
    t = os.path.basename(f).split("_"); Q[t[1], float(t[2][1:]), t[5][1]] = json.loads(str(np.load(f)["P"]))
def ratio(foot, L, s, a, what="pphi"):
    o, c = Q.get(("off", L, s), {}).get(a), Q.get((foot, L, s), {}).get(a)
    if not o or not c or (what == "pphi" and "pphi" not in c): return None
    k, n = np.array(o["k"]), np.array(o["n"]); g = (n > 5) & (k < 0.45 * math.pi * 128 / L); return k[g], (np.array(c[what]) / np.array(o["pm" if what in ("pphi", "pm") else what]))[g]
def table(foot, a, what="pphi", seeds="12", Ls=(250.0, 50.0, 25.0)):
    """ln ratio on KG: each box where it is trusted (from its longest waves to 0.45 of the particle limit), smaller boxes taking over smoothly; mean over the random numbers"""
    num, den = 0 * KG, 0 * KG
    for L in Ls:
        for s in seeds:
            r = ratio(foot, L, s, a, what)
            if r is None: continue
            k, v = r; lo, hi = (0.0 if L == 250 else 4 * 2 * math.pi / L), k[-1]; w = np.clip(np.log(KG / max(lo, 1e-9)) / 0.5, 0, 1) * np.clip(np.log(hi / KG) / 0.4, 0, 1); w = np.where((KG >= lo) & (KG <= hi), w, 0) + 1e-9 * (KG <= hi); num += w * np.interp(np.log(KG), np.log(k), np.log(v)); den += w
    v = np.where(den > 0, num / np.maximum(den, 1e-30), np.nan); good = den > 1e-8
    if not good.any(): return table(foot, a, what)      # the first set of random numbers has no light at z 1 and 1.5: the mean table stands in
    return np.interp(np.log(KG), np.log(KG[good]), v[good])
P("TTG1: the web's pull on light with the law over without it (power), non-linear boxes, mean of two sets of random numbers. Information only; footings never pooled; kappa = 1/2 FITTED")
R = {"k": KG.tolist(), "z": [1 / float(a) - 1 if a != "0.667" else 0.5 for a in AS]}
for f in FOOT:
    R[f] = [table(f, a).tolist() for a in AS]
    for a, v in zip(AS, R[f]): P(f"[{f}] z {1 / float(a) - 1:.2f}: " + ", ".join(f"k {k}: {math.exp(np.interp(math.log(k), np.log(KG), v)):.3f}" for k in (0.03, 0.1, 0.2, 0.3, 0.6, 1, 2, 4)))
    P(f"[{f}] clumping of all matter, law over no law (power), today: " + ", ".join(f"k {k}: {math.exp(np.interp(math.log(k), np.log(KG), table(f, '1.000', 'pm'))):.3f}" for k in (0.05, 0.1, 0.2, 0.5, 1, 2)) + "; ordinary matter: " + ", ".join(f"k {k}: {math.exp(np.interp(math.log(k), np.log(KG), table(f, '1.000', 'pb'))):.3f}" for k in (0.05, 0.2, 1, 2)))
d = max(abs(math.log(np.interp(k, *ratio(f, 250.0, "1", a)) / np.interp(k, *ratio(f, 250.0, "2", a)))) for f in FOOT for a in AS[2:] for k in (0.1, 0.2, 0.4)); check("two_random_sets", d < 0.2, f"the two sets of random numbers agree in ln R to {d:.3f} at k 0.1 to 0.4")
d = max(abs(math.log(np.interp(k, *ratio(f, 50.0, s, a)) / np.interp(k, *ratio(f, 250.0, s, a)))) for f in FOOT for a in AS[2:] for k in (0.6,) for s in "12"); check("box_sizes", d < 0.35, f"boxes of 250 and 50 Mpc agree in ln R to {d:.3f} at k 0.6")
for tag, kw in [("s1", dict(seeds="1")), ("s2", dict(seeds="2"))] + ([("L125", dict(Ls=(250.0, 125.0, 50.0, 25.0)))] if all(("off" if f == "off" else f, 125.0, "1") in Q for f in ("off",) + FOOT) else []):
    V = {"k": R["k"], "z": R["z"], **{f: [table(f, a, **kw).tolist() for a in AS] for f in FOOT}}; json.dump(V, open(os.path.join(SCR, f"web_{tag}.json"), "w")); P(f"beside, {tag}: " + "; ".join(f"[{f}] over the table above at z 0.5: " + ", ".join(f"k {k} {math.exp(np.interp(math.log(k), np.log(KG), np.array(V[f][2]) - np.array(R[f][2]))):.3f}" for k in (0.1, 0.2, 0.3, 0.6, 1)) for f in FOOT))
for c in (0.8, 1.2): json.dump({"k": R["k"], "z": R["z"], **{f: [(2 * np.log1p(c * np.expm1(np.array(t) / 2))).tolist() for t in R[f]] for f in FOOT}}, open(os.path.join(SCR, f"web_x{c}.json"), "w"))
json.dump(R, open(os.path.join(HERE, "ttg1_web.json"), "w")); P(f"checks failed: {BAD}"); open(os.path.join(HERE, "ttg1_web.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
