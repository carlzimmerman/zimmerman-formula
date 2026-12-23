#!/usr/bin/env python3
"""ACW1: joins the boxes of acw1_box.py, checks them, and puts the least power any cold component can leave through OVL1's reviewed shear fit (as ../TTG1_three_theory_gates/ttg1_shear.py does).
    ACW1_OUT=<boxes> python3 -B acw1_words.py [jobs=3] [part=canonical|alt]  -> acw1_words[_part].out, .json ; exit 1 if a check fails
    ACW1_MUTATE=1 ...  C allowed below zero: must give CONSISTENT, exit 1
Rules: FROZEN_CRITERIA.md. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math, json
sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"                       # before numpy: else the parallel fits hang
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); T1 = os.path.join(HERE, "../TTG1_three_theory_gates"); D = os.environ["ACW1_OUT"]; MUT = os.environ.get("ACW1_MUTATE") == "1"; jobs = int(next((q[5:] for q in sys.argv if q.startswith("jobs=")), 3)); part = next((q[5:] for q in sys.argv if q.startswith("part=")), ""); quick = "quick" in sys.argv
s_ = open(os.path.join(T1, "ttg1_shear.py")).read(); g = {"__name__": "sh", "__file__": os.path.join(T1, "ttg1_shear.py")}; old = sys.argv; sys.argv = ["x"]; exec(compile(s_[:s_.index("def mine(")], "ttg1_shear", "exec"), g); sys.argv = old
fit, Rgrid, on, KK, Z, klass, FEET, keepL = [g[k] for k in ("fit", "Rgrid", "on", "KK", "Z", "klass", "FEET", "keepL")]; FEET = [f for f in FEET if part in ("", f)]; OUT, BAD = [], []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
AS = {1.0: "0.500", 0.5: "0.667", 0.25: "0.800"}; KG = np.geomspace(0.02, 6.0, 40); BX = {}
for web in ("off",) + tuple(g["FEET"]):
    for L in (250, 50):
        for s in (1, 2):
            d_ = {a: json.load(open(f)) for a in ("0.500", "0.667", "0.800") for f in [os.path.join(D, f"acw1_{web}_L{L}_N128_M256_s{s}_a{a}.json")] if os.path.exists(f)}
            if d_: BX[web, L, s] = d_
def row(web, foot, L, s, z, case):
    o = BX.get((web, L, s), {}).get(AS[z], {}).get(foot)
    if o is None: return None
    if case == "A_top" and L == 250: case = "A_flat"
    if case not in o: return None
    v = o[case]; return np.array(o["k"]), np.array(v["R"] if isinstance(v, dict) else v)
def table(web, foot, case, seeds=(1, 2), floor=True, level=1.0):
    """ln R at KG for z 0.25, 0.5, 1, boxes joined as ttg1_web.py joins them (250 Mpc to k 0.72, 50 Mpc from 0.5 to 3.6). floor: the cold is granted exactly the power `level` (1 = Newton's) where it can go below, and everywhere beyond the last wave of the boxes"""
    T = []
    for z in (0.25, 0.5, 1.0):
        num, den = 0 * KG, 0 * KG
        for L in (250, 50):
            for s in seeds:
                r = row(web, foot, L, s, z, case)
                if r is None: raise KeyError((web, foot, L, s, z, case))
                k, v = r; lo, hi = (0.0 if L == 250 else 4 * 2 * math.pi / L), k[-1]; w = np.clip(np.log(KG / max(lo, 1e-9)) / 0.5, 0, 1) * np.clip(np.log(hi / KG) / 0.4, 0, 1); w = np.where((KG >= lo) & (KG <= hi), w, 0) + 1e-9 * (KG <= hi); num += w * np.interp(np.log(KG), np.log(k), np.log(np.maximum(v, level) if floor else v)); den += w
        ok = den > 1e-8; T.append(np.where(ok, num / np.maximum(den, 1e-30), math.log(level)) if floor else np.interp(np.log(KG), np.log(KG[ok]), (num / np.maximum(den, 1e-30))[ok]))
    return np.array(T)
def onto(T, level=1.0):
    """on the shear program's grid of k and z: z 0 as z 0.25, nothing extra from z 1.5 up (kind to the theory); below the longest wave of the boxes the extra falls as k^2"""
    zs = np.array([0.0, 0.25, 0.5, 1.0, 1.5, 5.0]); l0 = math.log(level); TT = np.vstack([T[0], T, 0 * T[:2] + l0]); kb = np.log(KG); lk = np.log(KK); i = np.clip(np.interp(lk, kb, np.arange(len(kb))), 0, len(kb) - 1.001); j = np.clip(np.interp(Z, zs, np.arange(len(zs))), 0, len(zs) - 1.001); return np.exp(l0 + on(TT - l0, i, j) * np.where(lk < kb[0], np.exp(2 * (lk - kb[0])), 1.0))
kk = (0.1, 0.3, 0.6, 1, 2, 3); show = lambda T, i=1: ", ".join(f"k {k}: {math.exp(np.interp(math.log(k), np.log(KG), T[i])):.2f}" for k in kk)
P(f"ACW1 words{' MUTATED: C may be below zero' if MUT else ''}. The least power any cold component can leave to light when the law reads ordinary matter only, over Newton's web. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
# checks 1 to 4
WB = json.load(open(os.path.join(T1, "ttg1_web.json")))
for f in FEET:
    T = table(f, f, "asis", floor=False)[1]; T0 = np.array(WB[f])[WB["z"].index(0.5)]; d = [float(np.interp(math.log(k), np.log(KG), T) - np.interp(math.log(k), np.log(WB["k"]), T0)) for k in (0.1, 0.3, 1.0)]; check(f"1 ttg1_back {f}", max(map(abs, d)) < 0.15, f"with TTG1's own cold component light's power over Newton's is {show(np.array([T, T]))} at z 0.5; ln R off ttg1_web.json by {', '.join(f'{x:+.3f}' for x in d)} at k 0.1, 0.3, 1")
nl = [BX[q][a]["noL"]["J"] for q in BX if q[0] == "off" for a in BX[q]]; check("2 no_law", max(nl) < 0.02, f"without the law J falls to {max(nl):.4f} at most")
fl = [BX[q][a][f]["fill"]["found"] / BX[q][a][f]["fill"]["exact"] - 1 for q in BX for a in BX[q] for f in BX[q][a] if f != "noL" and "fill" in BX[q][a][f]]; check("3 water_filling", max(map(abs, fl)) < 0.02, f"search over exact water filling, largest difference {max(map(abs, fl)):.4f} ({len(fl)} cases)")
cg = []
for q in BX:
    for a in BX[q]:
        for f in BX[q][a]:
            if f != "noL": cg += [(v["gap"] / v["J"] if v["J"] >= 0.02 else 0.0, q, a, f, n) for n, v in BX[q][a][f].items() if isinstance(v, dict) and "gap" in v and n[:2] in ("A_", "B_", "sm")]
w = max(cg, key=lambda x: x[0]); check("4 certificate", w[0] < 0.10, f"largest gap over J {w[0]:.3f} in {len(cg)} cases ({w[1:]})")
SB = ("flat", "low", "high"); CASE = {}
for f in FEET:
    for web in ("off", f):
        for n in SB: CASE[f, "A", web, n] = table(web, f, "A_" + n); CASE[f, "B", web, n] = table(web, f, "B_" + n)
        CASE[f, "A", web, "top"] = table(web, f, "A_top"); CASE[f, "A1", web, "flat"] = table(web, f, "A_flat", (1,)); CASE[f, "A2", web, "flat"] = table(web, f, "A_flat", (2,)); CASE[f, "As", web, "flat"] = table(web, f, "smooth")
    P(f"[{f}] least power over Newton's (1 = the cold can hold it at Newton's), z 0.5: " + " | ".join(f"{'ordinary matter as in Newtons web' if web == 'off' else 'as in the laws own web'}: all of it {show(CASE[f, 'A', web, 'flat'])}; settled only {show(CASE[f, 'B', web, 'flat'])}" for web in ("off", f)))
    P(f"[{f}] the same at z 0.25: {show(CASE[f, 'A', 'off', 'flat'], 0)}; at z 1: {show(CASE[f, 'A', 'off', 'flat'], 2)}; halved extra pull, z 0.5: 50 Mpc boxes J " + ", ".join(f"{BX['off', 50, s]['0.667'][f]['half']['J']:.3f}" for s in (1, 2)) + "; twice the cold: J " + ", ".join(f"{BX['off', 50, s]['0.667'][f]['two']['J']:.3f}" for s in (1, 2)) + "; as graded: J " + ", ".join(f"{BX['off', 50, s]['0.667'][f]['A_flat']['J']:.3f}" for s in (1, 2)))
    for web in ("off", f): o = BX[web, 50, 1]["0.667"][f]["where"]; P(f"[{f}] where that cold sits (z 0.5, 50 Mpc, {web}): {o['below_mean']:.2f} of it in cells where ordinary matter is below its mean ({o['volume_below_mean']:.2f} of the volume), {o['dense']:.3f} where it is above 11 times; {o['empty']:.2f} of the volume has none; correlation with ordinary matter {o['corr']:+.2f}")
if MUT: CASE = {k: 0 * v for k, v in CASE.items() if k[1] == "A"}; P("mutated: a cold density below zero cancels any map, J " + ", ".join(f"{BX['off', 50, s]['0.667'][f]['neg']['J']:.4f}" for f in FEET for s in (1, 2)))
if __name__ == "__main__":
    import multiprocessing as mp
    KW = dict(tied={}, free=dict(free=True), wide=dict(wide=2.0), noIA=dict(ia=False), large=dict(keep=keepL)); R = {k: onto(v) for k, v in CASE.items()}; ONE = np.ones_like(KK); J = [("one", k) for k in KW] + [("known", "tied")] + [(c, "tied") for c in R]
    def job(q): c, k = q; return fit(ONE if c == "one" else Rgrid("first", "canonical") if c == "known" else R[c], **KW[k])["chi2"]
    with mp.get_context("fork").Pool(jobs) as pool: A = dict(zip(J, pool.map(job, J, chunksize=1)))
    b = A["one", "tied"]; rec = json.load(open(os.path.join(HERE, "../OVL1_count_once/ovl1_light.json")))["first|canonical"]["d"]; check("5 shear_known_answer", abs(A["known", "tied"] - b - rec) < 1 and abs(b - 416.5) < 1, f"OVL1's first equation {A['known', 'tied'] - b:+.1f} (record {rec:+.1f}); Newton's web {b:.1f} (record 416.5)")
    best = {}
    for f in FEET:
        for W in ("A", "B", "A1", "A2", "As"):
            c = [(A[k, "tied"] - b, k) for k in R if k[0] == f and k[1] == W]
            if c: best[f, W] = min(c, key=lambda x: x[0])
    J2 = [(v[1], k) for v in best.values() for k in KW if k != "tied"]; 
    with mp.get_context("fork").Pool(jobs) as pool: A.update(zip(J2, pool.map(job, J2, chunksize=1)))
    RES = {}
    for (f, W), (d, c) in best.items(): rob = {k: A[c, k] - A["one", k] for k in KW if k != "tied"}; RES[f, W] = (klass(d, list(rob.values())), d, rob, c)
    for f in FEET:
        for W, nm in (("A", "WORD A (law fed by all ordinary matter)"), ("B", "WORD B (law fed by settled matter only; rough)")):
            if (f, W) not in RES: continue
            w, d, rob, c = RES[f, W]; fr = [n for n, q in (("first random numbers alone", "A1"), ("second alone", "A2"), ("ordinary matter smoothed over 1 Mpc", "As")) if W == "A" and (f, q) in RES and RES[f, q][0] != w]
            P(f"{nm}, {f}: {w}{' [FRAGILE: ' + ', '.join(fr) + ']' if fr else ''}; chi^2 beyond Newton's web {d:+.1f} ({', '.join(f'{k} {v:+.1f}' for k, v in rob.items())}); kindest: ordinary matter {c[2]}, weights {c[3]}; all: " + ", ".join(f"{k[2]} {k[3]} {A[k, 'tied'] - b:+.1f}" for k in R if k[0] == f and k[1] == W))
        for q, n in (("A1", "first random numbers alone"), ("A2", "second alone"), ("As", "ordinary matter smoothed over 1 Mpc")):
            if (f, q) in RES: P(f"   {n}, {f}: {RES[f, q][0]}, {RES[f, q][1]:+.1f}")
    P(f"checks failed: {BAD}"); fn = "acw1_words" + (f"_{part}" if part else "") + ("_MUTATE" if MUT else ""); json.dump({"|".join(k): [v[0], v[1], v[2], list(v[3])] for k, v in RES.items()}, open(os.path.join(HERE, fn + ".json"), "w"), indent=1); open(os.path.join(HERE, fn + ".out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD or (MUT and all(RES[f, "A"][0] == "CONSISTENT" for f in FEET)) else 0)
