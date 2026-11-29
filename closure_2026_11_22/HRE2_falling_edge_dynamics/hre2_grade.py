"""HRE2 grading (FROZEN_CRITERIA.md section 4 and 6). Reads hre2_shells_<GROUP>.json and hre2_derive.json.
Usage: nice -n 19 python3 -I -B hre2_grade.py OUT.json
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math
import numpy as np
B = 0.3
def Mb(r): return r**3 / (r * r + B * B) ** 1.5
def Qlaw(r):
    y = Mb(r) / r**2; return r**2 * (-y + math.sqrt(y * y + 4 * y)) / 2
def wf_(s): return -s - math.log1p(-s)
HERE = os.path.dirname(os.path.abspath(__file__)); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def load(g):
    p = os.path.join(HERE, f"hre2_shells_{g}.json")
    return json.load(open(p))["rows"] if os.path.exists(p) else None
D = {g: load(g) for g in ("A1", "A1N400", "A0", "A2", "B1", "B1N400", "B0")}
der = json.load(open(os.path.join(HERE, "hre2_derive.json")))
key = lambda o: (o["footing"], o["k"], o["logMb"])
def window(o, frac):
    s = o["samples"]; n = max(1, int(round(frac * len(s)))); return s[-n:]
def word_A(o):
    ka_e = o["drift_pre_clip"] <= 1e-3
    if not ka_e: return "NOT EVALUABLE (KA-E)", None
    if o["capped"] and o["t_c"] is None: return "NOT EVALUABLE (step cap)", None
    W = window(o, 0.2); R90m = np.mean([s["R90"] for s in W]); Dg = np.mean([s["Dg"] for s in W])
    if all(s["Re"] >= 0.95 * o["x_k"] for s in o["samples"]) and Dg <= 0.054: return "STATIC", Dg
    if o["t_se"] is not None or R90m < 0.5 * o["R90_0"]: return "COLLAPSES", Dg
    spread = (max(s["R90"] for s in W) - min(s["R90"] for s in W)) / R90m
    if R90m < 0.95 * o["R90_0"] and spread <= 0.2: return "CONTRACTS TO A STABLE CORE", Dg
    return "OSCILLATES", Dg
def word_B(o):
    if o["drift_pre_clip"] > 1e-3: return "NOT EVALUABLE (KA-E)", None
    if o["capped"]: return "NOT EVALUABLE (step cap)", None
    W = window(o, 0.3); q = [s["R90"] / s["Rk"] for s in W]; qm = float(np.mean(q)); Dg = float(np.mean([s["Dg"] for s in W]))
    se_in = any(s["smax"] >= 0.999 for s in W)
    if se_in or qm < 0.5: return "COLLAPSES", Dg
    if (max(q) - min(q)) / qm <= 0.2:
        return ("STATIONARY WITH INFALL" if Dg <= 0.054 else "STEADY OFF THE LAW"), Dg
    return "NOT STATIONARY", Dg
def fw(ws):
    from collections import Counter
    c = Counter(ws); top, n = c.most_common(1)[0]; return top if n >= 5 else "MIXED (" + ", ".join(f"{k} {v}" for k, v in c.items()) + ")"
res = dict(lane="HRE2", criteria_sha256=open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0], KA_D=der["all_zero"], per_footing={})
P(f"KA-D sympy residuals zero: {der['all_zero']}")
for fo in ("canonical", "alt"):
    pf = {}
    for g, wf in (("A1", word_A), ("A1N400", word_A), ("A2", word_A), ("A0", word_A), ("B1", word_B), ("B1N400", word_B), ("B0", word_A)):
        if D[g] is None: continue
        rows = [o for o in D[g] if o["footing"] == fo]; ws = []
        P(f"\n[{fo}] group {g}")
        for o in rows:
            wd, Dg = wf(o); ws.append(wd); s = o["samples"]
            tu = o["t_unit_Gyr"]
            traj = " ".join(f"{s[j]['Re'] / s[j]['Rk']:.2f}" for j in (0, 9, 19, 39, 79, 119, 159, 199) if j < len(s))
            t90 = " ".join(f"{s[j]['R90'] / o['R90_0']:.2f}" for j in (0, 9, 19, 39, 79, 119, 159, 199) if j < len(s))
            ts = [(x["t"] - o["t_start"]) * tu for x in s]
            P(f"  k{o['k']} {o['logMb']:5.2f}: {wd:28s} D_g {Dg if Dg is None else round(Dg, 3)} | t_c {o['t_c_Gyr'] if o['t_c_Gyr'] is None else round(o['t_c_Gyr'], 3)} Gyr "
              f"(t_c/t0 {o['t_c_Gyr'] / o['t0_Gyr'] if o['t_c_Gyr'] else float('nan'):.4f}) | first crossing {o['t_cross_Myr'] if o['t_cross_Myr'] is None else round(o['t_cross_Myr'], 1)} Myr | "
              f"R_e/R_k at {', '.join(f'{ts[j]:.2f}' for j in (0, 9, 19, 39, 79, 119, 159, 199) if j < len(s))} Gyr: {traj} | R90/R90_0: {t90} | "
              f"Q(<R_k)/Q_law end {s[-1]['Qin']:.3f} | fosc end {s[-1]['fosc']:.3f} | drift {o['drift_pre_clip']:.1e}")
            o["_word"] = wd; o["_Dg"] = Dg
            # POST HOC (A1) readouts: step-level solvability-edge time, early edge speed vs the peel formula
            tse = (o["t_se"] - o["t_start"]) * tu if o["t_se"] is not None else None
            j5 = next((j for j, x in enumerate(s) if x["Re"] < 0.75 * o["r_e0"]), None)
            Ve = (o["r_e0"] - s[j5]["Re"]) / (s[j5]["t"] - o["t_start"]) if j5 is not None else None
            xk = o["r_e0"]; Qk = float(Qlaw(xk)); Qp = (float(Qlaw(xk * 1.001)) - float(Qlaw(xk * 0.999))) / (0.002 * xk)
            Vp = math.sqrt(xk**2 * wf_(Qk / xk**2) / (2 * Qp))
            o["_tse_Gyr"] = tse; o["_Ve"] = Ve; o["_Vpeel"] = Vp
            o["_posthoc"] = ("COLLAPSES (solvability edge)" if tse is not None else "no edge reached") + ("" if not o["capped"] else ", capped after")
            P(f"      POST HOC: solvability edge at {tse if tse is None else round(tse, 3)} Gyr (t/t0 {tse / o['t0_Gyr'] if tse else float('nan'):.4f}); "
              f"edge speed to 0.75 R_e0 {Ve if Ve is None else round(Ve, 3)} v_f vs peel formula {Vp:.3f} v_f; word {o['_posthoc']}")
        pf[g] = dict(word=fw(ws), words=ws)
        P(f"  -> {g} word: {pf[g]['word']}")
    # KA-S (= MT-off)
    if D["A0"]:
        mx = max(o["KA_S_maxdev"] for o in D["A0"] if o["footing"] == fo); pf["KA_S"] = dict(maxdev=mx, pass_=mx <= 1e-3)
        pf["MT_off"] = "BITES" if (mx <= 1e-3 and pf["A1"]["word"] != "STATIC") else "DOES NOT BITE"
        P(f"  KA-S max |r/r0-1| {mx:.1e} -> {'PASS' if mx <= 1e-3 else 'FAIL'}; MT-off {pf['MT_off']}")
    # KA-E
    dr = max(o["drift_pre_clip"] for g in ("A1", "B1") if D[g] for o in D[g] if o["footing"] == fo)
    pf["KA_E"] = dict(max_drift_pre_clip=dr, pass_=dr <= 1e-3); P(f"  KA-E max drift before first clip {dr:.1e} -> {'PASS' if dr <= 1e-3 else 'FAIL'}")
    # KA-R
    for a_, b_ in (("A1", "A1N400"), ("B1", "B1N400")):
        if D[a_] and D[b_]:
            m1 = {key(o): o for o in D[a_] if o["footing"] == fo}; m2 = {key(o): o for o in D[b_] if o["footing"] == fo}
            same = sum(m1[k_]["_word"] == m2[k_]["_word"] for k_ in m1)
            rr = [m2[k_]["t_c_Gyr"] / m1[k_]["t_c_Gyr"] - 1 for k_ in m1 if m1[k_]["t_c_Gyr"] and m2[k_]["t_c_Gyr"]]
            med = float(np.median(np.abs(rr))) if rr else None
            ok = same >= 5 and (med is None or med <= 0.25)
            pf[f"KA_R_{a_}"] = dict(same=same, median_abs_tc_dev=med, tc_ratios=rr, pass_=ok)
            P(f"  KA-R {a_} vs N400: same word {same}/6; median |t_c ratio - 1| {med} -> {'PASS' if ok else 'FAIL'}")
    # MT-2x
    if D["A2"]:
        m1 = {key(o): o for o in D["A1"] if o["footing"] == fo}; m2 = {key(o): o for o in D["A2"] if o["footing"] == fo}
        rr = [m2[k_]["t_c_Gyr"] / m1[k_]["t_c_Gyr"] for k_ in m1 if m1[k_]["t_c_Gyr"] and m2[k_]["t_c_Gyr"]]
        med = float(np.median(rr)) if rr else None
        flips = sum((m1[k_]["_word"] != "COLLAPSES") and (m2[k_]["_word"] == "COLLAPSES") for k_ in m1)
        pf["MT_2x"] = dict(median_tc_ratio=med, ratios=rr, flips=flips, word="BITES" if ((med is not None and med <= 0.9) or flips > 0) else "DOES NOT BITE")
        P(f"  MT-2x t_c(2x)/t_c(1x) median {med} (ratios {[round(x, 3) for x in rr]}), flips {flips} -> {pf['MT_2x']['word']}")
    if D["B0"]:
        pf["MT_B0"] = "PASSES (infall off gives A's word)" if pf["B0"]["word"] == pf["A1"]["word"] else "FAILS"
        P(f"  MT-B0: B0 word {pf['B0']['word']} vs A1 word {pf['A1']['word']} -> {pf['MT_B0']}")
    res["per_footing"][fo] = pf
res["log"] = LOG
json.dump(res, open(sys.argv[1], "w"), indent=1, default=float)
