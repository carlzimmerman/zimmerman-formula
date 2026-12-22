#!/usr/bin/env python3
"""CSW grader (FROZEN_CRITERIA c8755525eb, ADDENDUM_A1 471b503de1). Reads rows/, kids/, csw_surf.json and the shared joint-fit tool (read only).
-> csw_grade.json / .out. Adopts nothing. kappa = 1/2 FITTED; footings never pooled."""
import json, math, os, sys
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); sys.path.insert(0, os.path.join(UP, "CLD_ten_cluster_doors")); sys.path.insert(0, os.path.join(UP, "CCF1_cooling_ceiling_forest"))
import cld_joint as T
import io, contextlib
OUT = []; J = lambda *p: json.load(open(os.path.join(HERE, *p))); FEET = ("canonical", "alt"); HS = (.672, .686); LN = math.log(10); HSC, S5 = J("rows", "HSC.json"), J("rows", "S5.json"); PT = {n: J("rows", f"{n}.json") for n in ("LoCuSS", "CCCP", "CLASH", "XXL")}
def P(s=""): print(s, flush=True); OUT.append(s)
P("CSW: which side of the switch. Adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
NCLEAN = ["eFEDS 2e14", "eFEDS 5e13", "XXL", "LoCuSS", "CCCP", "CLASH", "SPT"]; FS = [0, .5, .75, 1, 6.41 / 5.41, 1.5, 2, 3]
CE = {"canonical": dict(CL=208.06, CC=353.16, CH=617.16), "alt": dict(CL=223.29, CC=371.67, CH=656.11)}; A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
def isbelow(e, sw, ft):
    if e is None or "none" in e: return False
    return e["ratio"] <= sw if not isinstance(sw, str) else (6.674e-11 * A0[ft] * 10 ** e["lMb"] * 1.98892e30) ** .25 / 1e3 <= CE[ft][sw]
def levels(ft, h, sw, side="r6"):
    """row levels lg(data / prediction) with the systems below the switch on `side`, same statistics as the graders (CFF1's evaluator)"""
    o, nb = {}, {}
    for lb, lo, hi in (("HSC outer", 1.9, 3.05), ("HSC 0.5-1.4 Mpc", .5, 1.4)):
        v = []; cnt = [0, 0]
        for b in ("H_z1", "H_z2", "H_z3"):
            r, q = HSC[f"{h}|{ft}|ref|{b}"], HSC[f"{h}|{ft}|{side}|{b}"]; k = [isbelow(e, sw, ft) for e in q["info"]]; cnt[0] += sum(k); cnt[1] += len(k); W = np.array(r["W"]); D = np.array([q["D"][i] if k[i] else r["D"][i] for i in range(len(k))]); Sg = np.array([q["S"][i] if k[i] else r["S"][i] for i in range(len(k))])
            m = (D / (1 - np.array(r["Lz"])[:, None] * Sg) * W[:, None]).sum(0) / W.sum(); R, d, s = (np.array(r[x]) for x in ("R", "d", "s")); u = (R >= lo) & (R <= hi); w = 1 / s[u] ** 2; dm = (w * d[u]).sum() / w.sum(); v.append((math.log10(dm / ((w * m[u]).sum() / w.sum())), math.sqrt(1 / w.sum()) / dm / LN))
        a, e = np.array(v).T; w = 1 / e ** 2; o[lb] = float((w * a).sum() / w.sum()); nb[lb] = cnt
    for n, q in PT.items(): r, x = q[f"{h}|{ft}|ref"], q[f"{h}|{ft}|{side}"]; k = [isbelow(e, sw, ft) for e in x["info"]]; o[n] = math.log10(sum(q["ML"]) / sum(x["P"][i] if k[i] else r["P"][i] for i in range(len(k)))); nb[n] = [sum(k), len(k)]
    r, x = S5[f"{h}|{ft}|ref|SPT"], S5[f"{h}|{ft}|{side}|SPT"]; k = [isbelow(e, sw, ft) for e in x["info"]]; o["SPT"] = math.log10(sum(S5["ML"]) / sum(x["P"][i] if k[i] else r["P"][i] for i in range(len(k)))); nb["SPT"] = [sum(k), len(k)]
    for M, n in (("2e+14", "eFEDS 2e14"), ("5e+13", "eFEDS 5e13")): x = S5[f"{h}|{ft}|{side}|eFEDS_{M}"]; k = isbelow(x["info"], sw, ft); o[n] = x["L"] if k else S5[f"{h}|{ft}|ref|eFEDS_{M}"]["L"]; nb[n] = [int(k), 1]
    return o, nb
KEY = {"KiDS inner, all": "G-IN-Mall", "KiDS middle band, cool": "G-MID-T1", "KiDS middle band, mid": "G-MID-T2", "KiDS middle band, hot": "G-MID-T3", "KiDS outer, light": "G-OUT-M1", "KiDS outer, middle": "G-OUT-M2", "KiDS outer, heavy": "G-OUT-M3"}
KD = {(q["arg"] if q.get("arg") in ("CL", "CC", "CH", "twin") else round(q["f"], 4)): q for q in (J("kids", f) for f in sorted(os.listdir(os.path.join(HERE, "kids"))) if f.endswith(".json"))}
def kids(ft, h, f):
    q = KD.get(round(f, 4) if not isinstance(f, str) else f)
    if q is None: return None
    a, b = (x["cells"][ft][f"h0{int(round(h * 1000))}"] for x in (q, KD[0.0])); o = {n: -math.log10(a[k]["pred"] / b[k]["pred"]) for n, k in KEY.items()}; o["X-COP"] = q["xcop"][ft]["mean"] - KD[0.0]["xcop"][ft]["mean"]; return o
def joint(ft, h, sh, clean):
    F = [dict(formb={k: [v, 0.0] for k, v in sh.items()})] + ([dict(drop=NCLEAN)] if clean else []); return T.joint(F, foot=ft, h=h)
RES = {}; st = json.load(open(os.path.join(UP, "CFF1_any_baryon_function", "cache", "L_base.json")))["cells"]
ka_k = max(abs(KD[0.0]["cells"][ft][hh][k]["pred"] / st[ft][hh][k]["pred"] - 1) for ft in FEET for hh in ("h0672", "h0686") for k in KEY.values())
tab = {p: json.load(open(os.path.join(UP, "CFF1_any_baryon_function", "tmp", f"tab_{p}.json"))) for p in ("PTD",)}; ka_p = max(float(np.max(np.abs(np.array(PT[n][f"{h}|canonical|ref"]["P"]) / (np.array(tab["PTD"][f"{n}|{h}"]["N"]) + np.array(tab["PTD"][f"{n}|{h}"]["C"])) - 1))) for n in PT for h in HS)
base = {(c, h): joint("canonical", h, {}, c)["chi2"] for c in (0, 1) for h in HS}; ka1 = ka_k < 1e-6 and ka_p < 1e-6 and abs(base[0, .672] - 22.30) < .01 and abs(base[0, .686] - 20.42) < .01
P(f"KA1 unchanged rule: KiDS keys against CFF1's store {ka_k:.0e}, per-cluster predictions {ka_p:.0e}, joint tool {base[0, .672]:.2f} / {base[0, .686]:.2f}: {'PASS' if ka1 else 'FAIL'}")
inf = [e for q in PT.values() for k in q if k.endswith("|r6") for e in q[k]["info"] if e and "cons" in e] + [e for k in HSC if "|r6|" in k for e in HSC[k]["info"] if e and "cons" in e]
ka3 = max(abs(e["cons"]) for e in inf if e["t"] > 0); P(f"KA3 cold mass at turnaround kept: worst {ka3:.0e} over {len(inf)} systems; share used up inside R_3 in {sum(e['t'] == 0 for e in inf)}: {'PASS' if ka3 < 1e-6 else 'FAIL'}")
def bis(M, r, a0):                                             # KA2: g^2 / (a0 + g) = g_N by bisection
    gN = 6.674e-11 * M / r ** 2; a, b = gN, gN + math.sqrt(gN * a0) + a0
    for _ in range(200): m = .5 * (a + b); a, b = (m, b) if m * m / (a0 + m) < gN else (a, m)
    return a * r * r / 6.674e-11 - M
ns = dict(math=math, np=np, zn1_fn=None, CSW={}); exec(open(os.path.join(HERE, "csw_rule.py")).read(), ns); ka2 = max(abs(float(ns["csw_law"](M * 1.98892e30, r * 3.0857e19, a)) / bis(M * 1.98892e30, r * 3.0857e19, a) - 1) for M in (1e12, 1e13, 1e14) for r in (50, 300, 1500) for a in A0.values()); P(f"KA2 the law inside R_3 against bisection: {ka2:.0e}: {'PASS' if ka2 < 1e-6 else 'FAIL'}")
xj = json.load(open(os.path.join(os.path.dirname(UP), "closure_2026_11_13", "JNT2_crossing_speed_joint", "jnt2_clusters.json")))["foot"]; ka4 = all(v["above_model"] for ft in FEET for v in xj[ft]["membership"]["xcop"].values()); P(f"KA4 X-COP 7 of 7 above the switch on both footings: {'PASS' if ka4 else 'FAIL'}")
KA = ka1 and ka2 < 1e-6 and ka3 < 1e-6 and ka4
for ft in FEET:
    L0 = {h: levels(ft, h, 0)[0] for h in HS}; R = RES[ft] = dict(scan={}); k1 = [q for q in KD[1.0]["stat"] if q["foot"] == ft]; kc = [q for q in k1 if not q["xc"] and "ratio" in q]; P(f"\n[{ft}] KiDS clusters below v*(z): {sum(q['ratio'] <= 1 for q in kc)} of {len(kc)}")
    for sw in FS + ["CL", "CC", "CH"]:
        c = {}
        for h in HS:
            lv, nb = levels(ft, h, sw); sh = {k: lv[k] - L0[h][k] for k in lv}; kd = kids(ft, h, sw); sh.update(kd or {})
            for cl in (1, 0): o = joint(ft, h, sh, cl); c[cl, h] = (o["chi2"], o["chi2"] - joint(ft, h, {}, cl)["chi2"], o["p"], o["word"])
            c["sh", h] = sh
        lab = f"{sw:.4g} v*" if not isinstance(sw, str) else {"CL": "cooling, lowest", "CC": "cooling, median", "CH": "cooling, highest"}[sw]; tag = "" if kids(ft, .672, sw) else " [KIDS ROWS NOT MOVED]"
        R["scan"][lab] = dict(clean={str(h): c[1, h] for h in HS}, all17={str(h): c[0, h] for h in HS}, shifts={str(h): c["sh", h] for h in HS}, below=nb, kids_moved=not tag)
        P(f"[{ft}] switch at {lab:16s}: CLEAN 10 rows chi2 {c[1, .672][0]:.2f} / {c[1, .686][0]:.2f} (change {c[1, .672][1]:+.2f} / {c[1, .686][1]:+.2f}, p {c[1, .672][2]:.2f} / {c[1, .686][2]:.2f}) | with LCDM-based masses, 17 rows {c[0, .672][0]:.2f} / {c[0, .686][0]:.2f} (change {c[0, .672][1]:+.2f} / {c[0, .686][1]:+.2f}){tag}")
    f1 = R["scan"]["1 v*"]; w = lambda q: "HELPS" if max(q[str(h)][1] for h in HS) <= -4 else "HURTS" if max(q[str(h)][1] for h in HS) >= 4 else "NO CHANGE"; R["part1"] = dict(clean=w(f1["clean"]), all17=w(f1["all17"]))
    P(f"[{ft}] row shifts at v* (dex, h 0.672): " + "; ".join(f"{k} {v:+.4f}" for k, v in f1["shifts"]["0.672"].items() if abs(v) >= 5e-4)); P(f"[{ft}] PART 1, clean rows: {R['part1']['clean']}; with LCDM-based masses: {R['part1']['all17']}")
    for cl in ("clean", "all17"): hit = [a for a in R["scan"] if "v*" in a and max(R["scan"][a][cl][str(h)][1] for h in HS) >= 4]; R[f"part2_{cl}"] = f"CLUSTERS LIMIT THE SWITCH AT {hit[0]}" if hit else "CLUSTERS SET NO LIMIT UP TO 3"; P(f"[{ft}] PART 2, {cl}: {R[f'part2_{cl}']}")
    lw = {}; tw = {}
    for h in HS: a = levels(ft, h, 1, "law")[0]; b = levels(ft, h, 100, "twin")[0]; lw[h] = {k: a[k] - L0[h][k] for k in a}; tw[h] = {k: b[k] - L0[h][k] for k in b}; tw[h].update(kids(ft, h, "twin") or {})
    P(f"[{ft}] printed only, law at every radius below v*: change clean {joint(ft, .672, lw[.672], 1)['chi2'] - joint(ft, .672, {}, 1)['chi2']:+.2f}, 17 rows {joint(ft, .672, lw[.672], 0)['chi2'] - joint(ft, .672, {}, 0)['chi2']:+.2f}; shifts " + "; ".join(f"{k} {v:+.3f}" for k, v in lw[.672].items() if abs(v) >= 5e-3))
    t = min(joint(ft, h, tw[h], 0)["chi2"] - joint(ft, h, {}, 0)["chi2"] for h in HS); tc = min(joint(ft, h, tw[h], 1)["chi2"] - joint(ft, h, {}, 1)["chi2"] for h in HS); P(f"[{ft}] TWIN (all below, a0 x 10): chi2 {t:+.1f} on 17 rows, {tc:+.1f} on the clean rows -> {'bites' if t >= 10 else 'DOES NOT BITE'} / {'bites' if tc >= 10 else 'DOES NOT BITE'}"); R["twin"] = [t, tc]
    R["graded"] = {c_: ({"part1": R["part1"][c_], "part2": R[f"part2_{c_}"]} if q_ >= 10 else {"part1": f"NO VERDICT (control +{q_:.1f} of 10; reads {R['part1'][c_]})", "part2": f"NO VERDICT (control +{q_:.1f} of 10; reads {R[f'part2_{c_}']})"}) for c_, q_ in (("clean", tc), ("all17", t))}   # frozen: a control that does not bite gives NO VERDICT
    P(f"[{ft}] AS GRADED, clean rows (headline): Part 1 {R['graded']['clean']['part1']}; Part 2 {R['graded']['clean']['part2']}"); P(f"[{ft}] AS GRADED, with LCDM-based masses: Part 1 {R['graded']['all17']['part1']}; Part 2 {R['graded']['all17']['part2']}")
    N = []; D = []                                              # Part 3
    for n, q in PT.items():
        r, x = q[f"0.672|{ft}|ref"], q[f"0.672|{ft}|r6"]; eL = [s.get("eL") for s in q["spec"]]
        for i, (m, a, b, e, s) in enumerate(zip(q["ML"], r["P"], x["P"], x["info"], eL)):
            if m > 0: D.append((n, math.log10(m / a), math.log10(b / a) if isbelow(e, 1, ft) else 0.0, s / m / LN))
    y, t_, s_ = (np.array([d[i] for d in D]) for i in (1, 2, 3)); g = np.array([[d[0] == n for n in PT] for d in D], float); sc = {n: 0.1 for n in PT}
    for _ in range(30):
        v = s_ ** 2 + (g @ np.array([sc[n] for n in PT])) ** 2; A = np.c_[g, t_]; C = np.linalg.inv(A.T @ (A / v[:, None])); b = C @ (A.T @ (y / v)); rs = y - A @ b
        for j, n in enumerate(PT): u = g[:, j] > 0; sc[n] = math.sqrt(max(1e-4, float(np.mean(rs[u] ** 2 - s_[u] ** 2))))
    a, sa = float(b[-1]), math.sqrt(C[-1, -1]); w1, w0 = abs(a - 1) <= 2 * sa, abs(a) <= 2 * sa; word = "NO POWER" if sa > .5 or w1 == w0 else "STEP SEEN" if w1 else "NO STEP"; R["part3"] = dict(A=a, sigma=sa, word=word, n_below=int((t_ != 0).sum()), template=[float(t_[t_ != 0].min()), float(t_[t_ != 0].max())]); P(f"[{ft}] PART 3 (LCDM-based masses, not a headline): A {a:+.2f} +- {sa:.2f}, {int((t_ != 0).sum())} systems below, template {t_[t_ != 0].min():+.3f} to {t_[t_ != 0].max():+.3f} dex -> {word}")
P(f"\nknown answers: {'ALL PASS' if KA else 'A FAILURE: NO VERDICT'}"); json.dump(dict(lane="CSW", KA=KA, footings=RES), open(os.path.join(HERE, "csw_grade.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "csw_grade.out"), "w").write("\n".join(OUT) + "\nAdopts nothing. kappa = 1/2 FITTED.\n")
