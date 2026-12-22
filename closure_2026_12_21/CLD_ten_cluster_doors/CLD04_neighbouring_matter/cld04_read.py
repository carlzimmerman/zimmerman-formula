#!/usr/bin/env python3
"""CLD04 reading (PLAN.md sections 6 and 7): shifts for the shared tool, the 15 KiDS keys, the gate card's cell, the joint fits and the word.
    python3 -I cld04_read.py   -> shifts.json, shifts_bracket.json, shifts_none.json, cld04.json, cld04.out      (cld04_hsc.py, cld04_kids.py, cld04_rival_kids.py, cld04_zone.py, cld04_second.py first)
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; moves no gate word."""
import json, math, os, sys
import numpy as np
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); UPD = os.path.dirname(HERE); D21 = os.path.dirname(UPD); L1 = os.path.join(D21, "LSC1_one_lensing_scale", "cache"); J = lambda *p: json.load(open(os.path.join(*p)))
sys.path.insert(0, UPD); import cld_joint as CJ; sys.path.pop(0); NAME = CJ.NAME; KK = CJ._n["KK"]; OUT = []; RES = {}; HS = (.672, .686); HKS = {.672: "h0672", .686: "h0686"}; FT = ("canonical", "alt")
def P(s=""): print(s, flush=True); OUT.append(s)
C = {t: J(HERE, f"kids_{t}.json")["cells"] for t in ("base.off", "base.sum", "base.excl", "base.sumx5", "M1.both", "gateA4.both", "gateG0.both")}; C["M1.off"], C["gateA4.off"], C["gateG0.off"] = (C[f"{x}.both"] for x in ("M1", "gateA4", "gateG0")); TZ = dict(np.load(os.path.join(HERE, "kids_terms.npz"))); NB = {x: {**{k: TZ[k] for k in ("T3M", "I", "TID")}, **{k.split("|")[1]: v for k, v in TZ.items() if k.startswith(x + "|")}} for x in ("M1", "gateA4", "gateG0", "base")}; ST = J(L1, "LEG_bin_G0.json")["cells"]; H = {h: J(HERE, f"hsc_{h}.json") for h in HS}; RK = {h: J(HERE, f"rival_kids_{h}.json") for h in HS}
def add(inp, tr, ft, h, k):
    """what the term adds to a key's prediction: from the grader for the base inputs, from the stored per-cluster terms (canonical) for the others"""
    if inp == "base": return C[f"{inp}.{tr}"][ft][HKS[h]][k]["pred"] - C[f"{inp}.off"][ft][HKS[h]][k]["pred"]
    return offline(NB[inp], NB[inp][tr], h, k)
def offline(X, a, h, k): j = HS.index(h); w, b = (np.arange(len(X["T3M"])), slice(0, 3)) if k == "G-IN-Mall" else (X["I"][X["TID"] == int(k[-1]) - 1], slice(3, 6)) if k.startswith("G-MID-T") else (np.where(X["T3M"] == int(k[-1]) - 1)[0], slice(6, 8)); return float((X["W"] * X["fr"] * a)[j][w][:, b].sum() / X["C"][j][w][:, b].sum())
P("CLD04: matter in neighbouring structures added to form B. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing\n")
ka = max(abs(C["base.off"][f][k][n][x] - ST[f][k][n][x]) for f in FT for k in HKS.values() for n in ST[f][k] for x in ("pred", "meas", "s")); ho = J(HERE, "hsc_off.json"); jo = CJ.joint([], "formb"); P(f"KA2 term off: 15 KiDS keys {ka:.0e}, HSC rows {ho['formb']:.0e}, the rival's HSC rows {ho['rival']:.0e}, its KiDS rows {max(RK[h]['check'] for h in HS):.0e}, tool's chi-square {jo['chi2']:.2f} (22.30): {'PASS' if max(ka, ho['formb'], ho['rival'], *(RK[h]['check'] for h in HS)) < 1e-6 and abs(jo['chi2'] - 22.30) < .005 else 'FAIL'}")
B0 = NB["base"]; ko = max(abs(offline(B0, B0["add"], h, k) - add("base", "sum", "canonical", h, k)) for h in HS for k in KK); g0 = max(abs(C[f"{x}.off"]["canonical"][HKS[h]][k]["pred"] - J(L1, f"{y}.json")["cells"]["canonical"][HKS[h]][k]["pred"]) for x, y in (("gateA4", "GATE_LEG_bin_G1"), ("gateG0", "GATE_LEG_bin_G0")) for h in HS for k in KK); P(f"stored per-cluster terms summed here against the grader's own answer, base inputs: {ko:.0e}; gate inputs with the term off against LSC1: {g0:.0e}: {'PASS' if max(ko, g0) < 1e-6 else 'FAIL'}")
# ---------------- 15 keys
P("\nKiDS-Legacy, calibrated shear, measured stars, catalogue gas: score of every key, h 0.672 / 0.686 (canonical; alt within 0.01)"); P(f"{'key':12s} {'prediction':>10s} {'term':>7s} {'share':>6s}    no term           summed            exclusion         summed x 5"); keys = list(ST["canonical"]["h0672"]); Z = {}
for t in ("off", "sum", "excl", "sumx5"): Z[t] = {(f, h, k): (ST[f][HKS[h]][k]["meas"] - C[f"base.{t}"][f][HKS[h]][k]["pred"]) / ST[f][HKS[h]][k]["s"] for f in FT for h in HS for k in keys}
for k in keys: p0 = C["base.off"]["canonical"]["h0672"][k]["pred"]; P(f"{k:12s} {p0:10.3f} {add('base', 'sum', 'canonical', .672, k):+7.3f} {add('base', 'sum', 'canonical', .672, k) / p0:+6.1%}    " + "     ".join(f"{Z[t]['canonical', .672, k]:+.2f} / {Z[t]['canonical', .686, k]:+.2f}" for t in ("off", "sum", "excl", "sumx5")))
over = lambda t: sorted({k for (f, h, k), v in Z[t].items() if abs(v) > 2}); newly = lambda t: sorted({k for (f, h, k), v in Z[t].items() if abs(v) > 2 and abs(Z["off"][f, h, k]) <= 2}); fa = max(abs(Z[t]["alt", h, k] - Z[t]["canonical", h, k]) for t in Z for h in HS for k in keys)
P(f"over 2: no term {over('off')}, summed {over('sum')} (newly {newly('sum')}), exclusion {over('excl')} (newly {newly('excl')}); footings differ by at most {fa:.3f}"); mut = newly("sumx5"); P(f"MUTATE summed term x 5 takes from inside 2 to outside: {mut or 'none'}: {'BITES' if mut else 'DOES NOT BITE'}")
# ---------------- gate cell
P("\nThe gate card's cell G-OUT-M3 in LSC1's readings, h 0.672 / 0.686, line 2: no term, summed, exclusion"); GC = {}; m1 = J(D21, "MIC1_measured_inputs_clusters", "cache_grade", "S0_G0.json")["cells"]
for lab, src, inp in (("card's own inputs (stars 0.034, A4 gas), record's shear", J(L1, "GATE_ONE_G1.json")["cells"], "gateA4"), ("card's own inputs, calibrated shear", J(L1, "GATE_LEG_bin_G1.json")["cells"], "gateA4"), ("measured stars, catalogue gas, record's shear", J(L1, "ONE.json")["cells"], "base"), ("measured stars, catalogue gas, calibrated", J(L1, "LEG_bin_G0.json")["cells"], "base"), ("stars 0.034, catalogue gas, record's shear", m1, "gateG0"), ("stars 0.034, catalogue gas, calibrated", J(L1, "GATE_LEG_bin_G0.json")["cells"], "gateG0")):
    v = {t: [(lambda c, a: (c["meas"] - c["pred"] - a) / c["s"])(src["canonical"][HKS[h]]["G-OUT-M3"], 0 if t == "off" else add(inp, t, "canonical", h, "G-OUT-M3")) for h in HS] for t in ("off", "sum", "excl")}; GC[lab] = v; P(f"  {lab:58s} " + "    ".join(f"{a:+.2f} / {b:+.2f}" for a, b in v.values()))
# ---------------- shifts for the tool
SH = {t: {"formb": {}, "lcdm": {}} for t in ("sum", "excl", "none")}; HR = {"HSC outer": "out", "HSC 0.5-1.4 Mpc": "anc"}; grid, LC, FK = CJ._n["grid"], CJ._n["LC"], CJ._n["FK"]; dm = 0
for i, k in enumerate(KK):
    for h in HS:
        hk = HKS[h]; pr = lambda mm: grid(mm, lambda j: math.log10(j["cells"]["canonical"][hk][k]["pred"]), FK[k]); p = LC["canonical"][hk][k]["pred"] * 10 ** (pr("M1") - pr("base")); dm = max(dm, abs(math.log10(C["M1.off"]["canonical"][hk][k]["pred"] / p))); r0 = (LC["canonical"][hk][k]["meas"] / p - 1) / CJ.LN; assert abs(r0 - CJ.rows("canonical", h)[0][i]) < 1e-9
        for t in ("sum", "excl"): SH[t]["formb"].setdefault(NAME[i], {})[str(h)] = [-math.log10(1 + add("M1", t, "canonical", h, k) / p), 0.]
        for t in ("none", "excl"): SH[t]["lcdm"].setdefault(NAME[i], {})[str(h)] = [math.log10(RK[h][t][k] / RK[h]["sum"][k]), 0.]
for n, b in HR.items():
    for h in HS:
        for t in ("sum", "excl"): SH[t]["formb"].setdefault(n, {})[str(h)] = [H[h][f"formb|canonical|{t}"][b][0] - H[h]["formb|canonical|off"][b][0], 0.]
        for t in ("none", "excl"): SH[t]["lcdm"].setdefault(n, {})[str(h)] = [H[h][f"lcdm|{t}"][b][0] - H[h]["lcdm|sum"][b][0], 0.]
main = {"formb": {n: {h: [d, math.hypot((d - SH["excl"]["formb"][n][h][0]) / 2, .10 * d)] for h, (d, _) in v.items()} for n, v in SH["sum"]["formb"].items()}, "lcdm": {}}
rnd = lambda q: {m: {n: {h: [round(x, 5) for x in y] for h, y in v.items()} for n, v in q[m].items()} for m in ("formb", "lcdm")}
for f, q in (("shifts.json", main), ("shifts_bracket.json", SH["excl"]), ("shifts_none.json", {"formb": {}, "lcdm": SH["none"]["lcdm"]})): json.dump(rnd(q), open(os.path.join(HERE, f), "w"), indent=1)
P(f"\nChange of lg(data / prediction), dex, h 0.672 / 0.686 (M1 gas in the grader against JCF1's ratio: {dm:.4f} dex)"); P(f"{'row':26s} form B summed (own error)          form B exclusion       rival: none for summed   rival: exclusion for summed")
for n in list(main["formb"]): a, b, c, d = main["formb"][n], SH["excl"]["formb"][n], SH["none"]["lcdm"][n], SH["excl"]["lcdm"][n]; P(f"{n:26s} {a['0.672'][0]:+.4f} / {a['0.686'][0]:+.4f} ({a['0.672'][1]:.4f})      {b['0.672'][0]:+.4f} / {b['0.686'][0]:+.4f}      {c['0.672'][0]:+.4f} / {c['0.686'][0]:+.4f}      {d['0.672'][0]:+.4f} / {d['0.686'][0]:+.4f}")
# ---------------- joint fits
def common(h, foot):
    """the treatment's uncertainty as ONE shared offset (half of summed minus exclusion, one sigma) in place of independent errors"""
    r, S, q, st = CJ.rows(foot, h); T = CJ.terms(q, st); r, S = CJ.put(r, S, SH["sum"]["formb"], h); v = np.array([(SH["excl"]["formb"][n][str(h)][0] - SH["sum"]["formb"][n][str(h)][0]) / 2 if n in SH["sum"]["formb"] else 0. for n in NAME]); return CJ.evaluate(r, S, T + [("neighbours, treatment", v, 0., 1.)])[:3]
P("\nJoint fit, 17 rows: chi-square and p, h 0.672 / 0.686"); JT = {}; cell = lambda F, m, ft: [CJ.joint(F, m, foot=ft, h=h) for h in HS]; show = lambda o: " / ".join(f"{x['chi2']:.2f} (p {x['p']:.3f})" for x in o)
for ft in FT:
    for lab, F in (("no term (JCF1)", []), ("summed, own errors (shifts.json)", [rnd(main)]), ("summed, no extra error", [SH["sum"]]), ("exclusion", [SH["excl"]])): JT["formb", ft, lab] = o = cell(F, "formb", ft); P(f"  form B {ft:9s} {lab:34s} {show(o)}   share asked for {o[0]['share'][0]:.2f} / {o[1]['share'][0]:.2f}   {o[0]['word']} / {o[1]['word']}")
    c = [common(h, ft) for h in HS]; P(f"  form B {ft:9s} {'summed, one shared error':34s} " + " / ".join(f"{x:.2f} (p {p:.3f})" for x, n, p in c)); JT["formb", ft, "shared"] = c
for lab, F in (("summed (JCF1)", []), ("no term", [{"lcdm": SH["none"]["lcdm"]}]), ("exclusion", [{"lcdm": SH["excl"]["lcdm"]}])): JT["lcdm", lab] = o = cell(F, "lcdm", "canonical"); P(f"  standard cosmology {lab:33s} {show(o)}   {o[0]['word']} / {o[1]['word']}")
P("\nScores on lensing error alone, h 0.672 / 0.686: form B no term, summed (no extra error), exclusion | standard cosmology summed, exclusion"); a, b, c, d, e = JT["formb", "canonical", "no term (JCF1)"], JT["formb", "canonical", "summed, no extra error"], JT["formb", "canonical", "exclusion"], JT["lcdm", "summed (JCF1)"], JT["lcdm", "exclusion"]; sc = lambda o, i: [o[j]["raw"][i] / o[j]["own"][i] for j in (0, 1)]
for i, n in enumerate(NAME): P(f"  {n:26s} " + "   ".join("{:+.1f} / {:+.1f}".format(*sc(o, i)) for o in (a, b, c)) + "   |   " + "   ".join("{:+.1f} / {:+.1f}".format(*sc(o, i)) for o in (d, e)))
P(f"  largest: form B no term {max(abs(x) for i in range(17) for x in sc(a, i)):.1f}, summed {max(abs(x) for i in range(17) for x in sc(b, i)):.1f}, exclusion {max(abs(x) for i in range(17) for x in sc(c, i)):.1f}; standard cosmology summed {max(abs(x) for i in range(17) for x in sc(d, i)):.1f}, exclusion {max(abs(x) for i in range(17) for x in sc(e, i)):.1f}")
# ---------------- word
def word(t):
    o = JT["formb", "canonical", "summed, own errors (shifts.json)" if t == "sum" else "exclusion"]; o2 = JT["formb", "alt", "summed, own errors (shifts.json)" if t == "sum" else "exclusion"]; z0, z1 = a, (b if t == "sum" else c); bk = newly(t) + [l for l, v in GC.items() if any(abs(v["off"][j]) <= 2 < abs(v[t][j]) for j in (0, 1))]
    if bk: return "BREAKS A KEY", bk
    fall = [min(a[j]["chi2"] - o[j]["chi2"], JT["formb", "alt", "no term (JCF1)"][j]["chi2"] - o2[j]["chi2"]) for j in (0, 1)]; cr = {n: [(abs(sc(z0, i)[j]) > 2) != (abs(sc(z1, i)[j]) > 2) for j in (0, 1)] for i, n in enumerate(NAME)} | {"gate cell, " + l: [(abs(v["off"][j]) > 2) != (abs(v[t][j]) > 2) for j in (0, 1)] for l, v in GC.items()}
    both, one = [n for n, x in cr.items() if all(x)], [n for n, x in cr.items() if any(x) and not all(x)]; why = [f"chi-square falls by {fall[0]:.2f} / {fall[1]:.2f}"] + [f"crosses 2 at both h: {n}" for n in both] + [f"at one h: {n}" for n in one]
    return ("MATTERS" if min(fall) >= 4 or both else "MATTERS [ONE h]" if one else "SMALL"), why
W = {t: word(t) for t in ("sum", "excl")}; ZW = J(HERE, "zone.json")["zone"]["word"] if os.path.exists(os.path.join(HERE, "zone.json")) else "not run"
for t, l in (("sum", "summed as the rival sums it (primary)"), ("excl", "exclusion (bracket)")): P(f"\n{l}: {W[t][0]}: " + "; ".join(W[t][1]))
P(f"\nWORD: {W['sum'][0]}{' [HANGS ON THE TREATMENT]' if W['sum'][0] != W['excl'][0] else ''};  treatment nearer to simulated haloes: {ZW}"); RES.update(word=W["sum"][0], word_bracket=W["excl"][0], zone=ZW, why=W, mutate=mut, gate=GC, keys={t: {f"{f}|{h}|{k}": v for (f, h, k), v in Z[t].items()} for t in Z}, joint={"|".join(k): [x["chi2"] if isinstance(x, dict) else x[0] for x in v] for k, v in JT.items()})
json.dump(RES, open(os.path.join(HERE, "cld04.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "cld04.out"), "w").write("\n".join(OUT) + "\n")
