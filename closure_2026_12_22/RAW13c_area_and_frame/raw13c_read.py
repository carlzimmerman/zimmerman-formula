#!/usr/bin/env python3
"""RAW13c read-out: GDC1's own statistics (its functions, read only) on the four versions, the words, the checks. -> raw13c.out, raw13c.json. Adopts nothing; kappa = 1/2 FITTED."""
import glob, json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); TMP = os.path.join(HERE, "tmp"); GDC = os.path.join(REPO, "closure_2026_12_21", "GDC1_cluster_gas_decider"); _t = open(os.path.join(GDC, "gdc1_read.py")).read(); exec(_t[_t.index("def dl("):_t.index("def word(")]); L = []; J = {}
def P(s=""): print(s); L.append(s)
def R(f): p = os.path.join(TMP, f); return json.load(open(p)) if os.path.exists(p) else None
V = {"p0a0": "as before", "p0a1": "area only", "p1a0": "photons only", "p1a1": "both"}; OLD = json.load(open(os.path.join(GDC, "gdc1.json"))); ok = {}
def sample(q, sets, lab="central"): k = [n for n, o in q["fit"].items() if o["set"] in sets and lab in o["sweep"]]; return k, np.array([q["fit"][n]["sweep"][lab]["d"] for n in k]), np.array([q["fit"][n]["sweep"][lab]["e"] for n in k])
def word(D, s): return "ROUTE NOW AGREES" if abs(D) <= 2 * s and abs(D) < .05 else "STILL READS HIGH" if D - 2 * s > 0 else "NOW READS LOW" if D + 2 * s < 0 else "NOT DECIDED"
P("A. raw gas over the eRASS1 catalogue's, lg, light / middle / heavy thirds of the lensing clusters (best slope of the heavy third)")
for v, nm in V.items():
    r = R(f"fit_{v}_terc_central.json"); x = R(f"fit_{v}_xcop.json")["central"]
    if r: J["terc " + v] = r; P(f"   {nm:13s} " + " / ".join(f"{r[t]['d']:+.3f} +- {r[t]['d_sig']:.3f}" for t in "123") + f"  (slope {r['3']['s']:.2f})")
    J["xcop " + v] = x; P(f"      X-COP with its own profiles, median {x['med']:+.3f}: " + ", ".join(f"{k} {a['d']:+.3f}" for k, a in x["per"].items()))
P("B. raw gas over Chandra / XMM gas on clusters where that is known (GDC1's sample P)"); B = {}
for v, nm in V.items():
    q = R(f"gdc_{v}/fit_PX.json")
    if not q: continue
    k, d, e = sample(q, "P"); m, s = mean(d, e), boot(d, e, mean); B[v] = (q, k, d, e, m, s); J["D " + v] = [m, s, len(d)]; P(f"   {nm:13s} D {m:+.4f} +- {s:.4f}, median {np.median(d):+.4f}, n {len(d)}: {word(m, s)}")
N0, N1 = R("fit_p0a0_null.json"), R("fit_p1a1_null.json"); keep = {}
for f in glob.glob(os.path.join(TMP, "keep_*.json")): keep.update(json.load(open(f)))
a = np.array(list(keep.values()), float); ka = R("ka.json"); r0 = R("fit_p0a0_terc_central.json"); st = json.load(open(os.path.join(REPO, "closure_2026_12_09", "RAW13b_g13a_slope_and_emissivity", "raw13b_apec_fit.json")))["sweep"]["central"]; q, k, d, e, D, sD = B["p1a1"]; kp = np.array(q["plant"]); pm, ps, _ = dl(kp[:, 0], kp[:, 1]); mk = [n for n in k if not q["fit"][n]["sweep"]["central"]["edge"]]; r_ = [np.std([q["fit"][n]["sweep"]["central"]["d"] for n in mk]), np.std([q["mutate"][n][0] for n in mk])]
ok["KA"] = max(x[1] for x in ka) == 0; ok["KB"] = bool(np.all(a[:, 1] == a[:, 2])); ok["KC"] = abs(N1["KC"] - 1) < .02; ok["KD"] = max(abs(r0[t]["d"] - st[t]["d"]) for t in "123") <= .003 and abs(J["D p0a0"][0] - OLD["D"]) <= .003; ok["KP"] = abs(pm - .1) <= .03; ok["K2"] = N1["K2_Z"] < 3; ok["MUTATE"] = r_[1] >= 2 * r_[0]
P(f"checks: KA {len(ka)} old profiles rebuilt, largest difference {max(x[1] for x in ka)}; KB {len(a)} tiles, photons kept over listed {a[:, 1].sum() / a[:, 0].sum():.3f}, over the image total {a[:, 1].sum() / a[:, 2].sum():.5f}, tiles where they differ {int(np.sum(a[:, 1] != a[:, 2]))}; KC background ring over inner {N0['KC']:.4f} +- {N0['KC_err']:.4f} before, {N1['KC']:.4f} +- {N1['KC_err']:.4f} after; KD D as before {J['D p0a0'][0]:+.4f} against {OLD['D']:+.4f}; KP {pm:+.3f} +- {ps:.3f}; K2 {N1['K2_Z']:.2f}; MUTATE {r_[0]:.3f} -> {r_[1]:.3f}"); P(f"   {ok}"); GOOD = all(ok[c] for c in ("KA", "KB", "KC", "KD", "KP")); LOOSE = all(ok[c] for c in ("KA", "KC", "KD", "KP")) and bool(np.all(np.abs(a[:, 1] - a[:, 2]) <= 1e-3 * a[:, 2])); P(f"   KB as worded asks for equality and fails: {int(np.sum(np.abs(a[:, 1] - a[:, 2])))} photons of {int(a[:, 2].sum()):,} differ, at most {int(np.max(np.abs(a[:, 1] - a[:, 2])))} in a tile (photons on a pixel's edge). By the letter the words are NOT EVALUABLE; the words below read KB to 1 in 1,000 per tile, a line set after it was seen (DEPARTURES D1): {LOOSE}"); TAG = "" if GOOD else " (KB loosened, D1; NOT EVALUABLE by the letter)"
W = word(D, sD); FR = {}
for lab in q["fit"][k[0]]["sweep"]:
    if lab == "central": continue
    _, x, y = sample(q, "P", lab); m, s = mean(x, y), boot(x, y, mean); P(f"      {lab:10s} {m:+.4f} +- {s:.4f}  {word(m, s)}")
    if word(m, s) != W: FR[lab] = word(m, s)
_, x, y = sample(q, "PX"); m, s = mean(x, y), boot(x, y, mean); P(f"      + X-COP    {m:+.4f} +- {s:.4f}  {word(m, s)} (n {len(x)})"); J["D with X-COP"] = [m, s]
if word(m, s) != W: FR["X-COP added"] = word(m, s)
m, s = float(np.median(d)), boot(d, e, med); P(f"      median     {m:+.4f} +- {s:.4f}  {word(m, s)}")
if word(m, s) != W: FR["median"] = word(m, s)
for i, n in enumerate(k):
    x, y = np.delete(d, i), np.delete(e, i); m, s = mean(x, y), boot(x, y, mean)
    if word(m, s) != W: FR["drop " + n] = f"{word(m, s)} ({m:+.3f} +- {s:.3f})"
P("   by cluster, before -> after: " + "; ".join(f"{n} {B['p0a0'][0]['fit'][n]['sweep']['central']['d']:+.3f} -> {q['fit'][n]['sweep']['central']['d']:+.3f} +- {q['fit'][n]['sweep']['central']['e']:.3f}" for n in q["fit"] if "central" in q["fit"][n]["sweep"] and "central" in B["p0a0"][0]["fit"].get(n, {}).get("sweep", {})))
J.update(word_B=(W if LOOSE else "NOT EVALUABLE") + TAG, fragile_B=FR, checks={a: bool(b) for a, b in ok.items()}); P(f"WORD B: {J['word_B']}" + (f" [FRAGILE: {'; '.join(a + ' -> ' + b for a, b in FR.items())}]" if FR else ""))
for v in ("p0a1", "p1a1"):
    E = R(f"gdc_{v}/fit_E.json")
    if E: g = np.array([(o["sweep"]["central"]["d"], o["sweep"]["central"]["e"]) for o in E["fit"].values() if "central" in o["sweep"] and "cat" in o]); P(f"raw over deep eFEDS gas, {V[v]}: mean {mean(*g.T):+.3f} +- {boot(*g.T, mean):.3f}, median {np.median(g[:, 0]):+.3f}, n {len(g)}")
c = R("fit_p1a1_terc_central.json"); fc = [c[t]["d"] - D for t in "123"]; P("lg F_cal = d - D: " + " / ".join(f"{x:+.3f}" for x in fc) + "; GDC1 handed on " + " / ".join(f"{x:+.3f}" for x in OLD["lgF_cal"]) + f"; largest change {max(abs(x - y) for x, y in zip(fc, OLD['lgF_cal'])):.3f}"); J["lgF_cal"] = fc
gas = {"NEW": [[c[t]["d"] for t in "123"], c["3"]["s"]], "NEWlo": [[c[t]["d"] - c[t]["d_sig"] for t in "123"], c["3"]["s"]], "NEWhi": [[c[t]["d"] + c[t]["d_sig"] for t in "123"], c["3"]["s"]], "NEWcal": [fc, c["3"]["s"]]}
for n in ("0.9", "1.1", "1.17"):
    r = R(f"fit_p1a1_terc_area_x{n}.json")
    if r: gas["NEWx" + n] = [[r[t]["d"] for t in "123"], r["3"]["s"]]
json.dump(gas, open(os.path.join(TMP, "gas_read.json"), "w")); G = {}; NAME = {"KD16": "16 December: A4 gas, stars 0.034, record shear", "C": "new raw gas, stars 0.034, record shear", "Ccal": "  the same, calibrated shear", "C09": "  area x0.9", "C11": "  area x1.1", "C117": "  area x1.17", "Clo": "  gas less 1 sigma", "Chi": "  gas plus 1 sigma", "Cs": "  slope held at 2.825 (post hoc)", "Cscal": "  slope held at 2.825, calibrated shear (post hoc)", "M": "new raw gas, measured stars, record shear", "Mcal": "  the same, calibrated shear", "Ms": "  slope held at 2.825 (post hoc)", "Mscal": "  slope held at 2.825, calibrated shear (post hoc)", "Mk": "  gas less D, record shear (post hoc)", "Mkcal": "  gas less D, calibrated shear (post hoc)", "K0_A4": "16 December cell, reproduced"}
for f in sorted(glob.glob(os.path.join(TMP, "grade", "*.json"))):
    o = json.load(open(f)); t = os.path.basename(f)[:-5]; G[t] = {ft: [o["cells"][ft][h]["G-OUT-M3"]["Z"] for h in ("h0672", "h0686")] + [sorted({x for h in o["cells"][ft] for x, y in o["cells"][ft][h].items() if abs(y["Z"]) > 2})] for ft in ("canonical", "alt")}
if G:
    P("C. the gate's outer heavy cell, Z at h 0.672 / 0.686 (line 2)"); [P(f"   {NAME.get(t, t):50s} " + " | ".join(f"{ft} {g[0]:+.3f} / {g[1]:+.3f}, over 2: {', '.join(g[2]) or 'none'}" for ft, g in G[t].items())) for t in NAME if t in G]
    if "C" in G:
        for ft in ("canonical", "alt"): w = lambda t: "STANDS" if max(abs(x) for x in G[t][ft][:2]) <= 2 else "DOES NOT STAND"; fr = [NAME[t].strip() for t in ("Ccal", "C09", "C11", "C117", "Clo", "Chi") if t in G and w(t) != w("C")]; J[f"word_C {ft}"] = (w("C") if LOOSE else "NOT EVALUABLE") + TAG; P(f"WORD C [{ft}]: the 16 December pass {J[f'word_C {ft}']}" + (f" [FRAGILE: {', '.join(fr)}]" if fr else ""))
K1 = {}
for f in glob.glob(os.path.join(TMP, "slope_p1a1_*.json")): o = json.load(open(f)); K1.setdefault(o["true"], []).append((o["s"], o["s_sig"], o["d"]))
for q_, v in sorted(K1.items()): m = np.median(np.array(v), 0); P(f"D. post hoc, RAW13b's slope control on the new profiles: planted {q_:.3f} comes back {m[0]:.3f} +- {m[1]:.3f} ({len(v)} seeds), level {m[2]:+.3f}: {'PASS' if abs(m[0] - q_) <= m[1] else 'FAIL'}"); J[f"K1 {q_}"] = list(map(float, m))
P("   slopes light / middle / heavy: before " + " / ".join(f"{r0[t]['s']:.2f} +- {r0[t]['s_sig']:.2f}" for t in "123") + "; now " + " / ".join(f"{c[t]['s']:.2f} +- {c[t]['s_sig']:.2f}" for t in "123"))
for fs in ("0.034", "0.0615"):
    o = json.load(open(os.path.join(TMP, "k1000", f"PRIMARY_{fs}.json")))["cells"]; b = json.load(open(os.path.join(REPO, "closure_2026_12_09", "RAW13b_g13a_slope_and_emissivity", "cache_grade", f"APEC_PRIMARY_{fs}.json")))["cells"]; g = lambda o, ft: " / ".join(f"{o[ft][h]['G-OUT-M3']['Z']:+.3f}" for h in ("h0672", "h0686")); J[f"k1000 {fs}"] = {ft: g(o, ft) for ft in o}; P(f"   the 9 December test's own cell (KiDS-1000), stars {fs}: " + " | ".join(f"{ft} {g(b, ft)} -> {g(o, ft)}" for ft in ("canonical", "alt")))
J["grade"] = G; json.dump(J, open(os.path.join(HERE, "raw13c.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "raw13c.out"), "w").write("\n".join(L) + "\nInformation only; adopts nothing; G13a stays NOT DECIDED. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.\n")
