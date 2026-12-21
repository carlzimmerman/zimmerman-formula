#!/usr/bin/env python3
"""MIC1 read-out (FROZEN_CRITERIA.md, commit b832a2fdfc): checks, the headline and its fragility list.
    python3 -I mic1_read.py      -> mic1.out, mic1.json         kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import glob, json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); sys.dont_write_bytecode = True
sys.path.insert(0, HERE); import mic1_inputs as I; sys.path.pop(0)
OUT = []
def P(s=""): print(s); OUT.append(s)
J = lambda *p: json.load(open(os.path.join(REPO, *p)))
K = {os.path.basename(f)[:-5]: json.load(open(f)) for f in glob.glob(os.path.join(HERE, "cache_grade", "*.json"))}; H = json.load(open(os.path.join(HERE, "mic1_hsc.json"))); FT, HH = ("canonical", "alt"), ("h0672", "h0686"); HS = {"h0672": 0.672, "h0686": 0.686}
P("MIC1: form B's cluster rule, unchanged, with measured stars and calibrated gas; kappa = 1/2, 5.41 and L* FITTED; cold dark energy, never a particle")
A = "deepseek_push/AGENTS_2026_12_14_CLOSURE/G13A_LEGACY_RAWGAS/cache_grade"; z = lambda o, f, h, k: o["cells"][f][h][k]["Z"]; ck = {}
def cmp(a, b): return max(abs(z(a, f, h, k) - z(b, f, h, k)) for f in FT for h in HH for k in a["cells"][f][h])
ck["KA1"] = cmp(K["S0_G1"], J(A, "MAIN_legacy_apec_0.034.json")); P(f"KA1 A4's MAIN through the per-cluster path: largest |dZ| over 60 cells {ck['KA1']:.4f} (line 0.005) {'PASS' if ck['KA1'] <= .005 else 'FAIL'}")
ck["KA2"] = cmp(K["S0_G0"], J(A, "K0_legacy_recordgas_0.034.json")); P(f"KA2 record gas on Legacy: {ck['KA2']:.4f} (line 0.005) {'PASS' if ck['KA2'] <= .005 else 'FAIL'}")
a = [z(K["KA3_k1000_uniform"], "canonical", h, "G-OUT-M3") for h in HH]; ck["KA3"] = max(abs(a[0] - 1.49), abs(a[1] - 1.30)); P(f"KA3 uniform f* 0.323 on KiDS-1000: {a[0]:+.3f} / {a[1]:+.3f} against SBC1 +1.49 / +1.30 (line 0.03) {'PASS' if ck['KA3'] <= .03 else 'FAIL'}")
b = (H["S0_G0|canonical|0.672"]["out"]["v"], H["S1_G0|canonical|0.672"]["out"]["v"]); ck["KA4"] = max(abs(b[0] - .2392), abs(b[1] - .1515)); P(f"KA4 HSC base {b[0]:+.4f}, measured stars {b[1]:+.4f} against +0.2392 / +0.1515 (line 0.001) {'PASS' if ck['KA4'] <= .001 else 'FAIL'}")
m3 = lambda t: [z(K[t], "canonical", h, "G-OUT-M3") for h in HH]; dm = m3("MUTATE")[0] - m3("MAIN")[0]; dh = H["MUTATE|canonical|0.672"]["out"]["v"] - H["MAIN|canonical|0.672"]["out"]["v"]
P(f"MUTATE stars x10: G-OUT-M3 moves {dm:+.2f}, HSC level {dh:+.3f} dex: {'BITES' if abs(dm) > 2 and abs(dh) > .05 else 'DOES NOT BITE'}"); GOOD = ck["KA1"] <= .005 and ck["KA2"] <= .005 and ck["KA3"] <= .03 and ck["KA4"] <= .001
S = J("closure_2026_11_19", "SBC1_cluster_stellar_budget", "sbc1_results.json"); PT = {n: S["cag2"][k]["word"] for k, n in (("S1", "LoCuSS"), ("S2", "CCCP"), ("S3", "CLASH"), ("S4", "XXL"))}; PT["SPT"] = S["cag5"]["SPT"]["word"]
xc = S["record"]["REC"]["primary"]["xcop"]; PT["X-COP"] = "PASSES" if all(abs(v["mean"]) <= .05 and v["rms"] <= .10 for v in xc.values()) else "FAILS"; EF = {k: S["cag5"][k]["word"] for k in S["cag5"] if k.startswith("E1")}
def grade(t):
    bad = sorted({k for f in FT for h in HH for k, v in K[t]["cells"][f][h].items() if abs(v["Z"]) > 2}); w = {q: [H[f"{t}|canonical|{HS[h]}"][q]["word"] for h in HH] for q in ("out", "anc", "shape")}; hs = {q: all(x == "PASSES" for x in v) for q, v in w.items()}
    a, b = "G-OUT-M3" not in bad, hs["out"]; other = [k for k in bad if k != "G-OUT-M3"] + [n for q, n in (("anc", "HSC 0.5-1.4 Mpc"), ("shape", "HSC shape")) if not hs[q]] + [n for n, x in PT.items() if x != "PASSES"]
    return ("CLOSED ON INPUTS" if a and b and not other else f"CARD KEY AND HSC PASS, BREAKS {', '.join(other)}" if a and b else "PARTLY" if a or b else "DOES NOT CLOSE"), bad, w
P("\nKiDS-Legacy (15 keys, both h, both footings) and HSC, per cell")
for t, (st, g, _) in I.CELLS.items():
    if t == "MUTATE": continue
    hd, bad, w = grade(t); o = H[f"{t}|canonical|0.672"]; o2 = H[f"{t}|canonical|0.686"]; a = m3(t); P(f"  {t:10s} stars {st:7s} gas {g:8s} f* {K[t]['fs_median']:.3f} | G-OUT-M3 {a[0]:+.2f} / {a[1]:+.2f}, over 2: {', '.join(bad) or 'none'} | HSC outer {o['out']['v']:+.3f} / {o2['out']['v']:+.3f} (Z {o['out']['Z']:+.1f}), 0.5-1.4 {o['anc']['v']:+.3f}, shape {o['shape']['v']:+.3f} | {hd}")
HD, bad, w = grade("MAIN"); HD = HD if GOOD else "NOT EVALUABLE"; FR = {t: grade(t)[0] for t in ("S1_G0", "S1_G1", "Dminus", "Dplus", "ARF11", "K18", "icl0", "icl40", "imf1.5", "imf1.78", "slope2777") if grade(t)[0] != HD}
P(f"\nSamples with their own pointed gas, measured stars (SBC1, unchanged): {PT}; eFEDS {EF}")
P(f"\nHEADLINE: {HD}{' [FRAGILE: ' + '; '.join(f'{k} -> {v}' for k, v in FR.items()) + ']' if FR else ''}"); P(f"  in the same sentence, eFEDS: {'; '.join(f'{k[3:]} {v}' for k, v in EF.items())}")
P("\nKiDS-1000 beside: " + "; ".join(f"{t} G-OUT-M3 " + " / ".join(f"{x:+.2f}" for x in m3(t)) for t in ("MAIN_k1000", "S1_G0_k1000")))
P("\nOffsets in dex, lg(measured / predicted), outer band, canonical, h 0.672"); D = {}
for t in ("S0_G0", "S0_G1", "S1_G0", "MAIN", "S1_G1"):
    c = K[t]["cells"]["canonical"]["h0672"]["G-OUT-M3"]; l, s = math.log10(c["meas"] / c["pred"]), c["s"] / c["meas"] / math.log(10); o = H[f"{t}|canonical|0.672"]["out"]; d, sd = o["v"] - l, math.hypot(o["s"], s); D[t] = dict(kids=[l, s], hsc=[o["v"], o["s"]], diff=[d, sd]); P(f"  {t:6s} KiDS heavy {l:+.3f} +- {s:.3f}; HSC {o['v']:+.3f} +- {o['s']:.3f}; HSC minus KiDS {d:+.3f} +- {sd:.3f} ({d / sd:+.1f} sigma)")
P("LCDM with the halo set by the same baryons (share 0.90 x 0.157), HSC outer: " + "; ".join(f"{t} {H['LCDM|' + t]['out']['v']:+.3f} (Z {H['LCDM|' + t]['out']['Z']:+.1f})" for t in ("S0_G0", "S1_G0", "MAIN", "S1_G1")))
json.dump(dict(headline=HD, fragile=FR, checks=ck, pointed=PT, efeds=EF, offsets=D, main_over2=bad), open(os.path.join(HERE, "mic1.json"), "w"), indent=1); open(os.path.join(HERE, "mic1.out"), "w").write("\n".join(OUT) + "\n")
