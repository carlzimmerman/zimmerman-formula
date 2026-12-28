#!/usr/bin/env python3
"""Reads the skies made again with the cut on fast pairs and writes every number the corrected notes quote. python3 -B wcn1_read.py -> wcn1_numbers.json, wcn1_read.out
Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled."""
import sys; sys.dont_write_bytecode = True
import glob, json, math, os
import numpy as np
import wcn1_cut as W
HERE = W.HERE; F = ("canonical", "alt"); REG = {"canonical": (1.1375, .0629), "alt": (1.1575, .0572)}; out, J = [], {}
def P(s=""): print(s); out.append(s)
rd = lambda d: [json.load(open(f)) for f in sorted(glob.glob(d))]
def sm(v): v = np.asarray(v, float); return dict(n=len(v), mean=float(v.mean()), sd=float(v.std(ddof=1)), sem=float(v.std(ddof=1) / len(v) ** .5))
old, new, fresh, aud = os.path.join(W.TIA1, "work", "skies"), os.path.join(W.BIG, "tia1", "skies"), os.path.join(W.BIG, "tia1_new", "skies"), os.path.join(W.BIG, "tia1_audit", "skies")
P("DR4TIA1's skies through the registered fit: as published, then with the catalogue's cut on fast pairs (same seeds)"); J["tia1"] = {}
D = os.path.join(W.ROOT, "closure_2026_12_05", "DR4TIA1_blind_triple_injection_audit"); REAL = 0.1918
P0 = rd(f"{aud}/sky_P0_*.json"); base = {k: np.mean([x["grp"][k] for x in P0], 0) for k in "SMR"}
CMP = json.load(open(os.path.join(D, "tia1_compare.json"))); V = json.load(open(os.path.join(HERE, "wcn1_veto.json")))
data = {k: (1 + np.array(CMP["data_excess"][k])) * np.array(CMP["ref"][k]) / base[k] - 1 for k in "SMR"}      # the pairs' own excess, over Newton skies that have the cut
P("the pairs themselves over Newton skies with the cut: by separation " + " ".join(f"{x:+.3f}" for x in data["S"]) + "; light / heavy half " + " ".join(f"{x:+.3f}" for x in data["M"]) + "; RUWE thirds " + " ".join(f"{x:+.3f}" for x in data["R"]))
J["data_excess"] = {k: data[k].tolist() for k in "SMR"}
for p in ("P0", "PLO", "PDR4", "PC", "PHI", "T2", "TBc", "TBa"):
    O = rd(f"{old}/sky_{p}_*.json"); N = rd(f"{(new if p[:2] == 'TB' else aud)}/sky_{p}_*.json"); C = rd(f"{fresh}/sky_{p}_*.json"); r = {}
    if p[:2] != "TB": a, b = json.load(open(f"{new}/sky_{p}_000.json")), json.load(open(f"{aud}/sky_{p}_000.json")); r["audit_sky_reproduced"] = a["fit"] == b["fit"]
    r["share"] = [float(np.mean([x["comp"]["share_pairs_with_companion"] for x in s])) for s in (O, N)]; r["Mc"] = [float(np.mean([x["comp"]["mean_Mc"] for x in s])) for s in (O, N)]
    for f in F:
        o, n = sm([x["fit"][f]["g"] for x in O]), sm([x["fit"][f]["g"] for x in N]); g, t = REG[f]; gs = np.array([x["fit"][f]["g"] for x in N])
        r[f] = dict(published=o, cut=n, short=(g - n["mean"]), short_sigma=(g - n["mean"]) / t, reach=float(np.mean(gs >= g)), kappa=float(np.mean([x["fit"][f]["kap"] for x in N])))
        if len(C) > 1: c = sm([x["fit"][f]["g"] for x in C]); r[f]["fresh"] = c; r[f]["reach_fresh"] = int(sum(x["fit"][f]["g"] >= g for x in C)); r[f]["largest_both"] = float(max([x["fit"][f]["g"] for x in C] + gs.tolist())); r[f]["fresh_z"] = (c["mean"] - n["mean"]) / math.hypot(c["sem"], n["sem"])
    if p not in ("P0", "TBc", "TBa"):                                       # the lane's own rule: veto share within a factor 2; share of skies that reach the registered value; seven-bin chi2 below 14.37
        E = {k: np.array([np.array(x["grp"][k]) / base[k] - 1 for x in N]) for k in "SMR"}; z = {k: (data[k] - E[k].mean(0)) / E[k].std(0, ddof=1) for k in E}
        r["z"] = {k: z[k].tolist() for k in z}; r["chi2_bins"] = float((z["S"] ** 2).sum()); r["chi2_published"] = CMP["pops"][p]["groups"]["S"]["chi2"]; r["veto_ratio"] = [V[p]["published"] / .192, V[p]["ratio"]]; ok = .5 <= V[p]["ratio"] <= 2
        for f in F: q = r[f]["reach"]; r[f]["word_published"] = CMP["pops"][p]["foot"][f]["word"].split(" (")[0]; r[f]["word"] = "NO WORD" if not ok else "REPRODUCE" if .16 <= q <= .84 else "FALL SHORT" if q < .16 else "OVERSHOOT"
    r["excess"] = {k: (np.mean([x["grp"][k] for x in N], 0) / base[k] - 1).round(4).tolist() for k in "SMR"}; J["tia1"][p] = r
    P(f"{p:5s} n {r['canonical']['cut']['n']:2d}  pairs with a hidden star {r['share'][0]:.3f} -> {r['share'][1]:.3f}  " + "  ".join(f"{f}: {r[f]['published']['mean']:.4f} -> {r[f]['cut']['mean']:.4f} (sd {r[f]['cut']['sd']:.3f}, error {r[f]['cut']['sem']:.4f}); short by {r[f]['short_sigma']:.2f}; reach it {r[f]['reach']:.2f}; scale {r[f]['kappa']:.3f}" + (f"; new seeds {r[f]['fresh']['mean']:.4f} ({r[f]['fresh_z']:+.1f})" if "fresh" in r[f] else "") for f in F) + (f"  same as the audit: {r['audit_sky_reproduced']}" if "audit_sky_reproduced" in r else ""))
for p in ("PLO", "PDR4", "PC", "PHI", "T2"): e = J["tia1"][p]["excess"]; P(f"  {p}: excess over Newton skies by separation {e['S']}, light / heavy half {e['M']}, RUWE thirds {e['R']}\n      errors of the pairs from it: light / heavy {np.round(J['tia1'][p]['z']['M'], 1).tolist()}, RUWE thirds {np.round(J['tia1'][p]['z']['R'], 1).tolist()}; seven bins chi2 {J['tia1'][p]['chi2_published']:.1f} -> {J['tia1'][p]['chi2_bins']:.1f} (line 14.37); vetoed over DR4's {J['tia1'][p]['veto_ratio'][0]:.2f} -> {J['tia1'][p]['veto_ratio'][1]:.2f}; words " + "; ".join(f"{f}: {J['tia1'][p][f]['word_published']} -> {J['tia1'][p][f]['word']}" for f in F))
P(); P("DR4RVV1's forecast for quiet pairs, central case: as published, then with the cut (same seeds)"); J["rvv1"] = {}
G = lambda s, f, x="QUIET": sm([k["cases"]["central"]["fit_" + x][f]["g"] for k in s])
for h in ("P0", "PLO", "PDR4", "PC", "PHI", "TBc", "TBa", "TRc", "TRa"):
    O, N = rd(os.path.join(W.RVV1, "work", "sky", f"{h}_*.json")), rd(os.path.join(W.BIG, "rvv1", "sky", f"{h}_*.json")); J["rvv1"][h] = dict(n=[len(O), len(N)], quiet_pairs=float(np.mean([k["cases"]["central"]["counts"]["QUIET"] for k in N])), **{f: dict(published=G(O, f), cut=G(N, f)) for f in F})
    P(f"{h:5s} n {len(O)} / {len(N)}  quiet pairs {J['rvv1'][h]['quiet_pairs']:.0f}  " + "  ".join(f"{f}: {J['rvv1'][h][f]['published']['mean']:.4f} -> {J['rvv1'][h][f]['cut']['mean']:.4f} (sd {J['rvv1'][h][f]['cut']['sd']:.3f})" for f in F))
for f, t in (("canonical", "TRc"), ("alt", "TRa")):
    for h in ("PDR4", "PC", "PLO", "PHI"):
        S = [(J["rvv1"][t][f][w]["mean"] - J["rvv1"][h][f][w]["mean"]) / J["rvv1"][h][f][w]["sd"] for w in ("published", "cut")]; J["rvv1"][f"S_{f}_{h}"] = S; P(f"  distance between the registered-size boost and {h}, {f}: {S[0]:.2f} -> {S[1]:.2f}")
P(); P("DR4TD1's second path"); J["td1"] = {}
for c in (0, 1): J["td1"][c] = json.load(open(os.path.join(W.BIG, f"td1_{c}", "td1_second.json")))
m = json.load(open(os.path.join(W.TD1, "td1_second.json"))); J["td1"]["published"] = m["DUV_nweighted"]
P(f"as published {m['DUV_nweighted']:+.4f}; again without the cut {J['td1'][0]['DUV_nweighted']:+.4f}; with the cut {J['td1'][1]['DUV_nweighted']:+.4f} +- {J['td1'][1]['DUV_sem']:.4f}; main path +0.0319; allowed distance {0.010 + .25 * .0319:.4f}")
P(); P("The registered last cut with other random seeds (7,416 registered pairs' own candidates, frozen fit)")
a = {x[0]: x for q in glob.glob(os.path.join(W.BIG, "draw_[1-9]*.json")) for x in json.load(open(q))}; a = list(a.values()); b = {x[0]: x for x in json.load(open(os.path.join(W.BIG, "draw_0.json")))}; b.update({x[0]: x for x in json.load(open(os.path.join(W.BIG, "draw_registered.json")))}); J["draw"] = {"seeds": len(a), "cli": {k: b[k][1:] for k in b}, "regfit": json.load(open(os.path.join(HERE if "HERE" in globals() else os.path.dirname(os.path.abspath(__file__)), "wcn1_regfit.json")))}
for f in F:
    g, c, v, q = (np.array([x[i][f][0] for x in a]) for i in (2, 3, 4, 5)); J["draw"][f] = dict(**sm(g), max=float(g.max()), reach=int(np.sum(g >= REG[f][0] - 1e-9)), corrected=sm(c), motions=sm(v), both=sm(q)); P(f"{f}: registered {REG[f][0]}; {len(g)} other seeds: mean {g.mean():.4f}, sd {g.std(ddof=1):.4f}, largest {g.max():.4f}, at or above the registered value {J['draw'][f]['reach']} of {len(g)}; the same lists with Gaia's parallax correction: mean {c.mean():.4f}, sd {c.std(ddof=1):.4f}; with the motions subtracted as vectors: {v.mean():.4f}, sd {v.std(ddof=1):.4f}; with both: {q.mean():.4f}, sd {q.std(ddof=1):.4f}")
P("single lists through the frozen command line (one list from many trials is not steadier: it still turns on a few pairs at the line)")
for k in b: P(f"{k:18s} {b[k][1]} pairs  canonical {b[k][2]['canonical'][0]:.4f} +- {b[k][2]['canonical'][1]:.4f}  alt {b[k][2]['alt'][0]:.4f} +- {b[k][2]['alt'][1]:.4f}")
J["toy"] = json.load(open(os.path.join(HERE, "wcn1_toy.json"))); J["veto"] = V
json.dump(J, open(os.path.join(HERE, "wcn1_numbers.json"), "w"), indent=1); open(os.path.join(HERE, "wcn1_read.out"), "w").write("\n".join(out) + "\n")
