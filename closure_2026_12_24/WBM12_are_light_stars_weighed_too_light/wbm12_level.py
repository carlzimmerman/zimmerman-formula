#!/usr/bin/env python3
"""WBM12, row of part B and what was looked at afterwards (no vote).
level: middle ln speed of the strong pairs over made-up pairs without hidden stars, before and after the measured masses, beside what hidden stars should add (WBM11 part B).
slope: what hidden stars alone do to the trend with mass (WBM11's skies `main` and `nohidden`, old wide lists).
very red: the redness slope of the pairs in steps of redness.
kinds of orbit: do eclipsing and astrometric systems agree on the mass (light of the whole system, BMS1's second way)?
python3 -B wbm12_level.py"""
import json
from wbm12_corr import *
tr = track(); S = np.load(os.path.join(EXT, "wbm11/stars.npz")); P = {l: pairs(tr, l, S) for l in LISTS}; Y = {l: np.log(P[l]["v"] / P[l]["vc"]) for l in LISTS}; pre = json.load(open(os.path.join(W11, "wbm11_B.json")))["lists"]
print("LEVEL  list  real before | after measured masses | predicted from hidden stars"); a, b = [], []
for l in LISTS:
    q = pre[l]; k = P[l]["strong"]; c = pair_lnr(P[l]); s0, s1 = np.nanmedian(Y[l][k]), np.nanmedian((Y[l] - c / 2)[k]); r1 = q["real"] + s1 - s0; a.append(q["real"] - q["central"]); b.append(r1 - q["central"]); print("   %-15s %+.3f | %+.3f | %+.3f   mean factor on the mass %.3f" % (L11.NAME[l], q["real"], r1, q["central"], np.exp(np.mean(c[k]))))
print("   real minus predicted: before mean %+.3f, size without sign %.3f; after mean %+.3f, size %.3f" % (np.mean(a), np.mean(np.abs(a)), np.mean(b), np.mean(np.abs(b))))
L = lambda x: np.log(x) - np.log(x).mean(); print("SLOPE on mass that hidden stars alone make (skies with minus without):")
for z in "UR":
    p = P[z]; K = np.flatnonzero(p["strong"]); er = p["ratio"] / (p["d"] * np.sqrt(p["sep"] / p["M"])); X = np.stack([np.ones(len(K)), L(er[K]), L(p["d"][K]), L(p["sep"][K]), L(p["M"][K])], 1); o = []
    for case in ("main", "nohidden"): V = np.load(os.path.join(EXT, "wbm11/dress_%s_%s_N.npy" % (case, z)))[:32].astype(float); o.append(np.array([med(X, np.log(v[K]), n=30)[4] for v in V]))
    e = o[0] - o[1]; print("   %-15s %+.3f +- %.3f" % (L11.NAME[z], e.mean(), e.std(ddof=1) / len(e) ** .5))
print("VERY RED: middle ln speed over the level of its list, by mean excess of the pair (both stars MG 4.5 to 8.5; then all)")
for nm, lo, hi in (("MG 4.5-8.5", 4.5, 8.5), ("all", 0, 20)):
    E = np.concatenate([P[l]["ex"][P[l]["strong"]] for l in LISTS]); y = np.concatenate([(Y[l] - np.nanmedian(Y[l][P[l]["strong"]]))[P[l]["strong"]] for l in LISTS]); mg = [np.concatenate([P[l]["MG" + n][P[l]["strong"]] for l in LISTS]) for n in "12"]; k = (np.minimum(*mg) >= lo) & (np.maximum(*mg) <= hi) & np.isfinite(E); ed = (-.3, -.1, -.05, -.02, .02, .05, .1, .2, .31); print("   %-11s" % nm, " | ".join("%+.2f: %+.3f +- %.3f (%d)" % (np.median(E[j]), np.median(y[j]), 1.25 * np.std(np.clip(y[j], -1.5, 1.5)) / j.sum() ** .5, j.sum()) for u, w in zip(ed, ed[1:]) for j in [k & (E >= u) & (E < w)]))
t = B1.Table.read(os.path.join(BMS, "data/bms1_dr4_masses.fits")) if hasattr(B1, "Table") else Table.read(os.path.join(BMS, "data/bms1_dr4_masses.fits")); kind = {int(i): str(c) for i, c in zip(t["source_id"], t["combination_method"])}; d, _, _ = B1.select(t); MG, lr, sg, ix = B1.system_light(d); kd = np.array([kind[int(d["sid"][i])] for i in ix]); ok = (sg < .3) & (sg > 0); print("KINDS OF ORBIT, ln(measured / formula) from the light of the whole system")
for lo, hi in ((1, 3), (3, 4.5), (4.5, 7), (7, 9.5)): print("   MG %.1f-%.1f " % (lo, hi), " | ".join("%s %+.3f +- %.3f (%d)" % (n, np.median(lr[j]), 1.25 * np.std(lr[j]) / max(j.sum(), 1) ** .5, j.sum()) for n, m in (("eclipsing", np.char.startswith(kd, "ECL")), ("astrometric", ~np.char.startswith(kd, "ECL"))) for j in [ok & m & (MG >= lo) & (MG < hi)] if j.sum() > 3))
