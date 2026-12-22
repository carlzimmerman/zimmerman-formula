#!/usr/bin/env python3
"""LDR1 twins: can the words tell a world where the law holds on the held baryons from one of ordinary halos? No real companion speed; companions' stars assumed 0.2. python3 -W ignore -B ldr1_twins.py -> tmp/twins.json"""
from ldr1_core import *; from collections import Counter; TMP = os.path.join(HL, "tmp")
K2 = json.load(open(os.path.join(TMP, "ka2.json"))); SG = np.array([max(k["scatter"], k["quoted"]) for k in K2]); RV = json.load(open(os.path.join(TMP, "rival.json"))); WG = json.load(open(os.path.join(TMP, "weigh.json"))); LMB = np.array(WG["lm"])
if __name__ == "__main__":
    rng = np.random.default_rng(3); out = {}
    for g, f in enumerate(FT):
        W = np.array(WG[f"{f}|main"]); NH = np.array([r["N"][g] for r in RV]); H0 = W[0] + .2 + .9; wt = 1 / (SG ** 2 + (.42 / H0) ** 2); a, b, _ = line(np.log(np.array([NH, NH])), np.log(np.array([H0, H0])), LMB, wt); out[f + "|b_halo"] = float(b[0]); sb = []
        for tr in ("LAW", "HALO"):
            c1, c2, c3 = Counter(), Counter(), Counter()
            for t in range(300):
                e = .3 * rng.standard_normal() + .3 * rng.standard_normal(6); w = W[rng.integers(1, len(W))]; N0 = (w + .2 + .9 + e) * np.exp(.10 * rng.standard_normal()) if tr == "LAW" else NH * np.exp(.10 * rng.standard_normal() + .15 * rng.standard_normal(6)); o = np.log(np.maximum(N0, .3)) + SG * rng.standard_normal(6); d = o + SG * rng.standard_normal((201, 6)); d[0] = o; G_ = gas(seed=1000 + t); H = np.log(np.maximum(W + .2 + G_, .3)); a, b, _ = line(d, H, LMB); w2, sa, s = word2(a, b, out[f + "|b_halo"]); c3[word3(d, H, NH)[0]] += 1; sb.append(s); c2[w2] += 1; c1[word1(np.exp(d), W, .2)[0]] += 1
            out[f"{f}|{tr}"] = [dict(c2), dict(c1), dict(c3)]; print(f"[{f}] truth {tr}: word 2 " + ", ".join(f"{k} {v / 3:.0f} %" for k, v in c2.most_common()) + " | word 1 " + ", ".join(f"{k} {v / 3:.0f} %" for k, v in c1.most_common()) + " | word 3 " + ", ".join(f"{k} {v / 3:.0f} %" for k, v in c3.most_common()), flush=True)
        print(f"[{f}] slope of ordinary halos {out[f + '|b_halo']:.2f}, slope of the law 1, error of the slope {np.mean(sb):.3f}: {'SEPARATES' if abs(out[f + '|b_halo'] - 1) > 3 * np.mean(sb) else 'DOES NOT SEPARATE'}"); print(f"   held, companions taken as 0.2: {np.round(H0, 2).tolist()}; ordinary halos need {np.round(NH, 2).tolist()}")
    json.dump(out, open(os.path.join(TMP, "twins.json"), "w"))
