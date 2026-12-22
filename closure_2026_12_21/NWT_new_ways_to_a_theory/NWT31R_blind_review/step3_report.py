#!/usr/bin/env python3
"""NWT31R step 3, table from cache/step3_*.json: for every edge and surroundings the settings (s, concentration) that pass discs (G10a <= 0.0660), X-COP (0.05) and groups, and among them the best Li et al. and KRR.
Words with the lane's own frozen lines, one data set at a time: Li et al. "needed" if no no-law setting that passes discs, X-COP and groups reaches 30.58 while a law setting does; "not needed" if one does; KRR
"needed" if the best no-law setting is worse by 9 or more, "not needed" if it is not; neither arm passes 73.68 anywhere. -> step3.out. Information only; footings never pooled."""
import json, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(s): print(s); OUT.append(s)
LAB = {"cut|none": "cut at R200, nothing round it (lane)", "long|none": "NFW on to 4 R200 (lane's side)", "soft|none": "soft edge, nothing round it", "soft|dk": "soft edge + mean outer profile, all halos", "soft|mock": "soft edge + mock surroundings, isolated, on top", "soft|mock3": "soft edge + the same as round mass, inside the rule",
       "soft|all": "soft edge + mock surroundings, NOT isolated", "soft|nb": "soft edge + counted neighbours, own lumps", "cut|nb": "cut + counted neighbours, own lumps"}
def best(T):
    T = np.array(T, float); ok = (T[:, 2] <= .066) & (abs(T[:, 5]) <= .05) & (abs(T[:, 6]) <= .107); A = T[ok]; o = {}
    if not len(A): return None
    j = A[:, 3].argmin(); o["krr"] = (A[j, 3], A[j, 0], A[j, 1]); li = A[:, 4]
    if np.isfinite(li).any(): i = np.nanargmin(li); o["li"] = (A[i, 4], A[i, 0], A[i, 1]); q = A[li <= 30.58]; o["both"] = q[:, 3].min() if len(q) else None; o["n"] = (len(q), len(A))
    return o
for sc in ("", "s"):
    P(f"\n{'Scatter of the lump mass at fixed baryons as in the mock (0.16 to 0.37 dex)' if sc else 'No scatter'}; best among settings that pass discs, X-COP and groups; 24 settings per line")
    R = {p: json.load(open(os.path.join(HERE, "cache", f"step3_{p}{sc}.json"))) for p in (0, 1, 2)}
    for k in R[2]:
        n = best(R[2][k]); t = f"{LAB[k]:52s} no law: " + ("Li %5.1f " % n["li"][0] + f"({n['n'][0]} of {n['n'][1]} pass) " if "li" in n else "") + "KRR %4.0f at s %.1f c %.2f" % n["krr"]
        for p, f in ((0, "canonical"), (1, "alt")):
            l = best(R[p][k]); t += f" | {f}: " + ("Li %5.1f " % l["li"][0] + f"({l['n'][0]} of {l['n'][1]}) " if "li" in l else "") + "KRR %4.0f at s %.1f c %.2f" % l["krr"]
            if "li" in l: t += "; Li " + ("not needed" if n["li"][0] <= 30.58 else "NEEDED" if l["li"][0] <= 30.58 else "neither passes")
            d = n["krr"][0] - l["krr"][0]; t += f"; KRR {'NEEDED' if d >= 9 else 'not needed'} ({d:+.0f})"
        P(t)
P("\nWord two by the frozen lines, all rows together (G10a, Li et al., X-COP, groups; G13a passes for every no-law setting tried): law arm = its best KRR among settings passing those rows. KRR and disc rms of the two arms")
for sc in ("", "s"):
    R = {p: json.load(open(os.path.join(HERE, "cache", f"step3_{p}{sc}.json"))) for p in (0, 1, 2)}
    for k in R[2]:
        if k.endswith("nb"): continue
        t = f"{'scatter ' if sc else 'no scat.'} {LAB[k]:52s}"
        for p, f in ((0, "canonical"), (1, "alt")):
            def g(T, li=True): T = np.array(T, float); return T[(T[:, 2] <= .066) & (abs(T[:, 5]) <= .05) & (abs(T[:, 6]) <= .107) & ((T[:, 4] <= 30.58) | (not li))]
            A, B = g(R[p][k]), g(R[2][k])
            if not len(A): t += f" | {f}: the law arm itself passes no setting" + (f", no law passes {len(B)} of 9" if len(B) else ""); continue
            a = A[A[:, 3].argmin()]; C = g(R[2][k], False); b = (B if len(B) else C); b = b[b[:, 3].argmin()]
            w = "LAW NOT NEEDED" if len(B) and ((B[:, 3] < a[3] + 9) & (B[:, 2] < 1.1 * a[2])).any() else "LAW NEEDED" if not len(B) and (b[3] >= a[3] + 9 or b[2] >= 1.1 * a[2]) else "UNDECIDED"
            t += f" | {f}: {w} (law {a[3]:.0f}, {a[2]:.4f}; no law {b[3]:.0f}, {b[2]:.4f})"
        P(t)
open(os.path.join(HERE, "step3.out"), "w").write("\n".join(OUT) + "\n")
