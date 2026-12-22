#!/usr/bin/env python3
"""NWT31: one refinement at half steps round the best cell of each arm and ruler (six rows). nwt31_refine.py FOOT VARIANT -> cache/ref_FOOT_VARIANT.json (cell, 12 numbers)"""
from nwt31_rank import *
from nwt31_scan import rows, RUL, COR, SG
if __name__ == "__main__":
    f, v = sys.argv[1:3]; A = load(f, v); best = {}
    for a, ru in sorted({(c[0], c[1]) for c in A}): best[(a, ru)] = next(ranked([c for c in A if c[0] == a and c[1] == ru], v, f))
    o = []; have = {tuple(c[:5]) for c in A}
    for (a, ru), (c, m, F) in best.items():
        vs = (COR if a == "N" else RUL).get(ru, (0,)) if a != "M" else (0,); i = vs.index(c[2]) if c[2] in vs else 0; V = {c[2]} | ({math.sqrt(vs[j] * vs[j + 1]) for j in (i - 1, i) if 0 <= j < len(vs) - 1} if len(vs) > 1 else set())
        j = SG.index(c[3]); s_ = {c[3]} | {round((SG[q] + SG[q + 1]) / 2, 4) for q in (j - 1, j) if 0 <= q < len(SG) - 1}; cs = {0.67: (.67, .735), 0.8: (.735, .8, .9), 1.0: (.9, 1.)}[c[4]]
        for val in V:
            for s in s_:
                for cf in cs:
                    k = (a, ru, float(val), s, cf)
                    if k in have: continue
                    S = dict(arm=a, ruler=ru, val=float(val), s=s, cf=cf, **VAR[v]); o.append([*k, *rows(S, f)])
    json.dump(o, open(os.path.join(CACHE, f"ref_{f}_{v}.json"), "w"), default=float); save(); print(f, v, len(best), "arm-rulers,", len(o), "refined cells")
