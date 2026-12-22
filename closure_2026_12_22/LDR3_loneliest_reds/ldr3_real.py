#!/usr/bin/env python3
"""LDR3 the real loneliest red galaxies (FROZEN_CRITERIA.md). python3 -W ignore -B ldr3_real.py fit <A|B|C> <row, _ for blanks> | join -> tmp/line_real_*.json, ldr3.out, ldr3.json. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing"""
import sys, os, json
if __name__ == "__main__" and sys.argv[1] == "fit":
    from ldr3_line import *; nm, row = sys.argv[2], sys.argv[3].replace("_", " "); import ldr3_line; tag = setrow(row); assert (ISO == 1.) == ("0.7 dex" not in row); S = real(nm, True); o = {}
    for f in FT: LH = heldln(S, f, g=ldr3_line.GAS, nb=0)[0]; o[f] = line3(S, LH, f, nm, nb=60).tolist()
    k, _ = cells(S, USE[nm]); o["pairs"] = int(k.sum()); o["hosts"] = int(len(np.unique(S["i"][k])))
    if row == "main":
        for f in FT: q, inf = qs(S, heldln(S, f, nb=60), f, USE[nm]); o["bins " + f] = [[float(np.exp(x[0])), float(x[1:].std())] for x in q]; o["info"] = inf
    json.dump(o, open(os.path.join(T3, f"line_real_{nm}{tag}.json"), "w")); print(nm, row, "done", flush=True)
elif __name__ == "__main__":
    import numpy as np; from ldr3_judge import *; from ldr3_rows import ROWS; O = []; P = lambda s="": (print(s), O.append(s)); K = json.load(open(os.path.join(T3, "ka.json"))); out = {}; R = lambda n, t: json.load(open(os.path.join(T3, f"line_real_{n}{t}.json")))
    def get(names, f, t):
        y, C = {}, {}; inf = []
        for n in "BC": q = np.array(R(n, "")[f]); inf.append(np.array(K[n])[1, 1] / q[1:, 1].var())
        for n in names: q = np.array(R(n, t)[f]); B = np.cov(q[1:].T); y[n] = q[0]; C[n] = np.array(K[n]) * max(1., B[1, 1] / np.array(K[n])[1, 1]) if n in K and not t else B * max(1., np.mean(inf))
        return y, C
    P(__doc__.split("python3")[0]); base = {}
    for f in FT:
        P(f"[{f}]"); 
        for n in "BCA":
            r = R(n, ""); y, C = get([n], f, ""); P(f"  sample {n}: hosts {r['hosts']:,}, pairs {r['pairs']:,}: need over held at log star mass 11 {np.exp(y[n][0]):.2f} (+- {C[n][0, 0] ** .5:.2f} in ln), slope {y[n][1]:+.2f} +- {C[n][1, 1] ** .5:.2f}; redrawn hosts alone {np.std(np.array(r[f])[1:, 1]):.2f}. Simulated halos " + ", ".join(f"{np.exp(simline(n, f, x)[0][0]):.2f} and {simline(n, f, x)[0][1]:+.2f} ({x} dex)" for x in ("0", "0.1", "0.2"))); P("      by star mass, q (error of ln q), pairs: " + "  ".join(f"{q:.2f} ({e:.2f}) {i[1]}" for (q, e), i in zip(r["bins " + f], r["info"])))
        for lab, names, t, kw in ROWS:
            y, C = get(names, f, t); j = judge(y, C, f, tag=t, **{k: v for k, v in kw.items() if k != "say"}); base.setdefault(f, j["word"]); out[f"{f}|{lab}"] = j; P(f"  {lab:46s} {j['word']:22s} D {j['D']:+6.1f}  law {j['law']:5.1f} (p {j['pl']:.3f}) at {j['level']:.2f}, halos {j['halo']:5.1f} (p {j['ph']:.3f}); slope {j['b']:+.2f} +- {j['eb']:.2f}")
        fr = [l for l, n, t, k in ROWS if not k.get("say") and out[f"{f}|{l}"]["word"] != base[f]]; P(f"  WORD [{f}]: {base[f]}" + (f"  [FRAGILE: {', '.join(fr)}]" if fr else "  [no row changes it]"))
    open(os.path.join(H3, "ldr3.out"), "w").write("\n".join(O) + "\n"); json.dump(out, open(os.path.join(H3, "ldr3.json"), "w"))
