#!/usr/bin/env python3
"""LDR3 addendum A1: the new companions D, joined with B and C. python3 -W ignore -B ldr3_real2.py fit <D> <row, _ for blanks> | join [names of the fresh samples, BCD or BCDE] -> tmp/line_real_D*.json, ldr3_a1_<names>.out/.json. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing"""
import sys, os, json
OWN = {"redshift errors 10": 10., "redshift errors 35": 35., "hosts of A": 0, "hosts of B": 1}
if __name__ == "__main__" and sys.argv[1] == "fit":
    import ldr3_line; from ldr3_line import *; nm, row = sys.argv[2], sys.argv[3].replace("_", " "); S = real(nm, True); tag = "_" + row.replace(" ", "_") if row in OWN else setrow(row); ln = ldr3_line
    if row.startswith("redshift"): ln.ZERR[nm] = OWN[row]
    if row.startswith("hosts"): S["ok"] = S["ok"] & (S["nospeed"].astype(int) == OWN[row]); k = S["ok"][S["i"]]; [S.__setitem__(x, S[x][k]) for x in ("i", "R", "dv", "dl")]; S = ready(S)
    o = {}
    for f in FT: LH = heldln(S, f, g=ln.GAS, nb=0)[0]; o[f] = line3(S, LH, f, nm, nb=60).tolist()
    k, _ = cells(S, USE[nm]); o["pairs"] = int(k.sum()); o["hosts"] = int(len(np.unique(S["i"][k])))
    if row == "main":
        for f in FT: q, inf = qs(S, heldln(S, f, nb=60), f, USE[nm]); o["bins " + f] = [[float(np.exp(x[0])), float(x[1:].std())] for x in q]; o["info"] = inf
    json.dump(o, open(os.path.join(T3, f"line_real_{nm}{tag}.json"), "w")); q = np.array(o["canonical"]); print(nm, row, o["hosts"], o["pairs"], f"[canonical] level {np.exp(q[0, 0]):.2f} +- {q[1:, 0].std():.2f} slope {q[0, 1]:+.2f} +- {q[1:, 1].std():.2f}", flush=True)
elif __name__ == "__main__":
    import numpy as np; from ldr3_judge import *; NM = tuple(sys.argv[2]) if len(sys.argv) > 2 else tuple("BCD"); NEW = [n for n in NM if n not in "BC"]; O = []; P = lambda s="": (print(s), O.append(s)); K = json.load(open(os.path.join(T3, "ka.json"))); K["E"] = (np.array(K["D"]) / 4.3).tolist(); out = {}; R = lambda n, t: json.load(open(os.path.join(T3, f"line_real_{n}{t}.json")))
    import ldr3_judge as J; _s = J.simline; J.simline = lambda n, f, no="0", **k: _s("D" if n == "E" else n, f, no, **k)
    T = lambda r: "_" + r.replace(" ", "_"); full = lambda t: {n: t for n in NM}; ROWS = [("main", full(""), {})] + [(r, full(T(r)), dict(tag=T(r))) for r in ("each pair once", "30 to 200 kpc", "75 to 300 kpc", "no hot gas", "gas rising 0.3 to 1.5", "from 10.6 up")] + [(r, {n: T(r) if n in NEW else "" for n in NM}, {}) for r in ("redshift errors 10", "redshift errors 35")] + [("new ones: hosts of A only", {n: "_hosts_of_A" if n in NEW else "" for n in NM}, {}), ("new ones: hosts of B only", {n: "_hosts_of_B" if n in NEW else "" for n in NM}, {}), ("halos at 0 dex only", full(""), dict(no=("0",))), ("halos at 0.1 dex only", full(""), dict(no=("0.1",)))] + [(f"{n} alone", {n: ""}, dict(say=1)) for n in NM] + [("A with all, A seen before", dict(full(""), A=""), dict(say=1)), ("all, halos with 0.2 dex (B, C)", {n: "" for n in "BC"}, dict(no=("0.2",), say=1))]
    def get(names, f):
        y, C, inf = {}, {}, []
        for n in NM: q = np.array(R(n, "")[f]); inf.append(np.array(K[n])[1, 1] / q[1:, 1].var())
        for n, t in names.items(): q = np.array(R(n, t)[f]); B = np.cov(q[1:].T); y[n] = q[0]; C[n] = np.array(K[n]) * max(1., B[1, 1] / np.array(K[n])[1, 1]) if n in K and not t else B * max(1., np.mean(inf))
        return y, C
    P(__doc__.split("python3")[0]); base = {}
    for f in FT:
        P(f"[{f}]")
        for n in NM + ("A",):
            r = R(n, ""); y, C = get({n: ""}, f); P(f"  sample {n}: hosts {r['hosts']:,}, pairs {r['pairs']:,}: need over held at log star mass 11 {np.exp(y[n][0]):.2f} (+- {C[n][0, 0] ** .5:.2f} in ln), slope {y[n][1]:+.2f} +- {C[n][1, 1] ** .5:.2f}; simulated halos " + ", ".join(f"{np.exp(J.simline(n, f, x)[0][0]):.2f} and {J.simline(n, f, x)[0][1]:+.2f} ({x} dex)" for x in ("0", "0.1")))
            P("      by star mass, q (error of ln q), pairs: " + "  ".join(f"{q:.2f} ({e:.2f}) {i[1]}" for (q, e), i in zip(r["bins " + f], r["info"])))
        for lab, names, kw in ROWS:
            y, C = get(names, f); j = judge(y, C, f, **{k: v for k, v in kw.items() if k != "say"}); base.setdefault(f, j["word"]); out[f"{f}|{lab}"] = j; P(f"  {lab:34s} {j['word']:22s} D {j['D']:+6.1f}  law {j['law']:5.1f} (p {j['pl']:.3f}) at {j['level']:.2f}, halos {j['halo']:5.1f} (p {j['ph']:.4f}); slope {j['b']:+.2f} +- {j['eb']:.2f}")
        fr = [l for l, n, k in ROWS if not k.get("say") and out[f"{f}|{l}"]["word"] != base[f]]; P(f"  WORD [{f}]: {base[f]}" + (f"  [FRAGILE: {', '.join(fr)}]" if fr else "  [no row changes it]"))
    open(os.path.join(H3, f"ldr3_a1_{''.join(NM)}.out"), "w").write("\n".join(O) + "\n"); json.dump(out, open(os.path.join(H3, f"ldr3_a1_{''.join(NM)}.json"), "w"))
