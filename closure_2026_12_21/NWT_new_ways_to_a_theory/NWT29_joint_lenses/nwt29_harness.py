#!/usr/bin/env python3
"""NWT29: the found profiles, read back from PROFILES.tsv, put through the G11a harness and both graders themselves (no matrix, no solver).
    nice -n 10 python3 -B nwt29_harness.py  -> nwt29_harness.out / .json ; exit 0 iff all agree with nwt29.json to 0.01 in chi2
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.dont_write_bytecode = True; sys.path.insert(0, os.path.join(HERE, "..", "NWT14_inverse_profile"))
from nwt14_response import *
HERE = os.path.dirname(os.path.abspath(__file__)); J = json.load(open(os.path.join(HERE, "nwt29.json"))); T = {}; OUT = []; RES = {}; ok = True
for l in open(os.path.join(HERE, "PROFILES.tsv")):
    if l[0] == "#" or l.startswith("footing"): continue
    f, d, s, m, x, c = l.split("\t"); T.setdefault((f, d, s), {}).setdefault(float(m), []).append((float(x), float(c)))
for (f, d, s), t in T.items():
    ms = sorted(t); lx = np.log([a for a, _ in t[ms[0]]]); C = np.array([[c for _, c in t[m]] for m in ms]); e = J[f]["joint"][str(float(d))] if s == "5.41" else None; e = [e["e1"], e["e2"]] if e else J[f]["share"][str(float(d))]["e"]
    def fun(f_, Mb, r): lg = math.log10(Mb); w = np.array([np.interp(lg, ms, np.eye(len(ms))[g]) for g in range(len(ms))]); return law(Mb, r, f_) + Mb * np.interp(np.log(r / NS["r_ta"](f_, lg, "c")), lx, w @ C, left=0.0)
    v = vec(build(f, m3(fun))); a, b = float(g_krr(v)["chi2"]), float(NS0["g_raw"](v)["chi2"]); g = abs(a - 73.68 - e[0]) < 0.01 and abs(b - 68.71 - e[1]) < 0.01; ok &= g; RES[f"{f}|{d}|{s}"] = [a, b]; l = f"{'PASS' if g else 'FAIL'}  {f:9s} {d} dex, share limit {s}: harness KRR {a:.3f}, RAW11 {b:.3f}; nwt29 {e[0] + 73.68:.3f}, {e[1] + 68.71:.3f}; both lines {'met' if a <= 73.68 and b <= 68.71 else 'not met'}"; print(l, flush=True); OUT.append(l)
json.dump(RES, open(os.path.join(HERE, "nwt29_harness.json"), "w"), indent=1); open(os.path.join(HERE, "nwt29_harness.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0 if ok else 1)
