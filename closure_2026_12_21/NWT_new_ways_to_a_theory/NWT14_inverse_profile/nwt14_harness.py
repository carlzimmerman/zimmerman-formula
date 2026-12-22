#!/usr/bin/env python3
"""NWT14: the found profiles put back through the G11a harness itself (no matrix, no solver): the smooth ones are rebuilt from the printed tables
PROFILE_A.tsv / PROFILE_B.tsv, the thin-shell ones from cache/profiles.npz. Must agree with nwt14.json to 0.05 in chi2.
    nice -n 10 python3 -B nwt14_harness.py   -> nwt14_harness.out / .json
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nwt14_response import *
J = json.load(open(os.path.join(HERE, "nwt14.json"))); RES = {}; Z = np.load(os.path.join(HERE, "cache", "response.npz")); PR = np.load(os.path.join(HERE, "cache", "profiles.npz"))
for rd in "AB":
    T = {}
    for l in open(os.path.join(HERE, f"PROFILE_{rd}.tsv")):
        if l[0] == "#" or l.startswith("footing"): continue
        ft, s, m, x, c = l.rstrip("\n").split("\t"); T.setdefault((ft, s), {}).setdefault(float(m), []).append((float(x), float(c)))
    for f in FOOTS:
        for s, row in J[f][f"rows_{rd}"].items():
            if (f, s) in T:
                t = T[(f, s)]; ms = sorted(t); lx = np.log([a for a, _ in t[ms[0]]]); C = np.array([[c for _, c in t[m]] for m in ms])
                def frac(Mb, r, ms=ms, lx=lx, C=C, f=f):
                    lg = math.log10(Mb); w = np.array([np.interp(lg, ms, np.eye(len(ms))[g]) for g in range(len(ms))]); return np.interp(np.log(r / NS["r_ta"](f, lg, "c")), lx, w @ C, left=0.0)
            else:
                cum = np.cumsum(PR[f"{f}|{rd}|{s}"].astype(float), 1)
                def frac(Mb, r, cum=cum): a = int(np.argmin(abs(Z["lga"] - math.log10(Mb)))); k = np.searchsorted(Z["RG"], r * (1 + 1e-12), side="right") - 1; return np.where(k >= 0, cum[a][np.maximum(k, 0)], 0.0)
            fun = (lambda f_, Mb, r: law(Mb * (1 + frac(Mb, r)), r, f_)) if rd == "A" else (lambda f_, Mb, r: law(Mb, r, f_) + Mb * frac(Mb, r))
            v = vec(build(f, m3(fun))); c = float(g_krr(v)["chi2"]); w = float(NS0["g_raw"](v)["chi2"]); RES[f"{f}|{rd}|{s}"] = dict(krr=c, raw=w); check(f"{f} {rd} {s}", abs(c - row["chi2"]) < 0.05, f"harness {c:.3f}, nwt14 {row['chi2']:.3f}; {'under' if c <= 73.68 else 'over'} the line; information, RAW11's own stack (line 68.71, not fitted): {w:.2f}", "|d| < 0.05")
ok = all(v["pass_"] for v in NS0["CHECKS"].values()); json.dump(RES, open(os.path.join(HERE, "nwt14_harness.json"), "w"), indent=1); open(os.path.join(HERE, "nwt14_harness.out"), "w").write("\n".join(NS0["OUT"]) + "\n"); sys.exit(0 if ok else 1)
