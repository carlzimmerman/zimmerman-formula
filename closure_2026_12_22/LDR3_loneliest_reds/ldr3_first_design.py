#!/usr/bin/env python3
"""LDR3 before any real speed: do planted needs come back, and can the test tell the law from simulated halos on samples B and C? python3 -B ldr3_first_design.py -> ldr3_first_design.out, tmp/ka.json. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import glob, json, os, re; import numpy as np; from ldr3_judge_first import *; O = []; P = lambda s: (print(s), O.append(s))
if __name__ == "__main__":
    P(__doc__.split("python3")[0]); ka = {}
    for nm in "BC":
        for b in USE[nm]:
            r = np.array([x for f in sorted(glob.glob(os.path.join(T3, f"mock_{nm}_{b}_*.json"))) for x in json.load(open(f))]); m, s, q = r[:, 0].mean(), r[:, 0].std(), np.median(r[:, 1]); ka[f"{nm}{b}"] = dict(bias=float(m), scatter=float(s), quoted=float(q)); P(f"planted 0.8 held, sample {nm}, log star mass {EB[b]:.1f}-{EB[b + 1]:.1f}: {len(r)} tries, back {np.exp(m):.3f} +- {s / len(r) ** .5:.3f} of it, scatter {s:.3f}, quoted {q:.3f}")
    json.dump(ka, open(os.path.join(T3, "ka.json"), "w")); rng = np.random.default_rng(4)
    for f in FT:
        P(f"[{f}] share of 2,000 invented skies that get each word, samples B and C together")
        for no in ("0", "0.1", "0.2"):
            H = halos(f, no); er = {n: np.array([max(ka[f"{n}{b}"]["scatter"], ka[f"{n}{b}"]["quoted"]) for b in USE[n]]) for n in "BC"}
            if no == "0": P("   halos q " + " | ".join(f"{n} " + " ".join(f"{np.exp(x):.2f}" for x in H[n][0]) for n in "BC") + "; errors of ln q " + " | ".join(f"{n} " + " ".join(f"{x:.2f}" for x in er[n]) for n in "BC"))
            for tr in (("law at 0.76",) if no == "0" else ()) + (f"halos, {no} dex more noise",):
                w, D = {}, []
                for _ in range(2000):
                    lev = rng.normal(0, .15) if tr[0] == "h" else np.log(.76); y = {n: (H[n][0] + rng.normal(0, 1, len(er[n])) * H[n][1] + lev if tr[0] == "h" else np.full(len(er[n]), lev)) + rng.normal(0, 1, len(er[n])) * er[n] + rng.normal(0, SYS, NE)[list(USE[n])] for n in "BC"}
                    r = judge(y, er, f); w[r["word"]] = w.get(r["word"], 0) + 1; D.append(r["D"])
                P(f"   truth {tr:28s} D {np.median(D):+5.1f} [{np.percentile(D, 16):+.1f}, {np.percentile(D, 84):+.1f}]  " + ", ".join(f"{k} {v / 20:.0f} %" for k, v in sorted(w.items(), key=lambda x: -x[1])))
    open(os.path.join(H3, "ldr3_first_design.out"), "w").write("\n".join(O) + "\n")
