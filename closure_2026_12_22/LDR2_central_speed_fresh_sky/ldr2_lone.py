#!/usr/bin/env python3
"""LDR2 post hoc, no word: is the fast class's need carried by hosts that are not alone? LDR1's DESI sample (deeper, and with unmeasured neighbours checked), log star mass 10.9 to 11.8, cleaned step by step. python3 -W ignore -B ldr2_lone.py <foot> <rule> | join -> tmp/lone_*.json, ldr2_lone.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
from ldr2_core import *; RU = {"mag": "none 1 mag fainter or brighter (LDR1's rule)", "mass0.5": "none within 0.5 dex of star mass (LDR2's rule)", "both0.5": "both rules", "both0.7": "both, 0.7 dex", "both1.0": "both, 1.0 dex", "dirty": "lone by magnitude, but a neighbour within 0.5 dex"}
if __name__ == "__main__":
    if sys.argv[1] == "join":
        O = []; P = lambda s: (print(s), O.append(s)); P(__doc__.split("python3")[0])
        for f in FT:
            P(f"[{f}] q slow / middle / fast (error of ln q), hosts, pairs, companions' km/s")
            for k, t in RU.items(): x = json.load(open(os.path.join(T2, f"lone_{f}_{k}.json"))); P(f"   {t:52s} " + " | ".join(f"{x[n]['q']:.2f} ({x[n]['e']:.2f}) {x[n]['hosts']} {x[n]['pairs']} {x[n]['kms']:.0f}" for n in CL) + f" | at equal star mass, fast over slow {np.exp(x['C'][0]):.2f}, {x['C'][0] / x['C'][1]:.1f} sigma")
        open(os.path.join(H2, "ldr2_lone.out"), "w").write("\n".join(O) + "\n"); sys.exit()
    f, k = sys.argv[1:3]; c, p, h = data(); by = "mass" if k == "mass0.5" else "mag"; S = pick(c, p, h, by=by); near = lambda x: np.bincount(p["i"][(np.abs(p["dv"]) < 1500) & (-p["dl"] < x)], minlength=len(p["h"])) > 0
    if k.startswith("both"): S["ok"] = S["ok"] & ~near(float(k[4:]))
    if k == "dirty": S["ok"] = S["ok"] & near(.5)
    S["ok"] = S["ok"] & S["red"] & (S["lm"] >= 10.6); u = S["ok"][S["i"]]; [S.__setitem__(n, S[n][u]) for n in ("i", "R", "dv", "dl")]; S["has"] = np.zeros(len(S["ok"]), bool); S["has"][S["i"]] = True; S["sg"] = 10 ** np.nan_to_num(S["S"], nan=0.)
    o = abc(S, f, nb=80); json.dump(dict(C=[float(o["C"][0]), float(o["C"][1:].std())], **{n: dict(q=float(np.exp(o[n]["q"][0])), e=float(o[n]["q"][1:].std()), hosts=o[n]["hosts"], pairs=o[n]["pairs"], kms=o[n]["kms"]) for n in CL}), open(os.path.join(T2, f"lone_{f}_{k}.json"), "w"))
