#!/usr/bin/env python3
"""LDR2 post hoc, no word: need over held by star mass alone for ever lonelier red galaxies, real (LDR1's DESI sample) and simulated under the same cuts, both on the real mean held baryons. python3 -W ignore -B ldr2_lonesize.py <dex> <real|sim> | join -> tmp/ls_*.json, ldr2_lonesize.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
from ldr2_simlone import *; MM = [(10.6, 10.9), (10.9, 11.1), (11.1, 11.3), (11.3, 11.8)]
def simset(i): D = [dict(np.load(os.path.join(T2, f"sl_{x}_{float(i)}.npz"))) for x in range(3)]; off = np.cumsum([0] + [len(d["L"]) for d in D]); S = dict(lm=np.concatenate([d["L"] for d in D]), ok=np.concatenate([d["ok"] & ~d["veto"] for d in D]), i=np.concatenate([d["i"] + o for d, o in zip(D, off)]), **{k: np.concatenate([d[k] for d in D]).astype(float) for k in ("R", "dv", "dl")}); k = S["ok"][S["i"]]; [S.__setitem__(n, S[n][k]) for n in ("i", "R", "dv", "dl")]; S["has"] = np.zeros(len(S["lm"]), bool); S["has"][S["i"]] = True; S["red"] = np.ones(len(S["lm"]), bool); return S
if __name__ == "__main__":
    if sys.argv[1] == "join":
        O = []; P = lambda x: (print(x), O.append(x)); P(__doc__.split("python3")[0]); P("log star mass 10.6-10.9, 10.9-11.1, 11.1-11.3, 11.3-11.8; q (error of ln q)")
        for i in IS:
            r, s = [json.load(open(os.path.join(T2, f"ls_{i}_{w}.json"))) for w in ("real", "sim")]
            for f in FT:
                y, e, z, ez = [np.array([x[k] for x in o[f]]) for o in (r, s) for k in ("l", "e")]; w = 1 / e ** 2; m = (w * y).sum() / w.sum(); c1 = (w * (y - m) ** 2).sum(); d = y - z; wd = 1 / (e ** 2 + ez ** 2); md = (wd * d).sum() / wd.sum(); c2 = (wd * (d - md) ** 2).sum(); P(f" [{f}] within {i} dex: real " + " ".join(f"{np.exp(a):.2f} ({b:.2f})" for a, b in zip(y, e)) + "  simulated " + " ".join(f"{np.exp(a):.2f} ({b:.2f})" for a, b in zip(z, ez)) + f" | one level fits real at {np.exp(m):.2f}, chi-square {c1:.1f} for 3; simulated shape with free level {np.exp(md):.2f}, {c2:.1f} for 3 | real pairs " + " ".join(str(x["pairs"]) for x in r[f]))
        open(os.path.join(H2, "ldr2_lonesize.out"), "w").write("\n".join(O) + "\n"); sys.exit()
    i, w = sys.argv[1:3]; R = realset(float(i))
    if w == "real": c, p, h = data(); A = pick(c, p, h); u = R["ok"][A["i"]]; [R.__setitem__(n, A[n][u]) for n in ("R", "dv", "dl")]
    S = R if w == "real" else simset(i); out = {}
    for f in FT:
        LH = lnH(R, f); out[f] = []
        for p_, q_ in MM:
            x = S["has"] & (S["lm"] >= p_) & (S["lm"] < q_); L = LH if w == "real" else np.full((61, len(S["lm"])), LH[0][R["has"] & R["ok"] & (R["lm"] >= p_) & (R["lm"] < q_)].mean(), np.float32); q, r = q_of(S, x, L, f, nb=60); out[f].append(dict(l=float(q[0]), e=float(q[1:].std()), hosts=r["hosts"], pairs=r["pairs"]))
    json.dump(out, open(os.path.join(T2, f"ls_{i}_{w}.json"), "w"))
