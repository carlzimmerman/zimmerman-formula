#!/usr/bin/env python3
"""CNL1 step 3, the rival: the same ladder in UniverseMachine. Lone hosts are WFI7's simulated ones; catalogue companions and the fainter fresh ones are chosen by brightness limits as on the sky. No real speed is read. python3 -W ignore -B cnl1_box.py <class> [thin] -> _external_data/cnl1/box_<class>.json. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing"""
from cnl1_need import *; import json
def reach(z, lm, d90): return (z < .16) & (np.interp(z, ZG, d90) < lm - 1.)      # where LDR3 could call a galaxy one of the loneliest: left out of the rung without companions
def loo(S, arm):
    """companions of the host other than the one whose speed is used"""
    N = S["N"][S["i"]]; return N - ((np.abs(S["dv"]) < W0 * .985) & (S["R"] > R0) & (S["R"] < R1)) if arm == "cat" else N
def boxset(i, seed=5, drop=.7, thin=1., q_=50, keep=False, arm="fresh"):
    """simulated hosts of class i with real redshifts, their catalogue companions counted, their fainter companions as pairs"""
    rng = np.random.default_rng(seed + i); c = cat(); l50 = depth(c, q_); H = np.load(os.path.join(XC, "hosts_all.npz")); k = (H["lm"] >= EB[i]) & (H["lm"] < EB[i + 1]) & (H["z"] < .17); z, l = H["z"][k], H["lm"][k]; F = np.load(os.path.join(STORE, "sim_2720.npz")); o = {x: [] for x in ("i", "R", "dv", "N", "lm", "M", "w", "sN", "z", "ss", "reach")}; off = 0; d90 = depth(c, 90); raw, ff = [], []
    for ax in range(3):
        p = np.load(os.path.join(XC, f"simpairs_{i}{ax}.npz")); lm = F[f"{i}{ax}_lm"]; n = len(lm); zz = np.zeros(n); b, br = ((lm - EB[i]) / .1).astype(int), ((l - EB[i]) / .1).astype(int)
        for q in np.unique(b): s = np.flatnonzero(br == min(q, br.max())); zz[b == q] = z[s[rng.integers(0, len(s), (b == q).sum())]]
        fl = np.interp(zz, ZG, l50)[p["I"]]; u = rng.random(len(p["I"])) < .8 * thin; a = u & (p["lmj"] > np.maximum(fl, 8.9)); N, B = count(p["I"][a], p["R"][a], p["V"][a], n); q = a & (np.abs(p["V"]) < W0) & (p["R"] > R0) & (p["R"] < R1); sN = np.bincount(p["I"][q], 10. ** p["lmj"][q], n) / 10 ** lm; f = (p["lmj"] <= fl) & (p["lmj"] > np.maximum(fl - drop, 8.9)) & (p["R"] < 450) & (p["R"] > 30)
        if arm == "cat": f = a & (p["R"] > 30) & (p["R"] < 450)
        for x, y in (("i", p["I"][f] + off), ("R", p["R"][f]), ("dv", p["V"][f] * .985), ("N", N), ("lm", lm), ("M", F[f"{i}{ax}_M"]), ("w", F[f"{i}{ax}_mult"] / 4.), ("sN", sN), ("z", zz), ("ss", F[f"{i}{ax}_ss"]), ("reach", reach(zz, lm, d90))): o[x].append(y)
        if keep: raw.append((off, dict(id=F[f"{i}{ax}_id"], lm=lm), {x: p[x] for x in p.files}, a)); ff.append(f)
        off += n
    r = {x: np.concatenate(y) for x, y in o.items()}
    r["Np"] = loo(r, arm)
    if keep: r["raw"], r["f"] = raw, ff
    return r
if __name__ == "__main__":
    i = int(sys.argv[1]); S = boxset(i, thin=float(sys.argv[2]) if len(sys.argv) > 2 else 1.); out = {}
    for (a, b), n in zip(CELL, CN):
        h = (S["N"] >= a) & (S["N"] <= b); k = h[S["i"]] & (S["w"][S["i"]] > 0)
        if k.sum() < 40: continue
        o = {f: need(S["i"][k], S["R"][k], S["dv"][k], S["lm"][S["i"][k]], f, nb=20, hw=S["w"], W=1500.) for f in FT}; w = S["w"] * h; out[n] = dict(pairs=int(k.sum()), kms=float(o["canonical"]["kms"][0]), ekms=float(o["canonical"]["kms"][1:].std()), share=o["canonical"]["share"], q={f: float(o[f]["q"][0]) for f in FT}, eq=float(o["canonical"]["q"][1:].std()), M=float(np.log10(np.average(S["M"], weights=w))), sN=float(np.average(S["sN"], weights=w)), frac=float(w.sum() / S["w"].sum()))
        r = out[n]; print(f"box class {i}, {n} companions: {r['pairs']} fainter pairs, width {r['kms']:.0f} +- {r['ekms']:.0f} km/s, floor {r['share']:.2f}, baryons the law would need {np.exp(r['q']['canonical']):.1f} / {np.exp(r['q']['alt']):.1f} host star masses (+- {r['eq']:.2f} in ln), counted companions' stars {r['sN']:.2f}, mean halo {r['M']:.2f}", flush=True)
    json.dump(out, open(os.path.join(XC, f"box_{i}.json"), "w"))
