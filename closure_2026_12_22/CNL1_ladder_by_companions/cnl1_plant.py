#!/usr/bin/env python3
"""CNL1 step 4, the planted law: UniverseMachine's places, with every bound companion moving as the law says on its host's own ordinary matter (host stars, its companions' stars, and gas), neighbours keeping the box's motions, and the host itself pushed about by its companions. Shows what the measurement gives if the law is true. No real speed is read. python3 -W ignore -B cnl1_plant.py <class> <gas in host star masses, comma list for the six cells> <tag>. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing"""
from cnl1_need import *; from cnl1_box import *; import json
def radial(npf, foot, lMs, beta=0.):
    """the law's speed spread sigma_r (km/s) against distance in space, for each log mass"""
    from rbs1_shape import RR, DL, KPC; a1, a2, b = npf; n = (RR / b) ** -a1 * (1 + RR / b) ** (a1 - a2); o = []
    for m in lMs: y = n * a_law(10 ** m, 0., A0[foot]) * RR * KPC; I = np.r_[np.cumsum((.5 * (y[1:] + y[:-1]) * DL)[::-1])[::-1], 0]; o.append(np.sqrt(I / n) / 1e3)
    return RR, np.array(o)
NPF = None                                                      # (1.7, 2.6, 180.) gives the first, too concentrated plant back (DEPARTURES D7)
def spread(S, g):
    """number profile in space of the bound companions used, 30 to 400 kpc (their own cut at the halo's edge left out): the profile the law's speeds must go with"""
    R = []
    for (off, F_, p, a), f in zip(S["raw"], S["f"]): H = F_["id"]; I, J = p["I"], p["J"]; t = (g["upid"][J] == g["id"][H][I]) & f; d = g["pos"][J[t]][:, :3].astype(float) - g["pos"][H][I[t]][:, :3]; d -= BOX * np.round(d / BOX); R.append(np.sqrt((d ** 2).sum(1)) * KP)
    R = np.concatenate(R); R = R[(R > 30) & (R < 400)]; q = np.geomspace(30, 400, 400); best = (1e99,)
    for a1 in np.arange(.4, 2.41, .1):
        for a2 in np.arange(a1, 4.01, .2):
            for b in (100., 200., 400.): n = lambda r: (r / b) ** -a1 * (1 + r / b) ** (a1 - a2); L = -(np.log(n(R)) + 2 * np.log(R)).sum() + len(R) * np.log(np.trapz(q ** 3 * n(q), np.log(q))); best = min(best, (L, float(a1), float(a2), b))
    return best[1:]
def plantset(i, foot, gas, seed=5, w=2.25, boost=1., kick=True, bound="id", thin=1., drop=.7, q_=50, arm="fresh"):
    """boxset with the law's motions. gas: star masses of the host, one number per cell. Returns the pairs, and the ordinary matter held per host"""
    S = boxset(i, seed=seed, thin=thin, drop=drop, q_=q_, keep=True, arm=arm); g, _ = base(); rng = np.random.default_rng(900 + seed + i); n = len(S["lm"]); LMg = np.linspace(10, 14.5, 46); up = g["upid"]; ids = g["id"]; o = []; npf = NPF or spread(S, g); RRg, SR = radial(npf, foot, LMg); S["npf"] = npf
    held = np.zeros(n)
    for ax, (off, F_, p, a) in enumerate(S["raw"]):
        H = F_["id"]; I, J = p["I"], p["J"]; sat = up[J] == ids[H][I]; d = g["pos"][J][:, :3].astype(float) - g["pos"][H][I][:, :3]; d -= BOX * np.round(d / BOX); r3 = np.sqrt((d ** 2).sum(1)) * KP; ms = 10. ** p["lmj"]; m0 = 10 ** F_["lm"]; sc = np.bincount(I[sat], ms[sat], len(H)); cell = np.searchsorted([1, 2, 3, 5, 8], S["N"][off:off + len(H)], side="right"); hd = m0 * (w + np.asarray(gas)[cell]) + sc; held[off:off + len(H)] = hd
        # speeds of bound companions, one draw each; the host moves against them
        lm_ = np.log10(hd * boost)[I]; iu = np.clip((lm_ - LMg[0]) / (LMg[1] - LMg[0]), 0, len(LMg) - 1.001); k = iu.astype(int); u = iu - k; x = np.clip(np.interp(np.log(np.clip(r3, 5, 3000)), np.log(RRg), np.arange(len(RRg))), 0, len(RRg) - 1.001); y = x.astype(int); t = x - y; s = (1 - u) * ((1 - t) * SR[k, y] + t * SR[k, y + 1]) + u * ((1 - t) * SR[k + 1, y] + t * SR[k + 1, y + 1]); v = s * rng.standard_normal(len(I)); rec = np.bincount(I[sat], (ms * v)[sat], len(H)) / hd if kick else np.zeros(len(H)); V = np.where(sat, v - rec[I], p["V"] * .985); o.append((sat, V, a))
    S["held"] = held; f = S["f"]; S["sat"] = np.concatenate([x[0][k] for x, k in zip(o, f)]); S["dv"] = np.concatenate([x[1][k] for x, k in zip(o, f)]); S.pop("raw"); return S      # Np stays as counted before planting
def ladder(S, W=1500., nb=20, red=None, foot=FT, cells=None, names=None, **kw):
    """need in every rung; the rung without companions leaves out every host in LDR3's reach"""
    out = {}
    for (a, b), nme in zip(cells or CELL, names or CN):
        h = (S["N"] >= a) & (S["N"] <= b) & (S["w"] > 0); g_ = S["w"] > 0; g_ = g_ if red is None else g_ & ((S["ss"] < -11) == red); g_ = g_ & ~S["reach"] if a == 0 else g_; h = h & g_; k = g_[S["i"]] & (S["Np"] >= a) & (S["Np"] <= b) & (np.abs(S["dv"]) < W)
        if k.sum() < 40: continue
        o = {f: need(S["i"][k], S["R"][k], S["dv"][k], S["lm"][S["i"][k]], f, nb=nb, hw=S["w"], W=W, **kw) for f in foot}; w = S["w"] * h; f0 = foot[0]; r = out[nme] = dict(pairs=int(o[f0]["n"]), kms=float(o[f0]["kms"][0]), share=o[f0]["share"], q={f: float(o[f]["q"][0]) for f in foot}, eq=float(o[f0]["q"][1:].std()), ekms=float(o[f0]["kms"][1:].std()), hosts=int(o[f0]["hosts"]), sN=float(np.average(S["sN"], weights=w)), M=float(np.log10(np.average(S["M"], weights=w))), frac=float(w.sum() / S["w"].sum()), lm=float(np.average(S["lm"], weights=w)))
        if "held" in S: r["held"] = float(np.average((S["held"] / 10 ** S["lm"])[S["i"][k]])); r["sat"] = float(np.average(S["sat"][k], weights=S["w"][S["i"][k]]))
    return out
if __name__ == "__main__":
    i = int(sys.argv[1]); gas = [float(x) for x in sys.argv[2].split(",")]; tag = sys.argv[3]; gas = gas * 6 if len(gas) == 1 else gas; R = {}
    for f in FT[:1] if len(sys.argv) > 4 else FT:
        S = plantset(i, f, gas); R[f] = o = ladder(S, foot=(f,))
        for n, r in o.items(): print(f"law planted, {f}, class {i}, {n} companions: {r['pairs']} pairs ({r['sat']:.2f} bound), width {r['kms']:.0f} km/s, held {r['held']:.2f}, need found {np.exp(r['q'][f]):.2f} (+- {r['eq']:.2f} in ln), need over held {np.exp(r['q'][f]) / r['held']:.2f}", flush=True)
    json.dump(R, open(os.path.join(XC, f"plant_{tag}_{i}.json"), "w"))
