#!/usr/bin/env python3
"""GFC2 information only (POST HOC, after gfc2_twin_noise_info.out): is the planted-Newton twin bias in field-dominated
cones made by the mock's field pool (real stars with q < 0.1 leave a hole at the cluster's own proper motion)?
Same twin, field drawn from ALL bin stars with weight 1 - q (no hole). 20 seeds per cluster. No word. Adopts nothing.
   python3 -B gfc2_field_hole_info.py <cone dir>"""
import sys, math, json, warnings
import numpy as np
warnings.filterwarnings("ignore")
__file__ = __import__("os").path.abspath("gfc2_run.py")
exec(open(__file__).read().split("if __name__")[0])
def mock_nohole(s, L, A, res, K, rhl, fac_out, rng):
    q = res["q"]; d = L["data"]; w = (1 - q) / (1 - q).sum()
    # temporarily make every star eligible for the pool, drawn by field weight 1 - q
    th = res["th"]; o = {}
    w_in = q * (d["b"] == 0); s2 = sigp_at(K, d["R"], rhl) ** 2
    scale = res["si"] / math.sqrt(np.sum(w_in * s2) / np.sum(w_in)); nocol = float(np.sum(q * ~np.isfinite(d["C"])) / np.sum(q))
    for name, D in (("data", d), ("core", L["core"])):
        N = len(D["R"]); isc = rng.random(N) < (q if name == "data" else np.full(N, th["f"][0]))
        sp = sigp_at(K, D["R"], rhl) * scale
        if name == "data": sp = np.where(d["b"] == 1, sp * fac_out, sp)
        v = A["mu"] + rng.standard_normal(D["e"].shape) * np.sqrt(sp[:, None] ** 2 + D["e"] ** 2)
        e = D["e"].copy(); plx = A["plx"] + rng.standard_normal(N) * np.sqrt(D["eplx"] ** 2 + PLXSYS ** 2); eplx = D["eplx"].copy()
        idc = rng.integers(0, len(A["corepos"][0]), N)
        C = A["corepos"][0][idc] + 0.05 * rng.standard_normal(N); G = A["corepos"][1][idc] + 0.20 * rng.standard_normal(N)
        C = np.where(rng.random(N) < nocol, np.nan, C); fi = ~isc
        j = rng.choice(len(d["R"]), fi.sum(), p=w)
        v[fi], e[fi], plx[fi], eplx[fi], C[fi], G[fi] = d["v"][j], d["e"][j], d["plx"][j], d["eplx"][j], d["C"][j], d["G"][j]
        o[name] = dict(D, v=v, e=e, plx=plx, eplx=eplx, C=C, G=G)
    return dict(L, data=o["data"], core=o["core"])
R = json.load(open("gfc2_results.json"))["clusters"]
print("cluster     mock-y mean (q<0.1 pool, D4)   mock-y mean (weight 1-q, no hole)   sd   n")
prev = {l.split()[0] + " " + l.split()[1]: float(l.split()[3]) for l in open("gfc2_twin_noise_info.out") if l[:3] in ("NGC", "BH ", "Ter", "IC ")}
res_all = {}
for s in R:
    L = load(s); A = anchor(s, L); c = L["core"]; k = L["k"]; vm = c["v"] / k
    rad = 3 * max(par[s]["sig0"], 2.0) / k + 3 * float(np.median(np.hypot(*(c["e"] / k).T)))
    mm = np.hypot(*(vm - A["mu"] / k).T) < rad; fin = mm & np.isfinite(c["C"])
    A["corepos"] = (c["C"][fin], c["G"][fin]) if fin.sum() > 0 else (c["C"][mm], c["G"][mm])
    K, _ = king_for(par[s]["rt"] / par[s]["rhl"]); r = measure(s, L["data"], A, K, boot=False); yv = []
    for sd in range(20):
        rng = np.random.default_rng(31000 + sd); Lm = mock_nohole(s, L, A, r, K, par[s]["rhl"], 1.0, rng); Am = anchor(s, Lm)
        if Am is None: continue
        Am["corepos"] = A["corepos"]; rm = measure(s, Lm["data"], Am, K, boot=False)
        if not screen(s, rm): continue
        yv.append(math.log(rm["Q"] / QN_king(K, par[s]["rhl"], Lm["data"]["R"], rm["q"], Lm["data"]["b"])))
    yv = np.array(yv); res_all[s] = yv.mean()
    print(f"{s:10s} {prev.get(s, float('nan')):+.3f}                          {yv.mean():+.3f}                           {yv.std(ddof=1):.3f}  {len(yv)}")
m = np.array(list(res_all.values())); x = np.array([R[s]["xcan"] for s in res_all])
print(f"rms mock-y mean {np.sqrt(np.mean(m**2)):.3f}; slope of mock-y mean on x_can {np.polyfit(x, m, 1)[0]:+.2f}")
print("Information only, post hoc. No word. Adopts nothing.")
