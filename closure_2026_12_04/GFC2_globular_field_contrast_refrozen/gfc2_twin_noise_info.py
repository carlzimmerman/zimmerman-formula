#!/usr/bin/env python3
"""GFC2 information only (POST HOC, written after gfc2_results.out was read): per-cluster spread of the twin pipeline's
y under planted Newton (x = 0, no scatter), 20 seeds, against the real bootstrap error stat_i. Asks whether the REML
s_int (0.084 on data, about the same in the no-scatter twins T3) is pipeline noise the bootstrap does not capture.
No word. Adopts nothing.   python3 -B gfc2_twin_noise_info.py <cone dir>"""
import sys, math, json, warnings
import numpy as np
warnings.filterwarnings("ignore")
__file__ = __import__("os").path.abspath("gfc2_run.py")
exec(open(__file__).read().split("if __name__")[0])
R = json.load(open("gfc2_results.json"))["clusters"]
print("cluster     stat   mock-y mean   mock-y sd   sd/stat   (planted Newton, 20 seeds)")
sds, sts, means, xs = [], [], [], []
for s in R:
    L = load(s); A = anchor(s, L); c = L["core"]; k = L["k"]; vm = c["v"] / k
    rad = 3 * max(par[s]["sig0"], 2.0) / k + 3 * float(np.median(np.hypot(*(c["e"] / k).T)))
    mm = np.hypot(*(vm - A["mu"] / k).T) < rad; fin = mm & np.isfinite(c["C"])
    A["corepos"] = (c["C"][fin], c["G"][fin]) if fin.sum() > 0 else (c["C"][mm], c["G"][mm])
    K, _ = king_for(par[s]["rt"] / par[s]["rhl"]); r = measure(s, L["data"], A, K, boot=False); yv = []
    for sd in range(20):
        rng = np.random.default_rng(31000 + sd); Lm = mock(s, L, A, r, K, par[s]["rhl"], 1.0, rng); Am = anchor(s, Lm)
        if Am is None: continue
        Am["corepos"] = A["corepos"]; rm = measure(s, Lm["data"], Am, K, boot=False)
        if not screen(s, rm): continue
        yv.append(math.log(rm["Q"] / QN_king(K, par[s]["rhl"], Lm["data"]["R"], rm["q"], Lm["data"]["b"])))
    yv = np.array(yv); m, sdv = yv.mean(), yv.std(ddof=1)
    sds.append(sdv); sts.append(R[s]["stat"]); means.append(m); xs.append(R[s]["xcan"])
    print(f"{s:10s} {R[s]['stat']:.3f}   {m:+.3f}        {sdv:.3f}       {sdv/R[s]['stat']:.2f}   (n {len(yv)})")
sds, sts, means, xs = map(np.array, (sds, sts, means, xs))
print(f"median sd/stat {np.median(sds/sts):.2f}; rms mock-y mean {np.sqrt(np.mean(means**2)):.3f};"
      f" slope of mock-y mean on x_can {np.polyfit(xs, means, 1)[0]:+.2f}")
print("Information only, post hoc. No word. Adopts nothing.")
