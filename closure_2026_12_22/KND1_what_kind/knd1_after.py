#!/usr/bin/env python3
"""KND1 after the words, post hoc. (a) the age against central speed line, whose grid in knd1_real.py was too coarse and gave no number; (b) room for gas in thirds of central speed; (c) the star-mass scale of the weighed galaxies against the hosts'. python3 -W ignore -B knd1_after.py age | rest. Sets no word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from knd1_real import *; from knd1_real import _likk; O = []; P = lambda s: (print(s), O.append(s))
def age():
    S, M, CW = base(); g = np.isfinite(S["S"]) & (CW[0] > 0) & np.isfinite(PR["D"]); nh = np.bincount(S["i"], minlength=len(S["ok"])); P("KND1 after the words, post hoc: central speed against age at fixed star mass, one standard step each, change of ln(companions' speed). Sets no word")
    for q, c in (("red", True), ("blue", False)):
        k = g & (S["red"] == c); kk = k[S["i"]] & (S["R"] < 300); i = S["i"][kk]; w = CW[:101, i] / nh[i]; w = w * (len(i) / w.sum(1, keepdims=True)); V = Vh(S["lm"][i], "canonical"); rk = np.clip(np.searchsorted(RG, S["R"][kk], side="right") - 1, 0, 3); ab = {}
        for n, v in (("S", S["S"]), ("D", PR["D"])): m = np.polyfit(S["lm"][k], v[k], 1); x = v - np.polyval(m, S["lm"]); sd = np.sqrt(np.cov(x[k], aweights=CW[0][k])); ab[n] = (x - np.average(x[k], weights=CW[0][k])) / sd; ab[n + "sd"] = float(sd)
        h = .03 if c else .07; ga, gb = h * np.arange(-3, 6), h * np.arange(-4, 5); L = np.zeros((101, 9, 9)); sg = GRID[::2]
        for a, x in enumerate(ga):
            for b, y in enumerate(gb): Ve = V * np.exp(x * ab["S"][i] + y * ab["D"][i]); L[:, a, b] = np.concatenate([_likk(Ve, S["dv"][kk], w[t:t + 51], rk, sg) for t in range(0, 101, 51)])
        A, B = [f.ravel() for f in np.meshgrid(ga, gb, indexing="ij")]; X = np.c_[np.ones(81), A, B, A * A, B * B, A * B]; r = []
        for l in L: y = l.ravel(); t = np.argsort(-y)[:30]; f = np.linalg.lstsq(X[t], y[t], rcond=None)[0]; r.append(np.linalg.solve([[2 * f[3], f[5]], [f[5], 2 * f[4]]], [-f[1], -f[2]]))
        r = np.array(r); P(f"  {q} ({k.sum():,} hosts): central speed at fixed age {r[0, 0]:+.3f} +- {r[1:, 0].std():.3f}; age at fixed central speed {r[0, 1]:+.3f} +- {r[1:, 1].std():.3f}; the two correlate {np.corrcoef(ab['S'][k], ab['D'][k])[0, 1]:.2f}; steps {ab['Ssd']:.3f} dex and {ab['Dsd']:.3f} in the 4000 A break")
    open(os.path.join(HERE_, "knd1_after_age.out"), "w").write("\n".join(O) + "\n")
def rest():
    m = dict(np.load(os.path.join(SH, "main.npz"))); p = np.load(os.path.join(SH, "report.npz")); S0 = float(m["S0"]); host = dict(red=m["hr"], S=m["hS"], lm=m["hl"], w=m["hw"]); P("KND1 after the words, post hoc: room for gas in thirds of central speed at fixed star mass (N outside less stars weighed inside). Sets no word")
    for f, ft in enumerate(FEET):
        for q, c in (("red", True), ("blue", False)):
            k = host["red"] == c; r = host["S"] - np.polyval(np.polyfit(host["lm"][k], host["S"][k], 1), host["lm"]); t = np.percentile(r[k], [100 / 3, 200 / 3]); x = []
            for j, u in enumerate((r < t[0], (r >= t[0]) & (r < t[1]), r >= t[1])): W = weigh(ft, S0, dict(host, w=np.where(k & ~u, 0, host["w"])), nb=300)[q]["W"]; n = np.exp(p[f"{q}{j}"][:, f]); x.append((float(p[f"{q}{j}s"]), n[0], n[1:].std(), W[0], W[1:].std()))
            P(f"  [{ft}] {q}: " + "; ".join(f"{a:.0f} km/s: need {b:.2f} +- {e:.2f}, stars {d:.2f} +- {g:.2f}, left {b - d:.2f} +- {np.hypot(e, g):.2f}" for a, b, e, d, g in x))
        g = weigh(ft, S0, host, nb=300); s = {"red": .037, "blue": 0.}; P(f"  [{ft}] weighed galaxies' star masses sit 0.037 dex lower against Wisconsin's than the hosts' (red; blue 0.000). Corrected: stars red {g['red']['W'][0] * 10 ** -.037:.2f}, left for gas {np.exp(m['red0'][0, f]) - g['red']['W'][0] * 10 ** -.037:.2f}")
    for lab, l0, lS in (("canonical", (m["red0"] - m["blue0"])[:, 0], (m["redS"] - m["blueS"])[:, 0]),): sh = 1 - lS / l0; P(f"  share of the gap that goes with central speed {sh[0]:.2f}, 95 per cent of draws {np.percentile(sh[1:], 2.5):.2f} to {np.percentile(sh[1:], 97.5):.2f}")
    open(os.path.join(HERE_, "knd1_after_gas.out"), "w").write("\n".join(O) + "\n")
if __name__ == "__main__": globals()[sys.argv[1]]()
