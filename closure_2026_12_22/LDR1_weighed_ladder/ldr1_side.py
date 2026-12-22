#!/usr/bin/env python3
"""LDR1 reported, no word: thirds of central speed per bin; law speeds. python3 -W ignore -B ldr1_side.py -> ldr1_side.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
from ldr1_core import *; O = []; P = lambda s: (print(s, flush=True), O.append(s)); M = json.load(open(os.path.join(HL, "ldr1.json")))["main"]
if __name__ == "__main__":
    P("LDR1 reported, no word. Law speed (G N M a0)^(1/4) of each bin, km/s, and need over held")
    for f in FT: N, H = np.array(M[f]["N"]), np.array(M[f]["H"]); P(f"  [{f}] speed of the need " + " ".join(f"{Vh(l + np.log10(n), f):4.0f}" for l, n in zip(M["lm"], N)) + " | of the held " + " ".join(f"{Vh(l + np.log10(n), f):4.0f}" for l, n in zip(M["lm"], H)) + " | need over held " + " ".join(f"{a:.2f}" for a in N / H) + " | held baryons, 1e11 Msun " + " ".join(f"{h * 10 ** (l - 11):.2f}" for l, h in zip(M["lm"], H)))
    c, p, h = data(); S = pick(c, p, h); has = np.zeros(len(S["ok"]), bool); has[S["i"]] = True; P("thirds of central speed inside each bin, canonical: Sigma_Re, need N, stars weighed W, left for gas")
    for b in range(2, 6):
        x = bins(S)[b] & has; u = np.flatnonzero(x); r = S["S"][u] - np.polyval(np.polyfit(S["lm"][u], S["S"][u], 1), S["lm"][u]); q = np.quantile(r, [1 / 3, 2 / 3]); t = []
        for k in (r < q[0], (r >= q[0]) & (r < q[1]), r >= q[1]):
            s = np.zeros(len(S["ok"]), bool); s[u[k]] = True; o = need(S, s, nb=100, full=False); W = weighed("canonical", S, [u[k]], corr=False, lw=h["lmw"], nb=50); n = o["N"][:, 0]; t.append(f"{10 ** S['S'][u[k]].mean():.0f} km/s N {n[0]:.2f} +- {n[1:].std():.2f} W {W[0, 0]:.2f} left {n[0] - W[0, 0] - o['C'][0]:+.2f}")
        P(f"  {BINS[b]:.1f}-{BINS[b + 1]:.1f}: " + " | ".join(t))
    open(os.path.join(HL, "ldr1_side.out"), "w").write("\n".join(O) + "\n")
