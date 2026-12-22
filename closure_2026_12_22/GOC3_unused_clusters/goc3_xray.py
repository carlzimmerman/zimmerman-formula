#!/usr/bin/env python3
"""GOC3 against published X-ray gas densities (after the word; changes no word). Clerc et al. 2026 (arXiv:2612.13134, tables 1 and 2, equations 3 to 5) give the median gas density of eRASS1 clusters,
the same catalogue, from X-ray brightness, along four growth tracks. Here: the gas share it means inside R500 and from R500 to 2 R500 for clusters of the masses and distances weighed in GOC3, and the rise
from inside to outside in light and medium clusters over that in heavy ones (RR), beside the weighed values. X-ray brightness goes as density squared, so clumps read high; pressure misses turbulence, so it
reads low: compare light with heavy, not the levels. Their profiles are X-ray fits that reach 1 to 2 R500, and at larger distance they rest on the fit's priors, as they say. Adopts nothing."""
import os, re, math, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT, RISE = [], []; CB = .156
def say(t=""): OUT.append(t); print(t, flush=True)
X = np.array([.02, .05, .1, .3, .7, 1, 2]); LPHI = np.array([3.2, 2.9, 2.6, 2.2, 1.8, 1.5, .95])                     # table 1
TR = {.12: (.6, .4, .5, -1.0, .7, 3.3), .38: (.75, .9, 1.35, -.3, .65, 1.85), 1.2: (.95, 1.6, 3.0, -.1, .55, 1.1), 3.8: (1.35, 1.6, 3.1, .15, .53, .4)}   # table 2: z*, M500* (1e14), p_in, p_out, x_m, tau_m
E = lambda z: math.sqrt(.29 * (1 + z) ** 3 + .71)
from scipy.interpolate import CubicSpline
phi = CubicSpline(np.log(X), LPHI * math.log(10))
def lnrho(x, z, M0): zs, _, pi, po, xm, tm = TR[M0]; tau = np.where(x < xm, pi * (x - xm), po * (x - xm)) + tm; return phi(np.log(np.clip(x, .02, 2))) + (tau * math.log(E(z) / E(zs)) if z < zs else 0)
def track(M0, z): zs, Ms = TR[M0][:2]; M_ = 10 * M0 * .53; return M_ * (Ms / M_) ** (z / zs)                       # M500 in 1e14 along the track: 0.53 of the virial mass today, their M500* at z*, straight in ln M between
def at(x, M, z):
    """their median gas density over the critical one for M500 = M (1e14) at redshift z, between the two nearest tracks in ln M"""
    k = sorted(TR); m = [track(q, z) for q in k]; j = int(np.clip(np.searchsorted(m, M) - 1, 0, 2)); w = np.clip(math.log(M / m[j]) / math.log(m[j + 1] / m[j]), 0, 1); return (1 - w) * lnrho(x, z, k[j]) + w * lnrho(x, z, k[j + 1])
def shares(M, z, c):
    g = np.linspace(.002, 2, 2000); rho = np.exp(at(g, M, z)); mu = math.log(1 + c) - c / (1 + c); nfw = 500 / 3 * c ** 3 / mu / (c * g * (1 + c * g) ** 2); f = lambda s: (rho * g * g)[s].sum() / (CB * (nfw * g * g)[s].sum()); return f(g <= 1), f(g > 1)
def main():
    say("GOC3 beside the X-ray densities of Clerc et al. 2026 (same cluster list, other method). Shares of a full 0.156; levels are not comparable (clumps read high in X-rays, turbulence is missing from the weight)")
    S = {"near": ((1.87, .14, 2.60), (6.30, .20, 2.43)), "far": ((2.04, .49, 2.44), (6.68, .55, 2.52))}
    t = open(os.path.join(HERE, "goc3_after.out")).read()
    for k, (a, b) in S.items():
        l, h = shares(*a), shares(*b); r = (l[1] / l[0]) / (h[1] / h[0]); RISE.append(r); say(f"  {k}: light and medium (M500 {a[0]:.2f}e14, z {a[1]:.2f}) X-ray share inside {l[0]:.2f}, outside {l[1]:.2f}; heavy ({b[0]:.2f}e14, z {b[1]:.2f}) {h[0]:.2f}, {h[1]:.2f}. Light over heavy: inside {l[0] / h[0]:.2f}, outside {l[1] / h[1]:.2f}; rise of light over rise of heavy {r:.2f}")
        d = [math.exp(at(np.array([x]), a[0], a[1])[0] - at(np.array([x]), b[0], b[1])[0]) for x in (.1, .3, .7, 1, 1.5, 2)]; say("       density light over heavy at 0.1, 0.3, 0.7, 1, 1.5, 2 R500: " + ", ".join(f"{x:.2f}" for x in d))
    r = lambda n: re.search(n + r", graded .*?RR (\d\.\d+) \+- (\d\.\d+)", t).groups()
    for k, x in zip(("near", "far"), RISE): v, e = map(float, r(k)); say(f"  GOC3's rise of light over rise of heavy, {k}: {v:.2f} +- {e:.2f}, {(v - x) / e:+.1f} sigma from the X-ray value")
    say("  with the weighed gas inside in place of the X-ray gas (goc3_after.out): 1.39 +- 0.26 near, 1.74 +- 0.22 far, " + f"{(1.39 - RISE[0]) / .26:+.1f} and {(1.74 - RISE[1]) / .22:+.1f} sigma from the X-ray values")
    say("  their own tracks today (z 0.1), 1.2e14 over 1.2e15 at 0.1, 0.3, 0.7, 1, 2 R500: " + ", ".join(f"{math.exp(lnrho(np.array([x]), .1, .12)[0] - lnrho(np.array([x]), .1, 1.2)[0]):.2f}" for x in (.1, .3, .7, 1, 2)))
    open(os.path.join(HERE, "goc3_xray.out"), "w").write("\n".join(OUT) + "\n")
if __name__ == "__main__": main()
