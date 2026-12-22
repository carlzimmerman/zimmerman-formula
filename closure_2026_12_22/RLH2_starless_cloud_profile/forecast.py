"""RLH2 addendum, after the result, information only: could a sharper VLA map (C configuration, 20 arcsec beam) separate the law from a halo?
Noise per beam in Jy km/s is that of the published D map (4.06e18 per cm^2 in 61.2 x 45.3 arcsec, 5.9 h) and falls as one over the square root of time. Noise-free rings from one picture, refitted with the other, old rings and width kept. Usage: python3 -I forecast.py"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); s = open(os.path.join(HERE, "rlh2.py")).read().split("ALL = slice(None)")[0]; exec(s)
BC = 20. / 60; F_["C"] = BC; EDGE = np.arange(7) * BC; sig59 = 4.06e18 * 61.2 * 45.3 / (20. * 20.); print(f"noise of a 20 arcsec map in 5.9 h: {sig59:.2e} per cm^2 per beam")
WT0, S0, N0 = list(WT), SIG[:7].copy(), len(WT); WT = WT0 + [weight("C", a, b) for a, b in zip(EDGE[:-1], EDGE[1:])]; NBM = np.maximum(1, (EDGE[1:] ** 2 - EDGE[:-1] ** 2) * math.pi / (1.133 * BC ** 2))
TT = TB * 1.16; eta = share("HM01", "A")[0]; obs = lambda c, D: np.array([c.seen(w, D) for w in WT] + [c.W]); ms = lambda m, c: (lambda q: Cloud(q[0], q[1], eta))(cut(10 ** m, c, 1.16)); FAM, TRUE = {}, {}
for ft, a0 in A0.items():
    n0 = np.geomspace(1.2e-3, .06, 40); r, Y, M = solve(n0, a0); FAM[ft] = [([Cloud(r, Y[:, k], eta) for k in range(40)], np.log(n0), 0.)]; b = {"canonical": .00512, "alt": .00548}[ft]; r, Y, M = solve(np.array([b, b * 1.01]), a0); TRUE[ft] = obs(Cloud(r, Y[:, 0], eta), {"canonical": 4.18, "alt": 4.12}[ft])
HAL = []
for c in np.geomspace(1.6, 26, 13):
    def edge(w, lo=8.6, hi=11.4):
        for _ in range(14): m = (lo + hi) / 2; lo, hi = (m, hi) if ms(m, c).M < w else (lo, m)
        return (lo + hi) / 2
    lm = np.linspace(edge(6e4), edge(3e6), 16); HAL.append(([ms(m, c) for m in lm], lm, ((math.log10(c) - math.log10(13)) / .16) ** 2))
FAM["halo, usual pull"] = HAL; FAM["halo, free"] = [(a, b, 0.) for a, b, _ in HAL]
for nm, lg, c, D in (("halo c 5.7", math.log10(7.49e9), 5.72, 3.6), ("halo c 7.7", math.log10(6.22e9), 7.7, 3.1)): TRUE[nm] = obs(ms(lg, c), D)
CACHE = {k: [(np.log(np.maximum(tab(cl), 1.)), par, p) for cl, par, p in v] for k, v in FAM.items() if k != "halo, free"}; CACHE["halo, free"] = [(t, par, 0.) for t, par, _ in CACHE["halo, usual pull"]]
def chi(fam, data, sg):
    out = 1e9
    for t, par, pull in CACHE[fam]:
        pf = np.linspace(par[0], par[-1], 10 * (len(par) - 1) + 1); df = np.arange(DD[0], DD[-1], .04); v = np.exp(RGI((par, DD), t)(np.stack(np.meshgrid(pf, df, indexing="ij"), -1))); out = min(out, float((((v - data) / sg) ** 2).sum(-1).__add__(((df - 3.6) / .7) ** 2 + pull).min()))
    return out
print("expected chi^2 of each wrong picture minus that of the right one (9 = three errors)")
for hrs in (0., 5.9, 20., 50., 100., 200.):
    sc = sig59 / np.sqrt(NBM) * math.sqrt(5.9 / hrs) if hrs else np.full(6, 1e30); sg = np.concatenate([S0, sc, [2.7]]); line = []
    for tr, d in TRUE.items():
        x = {k: chi(k, d, sg) for k in CACHE}
        if tr in A0: line.append(f"{tr} true: usual halo {x['halo, usual pull'] - x[tr]:+.1f}, any halo {x['halo, free'] - x[tr]:+.1f}")
        else: line.append(f"{tr} true: law {x['canonical'] - x['halo, free']:+.1f} / {x['alt'] - x['halo, free']:+.1f}")
    print(f"{hrs:5.1f} h | " + " | ".join(line), flush=True)
