#!/usr/bin/env python3
"""WBM15: part A at the line gate 3 asks for (1.5 times), and part D (shown, no vote).   python3 -B wbm15_rest.py -> wbm15_rest.out"""
from wbm15_count import *
AU, GM_S = 1.495978707e11, 1.32712440018e20; J = json.load(open(os.path.join(HERE, "wbm15_count.json"))); D = W.level(F, F["bin"], F["used"])["D1"][A2].max(1)
A0 = {"canonical": 9.3603e-11, "alt": 1.1303e-10}
lo, hi = 1.5 * LINE, 30.; n = ((D > lo) & (D <= hi)).sum(); C = W.chance(F, F["bin"], F["used"], (lo, hi)); ch = sum(C[B2[:, j], 0].sum() - C[B2[:, j], 1].sum() for j in (0, 1))
cnt = lambda k: np.mean([((d.max(1) > lo) & (d.max(1) <= hi)).sum() for d in skies(k)[1]]); f = J["A"]["fits"]["C"]; t = (1 - f["share"]) * cnt("C") + f["share"] * cnt("C_L" + f["cut"]) - cnt("none"); Fa = (n - ch) / t; e = np.sqrt(n / t ** 2 + (ch / 3 / t) ** 2 + (.15 * max(Fa, .3)) ** 2); print("A at D %.1f to 30: seen %d, by chance %.1f, the mix would give %.0f: F = %.2f +- %.2f  %s" % (lo, n, ch, t, Fa, e, "FEWER" if Fa + 3 * e < 1 else "not FEWER"))
g = GM_S * (z("M1_msun") + z("M2_msun")) / (z("sep_kAU") * 1e3 * AU) ** 2
for foot, law in (("canonical", "lawc"), ("alt", "lawa")):
    wk, st = g < A0[foot], g > 4 * A0[foot]; r = lambda v, m: np.median(np.log(v[wk & m])) - np.median(np.log(v[st & m])); al = np.ones(len(VREAL), bool); boost = np.mean([r(v, al) for v in skies(law)[0]]) - np.mean([r(v, al) for v in skies("none")[0]]); bd = D > LINE; rng = np.random.default_rng(5); sham = np.std([r(VREAL, ~np.isin(np.arange(len(bd)), rng.choice(len(bd), bd.sum(), replace=False))) - r(VREAL, al) for _ in range(500)]); mk = [r(v, d.max(1) < LINE) - r(v, al) for v, d in zip(*skies("slow_L50")[:2])]
    print("D %s: weak %d, strong %d pairs; law's boost %.3f in ln speed; bending pairs left out move the reading by %+.3f of the boost (leaving out as many at random: +- %.3f; made up, slow orbits, line 50: %+.3f +- %.3f); bend: weak %.3f, strong %.3f" % (foot, wk.sum(), st.sum(), boost, (r(VREAL, ~bd) - r(VREAL, al)) / boost, sham / boost, np.mean(mk) / boost, np.std(mk) / boost, bd[wk].mean(), bd[st].mean()))
