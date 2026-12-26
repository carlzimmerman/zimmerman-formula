"""WBM23 step 1: the law of mass ratios of companions at 3 to 100 au: q^g from the larger of 0.1 and 0.08 Msun/M1 to 1, plus a share t with q over 0.9 (the reading's own form).
argv: known (made-up samples) | read. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, sys; sys.dont_write_bytecode = True
from pathlib import Path
import numpy as np
from scipy.stats import chi2 as CHI
O = Path(__file__).resolve().parents[2] / "_external_data" / "wbm23"; GG, TT = np.linspace(-2.5, 3, 221), np.linspace(0, .5, 101)


def norm(g, lo): return np.where(np.abs(g + 1) < 1e-6, -np.log(lo), (1 - lo ** (g + 1)) / np.where(np.abs(g + 1) < 1e-6, 1, g + 1))


def like(q, lo):
    """log likelihood on the grid of slope g and share t of near twins; lo = smallest q a companion of this star could have and still be counted"""
    q, lo = np.asarray(q, float), np.asarray(lo, float); a = np.exp(GG[:, None] * np.log(q)) / norm(GG[:, None], lo[None]); b = (q > .9) / .1
    return np.log(np.maximum((1 - TT)[None, :, None] * a[:, None] + TT[None, :, None] * b, 1e-300)).sum(-1)


def fit(q, lo):
    L = like(q, lo); w = np.exp(L - L.max()); w /= w.sum(); i, j = np.unravel_index(L.argmax(), L.shape); g, t = (w.sum(1) * GG).sum(), (w.sum(0) * TT).sum()
    return dict(g=GG[i], t=TT[j], mean=(g, t), sd=(np.sqrt((w.sum(1) * (GG - g) ** 2).sum()), np.sqrt((w.sum(0) * (TT - t) ** 2).sum())), w=w)


def above(g, t, c, lo): return t + (1 - t) * norm(g, np.maximum(c, lo)) / norm(g, lo)      # share with q over c, c up to 0.9


def draw(g, t, lo, rng):
    n = len(lo); u = rng.random(n); q = np.exp(np.log(lo) * (1 - u)) if abs(g + 1) < 1e-6 else (lo ** (g + 1) + u * (1 - lo ** (g + 1))) ** (1 / (g + 1)); s = rng.random(n) < t; q[s] = rng.uniform(.9, 1, s.sum()); return q


def bins(q, lo, g, t, e=(0, .3, .5, .7, .9, 1.0001)):
    n = np.histogram(q, e)[0]; F = lambda c: above(g, t, c, lo) if c < .9 else (t * (1 - c) / .1 + (1 - t) * norm(g, np.maximum(min(c, .99999), lo)) / norm(g, lo) if c < 1 else 0 * lo)
    u = np.array([(F(a) - F(b)).sum() if a > 0 else (1 - F(b)).sum() for a, b in zip(e[:-1], e[1:])]); x = ((n - u) ** 2 / np.maximum(u, .5)).sum(); return n, u, x, CHI.sf(x, 2)


if __name__ == "__main__" and sys.argv[1] == "known":
    rng = np.random.default_rng(23)
    for n in (60, 100):
        for g, t in ((-.9, .03), (0, .1), (.5, .05)):
            R = []; P = []
            for _ in range(200): lo = np.where(rng.random(n) < .65, .1, rng.uniform(.13, .4, n)); q = draw(g, t, lo, rng); f = fit(q, lo); R.append([f["g"], f["t"], *f["mean"], *f["sd"], above(f["g"], f["t"], .5, .1)]); P.append(bins(q, lo, f["g"], f["t"])[3])
            R = np.array(R); print("%3d companions, planted g %+.1f t %.2f | best fit g %+.2f t %.2f, mean over the likelihood g %+.2f t %.2f | scatter of g %.2f, stated %.2f | share over 0.5: %.3f, true %.3f | chance under 0.01: %.1f %%" % (n, g, t, *R[:, :4].mean(0), R[:, 0].std(), R[:, 4].mean(), R[:, 6].mean(), above(g, t, .5, .1), 100 * np.mean(np.array(P) < .01)))


if __name__ == "__main__" and sys.argv[1] == "read":
    import wbm23_surveys as SV
    (rg, lost), rd = SV.raghavan(), SV.dwarfs(); low = lambda R: np.array([max(.1, .08 / r["m1"]) for r in R])

    def use(R, qmin=0):
        q = np.array([r["q"] for r in R]); lo = np.maximum(low(R), qmin); k = (q >= lo) & (lo < .9); return q[k].clip(0, 1), lo[k], np.array([r["a"] for r in R])[k], (~k).sum()

    def row(t, R, qmin=0, extra=0, show=True):
        q, lo, a, drop = use(R, qmin)
        if extra: q, lo = np.r_[q, np.linspace(.11, .29, extra)], np.r_[lo, np.full(extra, .1)]
        f = fit(q, lo); w = f["w"]; S = np.array([[above(g, tt, .5, .1) for tt in TT] for g in GG]); m = (w * S).sum(); e = np.sqrt((w * (S - m) ** 2).sum()); b = bins(q, lo, f["g"], f["t"]) if qmin < .3 else None
        if show: print("%-44s %3d companions (%d below the limit) | g %+.2f (%+.2f +- %.2f) t %.2f (%.2f +- %.2f) | share over 0.5: %.2f +- %.2f" % (t, len(q), drop, f["g"], f["mean"][0], f["sd"][0], f["t"], f["mean"][1], f["sd"][1], m, e) + (" | bins 0.1-0.3-0.5-0.7-0.9-1 seen %s fit %s chance %.3f" % (b[0].tolist(), b[1].round(1).tolist(), b[3]) if b else ""), flush=True)
        return f, m, e, b
    print("the reading's old law: g -0.90 t 0.03, share over 0.5: %.2f" % above(-.9, .032, .5, .1)); f, m, e, b = row("BOTH SURVEYS", rg + rd); _, m1, e1, _ = row("  Sun-like stars (Raghavan 2010)", rg); _, m2, e2, _ = row("  red dwarfs (Ward-Duong 2015)", rd)
    row("  3 to 30 au", [r for r in rg + rd if r["a"] < 30]); row("  30 to 100 au", [r for r in rg + rd if r["a"] >= 30]); row("  mass ratio over 0.2 only", rg + rd, .2); row("  measured or FG-67 masses only", [r for r in rg + rd if r["src"] != "type"]); fl = row("  the %d without a mass put at 0.1 to 0.3" % len(lost), rg + rd, extra=len(lost)); F = [r for r in SV.fg() if 3 <= r["a"] < 100 and r["m2"] > 0]; [r.update(q=min(1, r["m2"] / r["m1"])) for r in F]; far = {r["hip"] for r in SV.fg() if r["a"] > 2000}; row("  FG-67, mass ratio over 0.5 only", F, .5); row("  FG-67, over 0.5, with a companion past 2,000 au", [r for r in F if r["hip"] in far], .5)
    c1 = abs(m1 - m2) / np.hypot(e1, e2); print("C1 the surveys agree: %.1f errors | C2 the law describes the counts: chance %.3f | C3 see `known`" % (c1, b[3])); L = f["w"]; V = {"pic": (float(f["g"]), float(f["t"]))}
    for n, s in (("pic-", -1), ("pic+", 1)): i = np.abs(GG - (f["g"] + s * f["sd"][0])).argmin(); V[n] = (float(GG[i]), float(TT[L[i].argmax()]))
    V["low"] = (float(fl[0]["g"]), float(fl[0]["t"])); print("variants", V); json.dump(dict(variants=V, checks=[c1, float(b[3])], n=int(b[0].sum())), open(O / "law.json", "w"))
