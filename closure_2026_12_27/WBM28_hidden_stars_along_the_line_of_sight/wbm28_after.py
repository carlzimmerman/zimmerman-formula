"""WBM28, afterwards, no vote: what makes the extra differences? Adds a plain second kind of outlier that knows nothing of A1 (free share, free spread), lets the closest companions go free, and carries phi's grid to 12.
argv: SET MODEL   SET: main quiet bright brightquiet (both stars under 11 RVS; and quiet) old   MODEL: a1 (as read) free (closest companions free) plain (plain outliers added) both
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; MY = sys.argv[1:]; sys.argv[1:] = []
from wbm28_read import *
G12 = np.r_[0, .5, 1, 1.5, 2, 3, 4.2, 6, 8.5, 12]


class After(Fit):
    """p[12], p[13]: logit of the plain outliers' share, ln of their spread"""
    def __init__(s, *a, plain=False, free=False, **k):
        super().__init__(*a, **k); s.plain = plain
        if free: s.sd[10] = 5.
        s.p0, s.sd = np.r_[s.p0, -3.5, np.log(4.)], np.r_[s.sd, 3., .7]

    def lnl(s, p, x, y, dv):
        a, b1, b2, t = s.dens(p, dv); O1, O2, Ot = x * s.O[0], y * s.O[1], np.exp(p[10]) * s.Ot; c = 1 / (1 + np.exp(-p[11])); f = (a + O1 * b1 + O2 * b2 + Ot * t) / (1 + O1 + O2 + Ot)
        if s.plain: w = 1 / (1 + np.exp(-p[12])); g = np.sqrt(np.exp(2 * p[13]) + s.e ** 2); u = dv - s.H @ p[2:10]; f = (1 - w) * f + w * .39894 / g * np.exp(-.5 * (u / g) ** 2)
        return np.log((1 - c) * f + c * .39894 / 40 * np.exp(-.5 * (dv / 40) ** 2)).sum() - .5 * (((p - s.p0) / s.sd) ** 2).sum()


br = (K["grvs1"] < 11) & (K["grvs2"] < 11); SETS = dict(main=(m0, {}), quiet=(m0 & K["quiet"], dict(quiet=True)), bright=(m0 & br, {}), brightquiet=(m0 & br & K["quiet"], dict(quiet=True)), old=(m0 & K["old"], {}))
cb = np.minimum(K["bp_rp1"], K["bp_rp2"])                             # added after where.out: hot stars hold the extra differences
for n_, c_ in (("cool6", .6), ("cool7", .7), ("cool8", .8)): SETS[n_] = (m0 & (cb > c_), {}); SETS[n_ + "quiet"] = (m0 & (cb > c_) & K["quiet"], dict(quiet=True)); SETS[n_ + "bright"] = (m0 & (cb > c_) & br, {})
SETS["hot"] = (m0 & (cb <= .6), {}); SETS["cool6near"] = (m0 & (cb > .6) & (K["d"] < 200), {}); SETS["cool6far"] = (m0 & (cb > .6) & (K["d"] >= 200), {}); SETS["cool6e2"] = (b & (e < 2) & (cb > .6), {})
k, kw = SETS[MY[0]]; F = After("old", K, k, plain=MY[1] in ("plain", "both"), free=MY[1] in ("free", "both"), **kw); dv = DV[k]; L, P = F.curve(dv, G12); a = answer(L, G12); i = int(L.argmax()); p = P[i]; x = G12[i]; g = np.random.default_rng(4); od = np.argsort(e[k]); O_ = F.O.copy(); top = max(F.best(f, dv, p)[0] for f in (x,)); sh = []
for _ in range(4):
    pm = np.arange(len(od)); [pm.__setitem__(od[c:c + 200], g.permutation(od[c:c + 200])) for c in range(0, len(od), 200)]; F.O = O_[:, pm]; sh.append(max(F.best(f, dv, p)[0] for f in (0, 1, x)))
z = np.abs(dv - F.H @ p[2:10]) / e[k]
print("%-11s %-5s %5d pairs | phi %.2f +- %.2f, ln L over 0 %.1f, over 1 %.1f, best %.1f | true chances over shuffled %.1f +- %.1f | closest companions x %.2f (%.3f of the pairs) | error scale %.2f, extra scatter %.2f | plain outliers %.3f, spread %.1f km/s | beyond 3, 5 errors %d, %d" % (*MY, k.sum(), *a, L.max(), top - np.mean(sh), np.std(sh), np.exp(p[10]), (np.exp(p[10]) * F.Ot / (1 + np.exp(p[10]) * F.Ot)).mean(), np.exp(p[0]), np.exp(p[1]), 1 / (1 + np.exp(-p[12])) if F.plain else 0, np.exp(p[13]), (z > 3).sum(), (z > 5).sum()), flush=True)
