#!/usr/bin/env python3
"""MWF1, after the fact, no vote: what would have to be wrong with the data for the calm-charge form to do it? python3 -B mwf1_redteam.py -> mwf1_redteam.out
Every loosening is given to the calm-charge form, the round reading and the ordinary halo alike."""
import os
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "mwf1.py")).read().split('if __name__ == "__main__":')[0])
def pair(n, **k):
    """k may hold: scale (error of one factor common to all 43 pulls), shift (error of one km/s offset common to the speeds)"""
    sc, sh = k.pop("scale", 0.), k.pop("shift", 0.); dV, dK, o = k.pop("dV", (V3, E3)), k.pop("dK", (K, EK)), {}
    for nm, kd, f in (("calm canonical", "exact", "canonical"), ("calm alt", "exact", "alt"), ("round canonical", "round", "canonical"), ("round alt", "round", "alt"), ("halo", "halo", None)):
        best = None
        for a in (np.linspace(-3, 3, 25) if sc else (0.,)):
            for b in (np.linspace(-3, 3, 13) if sh else (0.,)):
                r = fit(kd, f, dV=(dV[0] + sh * b, dV[1]), dK=(dK[0] * (1 + sc * a), dK[1] * (1 + sc * a)), **k); r["tot"] = r["chi2"] + a * a + b * b; r["ab"] = (float(a), float(b))
                if best is None or r["tot"] < best["tot"]: best = r
        worst = max(max(abs(x) for x in best["dV"]), max(abs(x) for x in best["t"][:4]), abs(best["ab"][0]), abs(best["ab"][1])); best["worst"] = worst; p = float(CHI2.sf(best["tot"], best["dof"])); best["w2"] = "does it" if p >= .01 and worst <= 2 else "strained" if p >= .0027 and worst <= 3 else "fails"; o[nm] = best
    P("  %-52s %s" % (n, " | ".join("%s %s %.1f, worst %.1f" % (x, y["w2"], y["tot"], y["worst"]) for x, y in o.items()) + ("; common factor on the pulls %.2f / %.2f" % tuple(1 + sc * o[x]["ab"][0] for x in ("calm canonical", "calm alt")) if sc else "") + ("; speeds moved %+.0f / %+.0f km/s" % tuple(sh * o[x]["ab"][1] for x in ("calm canonical", "calm alt")) if sh else ""))); return o
from concurrent.futures import ProcessPoolExecutor
mk = lambda i, c, e: tuple(np.where(np.arange(4) == i, x, y) for x, y in zip((c, e), PRI))
JOB = [("as in the lane", {}), ("one factor common to all pulls, +- 5 per cent", dict(scale=.05)), ("one factor common to all pulls, +- 10 per cent", dict(scale=.10)), ("one shift common to the speeds, +- 5 km/s", dict(shift=5.)), ("both, 10 per cent and 5 km/s", dict(scale=.10, shift=5.)), ("star column +- 5 in place of 3", dict(pri=mk(1, 33.1, 5.))), ("star column 28 +- 3", dict(pri=mk(1, 28., 3.))), ("every error 1.5 times larger", dict(pri=(PRI[0], 1.5 * PRI[1]), dV=(V3, 1.5 * E3), dK=(K, 1.5 * EK))), ("every error 1.7 times larger", dict(pri=(PRI[0], 1.7 * PRI[1]), dV=(V3, 1.7 * E3), dK=(K, 1.7 * EK))), ("the 20 kpc speed from Eilers and Ou, 203 +- 6", dict(dV=(np.array([234.6, 203., 182.8]), np.array([1.7, 6., 13.7])))), ("speeds only (no pulls)", dict(dK=(K, 1e3 * EK))), ("pulls only (no speeds)", dict(dV=(V3, 1e3 * E3)))]
def run(j):
    LOG.clear(); import io, contextlib
    with contextlib.redirect_stdout(io.StringIO()): pair(j[0], **dict(j[1]))
    return LOG[0]
if __name__ == "__main__":
    with ProcessPoolExecutor(8) as q: L = list(q.map(run, JOB))
    T = "After the fact, no vote. chi-square with priors; 'worst' is the largest single miss in errors; does it: p at least 0.01 and worst at most 2; strained: 0.0027 and 3\n" + "\n".join(L); print(T); open(os.path.join(HERE, "mwf1_redteam.out"), "w").write(T + "\n")
