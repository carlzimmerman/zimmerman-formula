#!/usr/bin/env python3
"""GPB1 post hoc (information only, written after the canonical grid word was printed; no word changes).
The frozen step 5 applies detection to the NOISY width (step 4). Detection physically acts on the true line, so the
width noise should not decide detection. Here: detection on the noise-free width; the q, ovalness and selection
treatment otherwise unchanged. Run at the frozen central and best corners and over the full grid's best, per footing,
for the law and LCDM R1+NFW.  nice -n 15 python3 -I -B gpb1_posthoc.py -> gpb1_posthoc.out / .json"""
import os, sys, json, itertools, runpy, io, contextlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "gpb1.py")).read()
cut = src.index("# ------------------------------------------------------------ K-ident")
NS = {"__file__": os.path.join(HERE, "gpb1.py"), "__name__": "gpb1_lib"}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], "gpb1.py", "exec"), NS)
np_ = np
FOOTS, R, K, snr, SN, W, sq = NS["FOOTS"], NS["R"], NS["K"], NS["snr"], NS["SN"], NS["W"], NS["sq"]
KPC, incl, Draws, obs_median, gen_logg, ref_logg = NS["KPC"], NS["incl"], NS["Draws"], NS["obs_median"], NS["gen_logg"], NS["ref_logg"]
NREP = NS["NREP"]

def simulate(dl, cor, model, D):
    s, epsd, sm, sW, det, beta, edd = cor
    lg_gen = gen_logg(model, edd); lg_ref = ref_logg(model, edd)
    V = np.sqrt(10 ** lg_gen * R * KPC)[:, None] * 10 ** (dl / 2 + s * D.e1)
    sini = np.sqrt(1 - D.ci ** 2); qt = np.sqrt(D.ci ** 2 + 0.09 * sini ** 2)
    smv = (sq[:, None] if sm == "sq" else sm)
    ex = (1 - qt) + epsd * np.cos(2 * D.ph) + smv * D.e2; ey = epsd * np.sin(2 * D.ph) + smv * D.e3
    qo = np.clip(1 - np.hypot(ex, ey), 0.05, 1.0)
    sWv = (1.0 / snr[:, None]) if sW == "snr" else 0.0
    Wt = np.maximum(2 * V * sini / K / 1e3, 1.0); Wm = np.maximum(Wt * (1 + sWv * D.e4), 1.0)
    acc = np.ones_like(Wm, bool)
    if det == "peak": acc &= snr[:, None] * (W[:, None] / Wt) + D.e5 >= 4.0          # noise-free width decides
    elif det == "alfalfa": acc &= SN[:, None] * np.sqrt(W[:, None] / Wt) + D.e5 >= np.minimum(6.5, SN)[:, None]
    if beta > 0: acc &= D.u <= qt ** beta
    i_hat = incl(qo, 0.30); Vh = K * Wm / (2 * np.sin(np.radians(i_hat))) * 1e3
    res = np.log10(Vh * Vh / (R[:, None] * KPC)) - lg_ref[:, None]
    order = np.argsort(~acc, axis=1, kind="stable")[:, :NREP]
    return float(np.median(np.take_along_axis(res, order, 1), axis=0).mean()), int((acc.sum(1) < NREP).sum())

def solve(t, cor, model, D):
    lo, hi = -1.5, 0.6
    if not (simulate(lo, cor, model, D)[0] <= t <= simulate(hi, cor, model, D)[0]): return float("nan")
    while hi - lo > 0.002:
        m = 0.5 * (lo + hi)
        if simulate(m, cor, model, D)[0] < t: lo = m
        else: hi = m
    return 0.5 * (lo + hi)

GRID = dict(s=(0.025, 0.05, 0.10), epsd=(0.0, 0.05, 0.10), sm=(0.02, "sq"), sW=(0, "snr"),
            det=("none", "peak", "alfalfa"), beta=(0.0, 0.70, 1.12), edd=(False, True))
CENTRAL = (0.05, 0.05, 0.02, "snr", "peak", 0.0, True)
corners = [c for c in itertools.product(*GRID.values()) if c[4] != "none"]          # only detection corners change
out = {}; L = ["GPB1 post hoc: detection on the noise-free width (information only; no word changes)."]
for ft in FOOTS:
    t_ = {e: obs_median(ft, e) for e in (False, True)}
    res = [(c, solve(t_[c[6]], c, ft, Draws(20261210 + list(itertools.product(*GRID.values())).index(c)))) for c in corners]
    res = [r for r in res if np.isfinite(r[1])]
    best = max(res, key=lambda r: r[1]); cen = [r for r in res if r[0] == CENTRAL][0]
    lc = {lab: solve(obs_median("R1+NFW", c[6]), c, "R1+NFW", Draws(777)) for lab, c in (("central", cen[0]), ("best", best[0]))}
    out[ft] = dict(observed=t_[False], central=cen[1], best=best[1], best_corner=list(best[0]), lift=best[1] - t_[False], lcdm_R1NFW=lc)
    L.append(f"[{ft}] observed {t_[False]:+.4f}; central {cen[1]:+.4f}; best {best[1]:+.4f} at {best[0]} (lift {best[1]-t_[False]:+.3f}); "
             f"LCDM R1+NFW central {lc['central']:+.3f}, best {lc['best']:+.3f} (observed {obs_median('R1+NFW', False):+.3f})")
    print(L[-1], flush=True)
json.dump(out, open(os.path.join(HERE, "gpb1_posthoc.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, "gpb1_posthoc.out"), "w").write("\n".join(L) + "\n")
