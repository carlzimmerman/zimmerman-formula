#!/usr/bin/env python3
"""DSC2, after the fact: how the frozen numbers hang on choices of ours. Labelled as such; changes no word.
  python3 -B dsc2_after.py halos | choices | free
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys, os, json; sys.dont_write_bytecode = True
import dsc2 as X, numpy as np
D, P = X.D, X.P; S = P.Out(); FAIR = X.FAIR
def line(t, a, models=FAIR, **k): L = X.Fit(t, "law", a, **k)(t["v"])["c2"]; return L, {m: X.Fit(t, m, a, **k)(t["v"])["c2"] - L for m in models}
def say(lab, t, **k):
    for ft, a in P.A0.items(): L, g = line(t, a, **k); S(f"  [{ft:9s}] {lab:44s} law chi2 {L:5.1f}; law ahead of " + " ".join(f"{m} {v:+.1f}" for m, v in g.items()))
def meanmass(rel, sc):
    lm, n = D.counts(); ln = np.interp(D.LG, lm, np.log(np.maximum(n, 1e-300))); x = np.linspace(5.5, 12.2, 336); W = np.exp(ln[None, :] - 0.5 * ((x[:, None] - rel[None, :]) / sc) ** 2); return x, np.log10((W @ 10 ** D.LG) / W.sum(1))
SI = 9.3603e-11 / P.A0["canonical"]; c = sys.argv[1]; t = X.table()
if c == "halos":
    S("halo mass at given star mass: mean of the log mass (as run) or log of the mean mass (the rules allow both)"); say("mean of the log (as run)", t); keep = dict(D.TAB)
    for m, s in (("moster", .15), ("behroozi", .218)): D.TAB[m] = meanmass(D.Q.SH[m], s)
    k = D.TAB["moster"][0] < D._x[0]; D.TAB["lensing"] = (np.concatenate([D.TAB["moster"][0][k], D._x]), np.concatenate([D.TAB["moster"][1][k], D._y])); say("log of the mean mass", t); D.TAB.update(keep)
elif c == "choices":
    for f in (0.004, 0.015): X.FLOOR = f; say(f"0.008 for what is not modelled -> {f}", t)
    X.FLOOR = 0.008
    for e in (0.06, 0.16): X.EMS = e; say(f"error of star masses 0.12 -> {e}", t)
    X.EMS = 0.12
    mb = np.log10(10 ** t["ms"] + 10 ** t["mg"])
    k = (mb > 9) & (mb < 11.25); say("without the steps below 10^9 and above 10^11.25", {a: b[k] for a, b in t.items()})
    for e in (0.08, 0.10, 0.14): X.EMS = e; say(f"error of star masses 0.12 -> {e}", t)
    X.EMS = 0.12
elif c == "free":
    S("a0 free, common errors as frozen: chi2 of the law, a0 in m/s^2"); a = P.A0["canonical"]; r = [(f, X.Fit(t, "law", a * f)(t["v"])["c2"]) for f in (0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.21, 1.5)]; S("  " + "; ".join(f"{a * f * SI:.2e}: {v:.1f}" for f, v in r)); L = X.Fit(t, "law", a); y = t["v"] - L.f; S(f"  law as it stands, no common error used: the discs turn {100 * (10 ** np.median(y) - 1):+.1f} per cent against the canonical forecast; a0 that would remove the median: {a * SI * 10 ** (4 * np.median(y)):.2e} m/s^2 in the deep limit")
    S("star scale, gas, distance, width rule fixed at their middle values (only chance and the 0.008): chi2"); 
    for ft, a in P.A0.items():
        o = {}
        for m in ("law",) + FAIR: F = X.Fit(t, m, a); q = F(t["v"]); o[m] = float((q["m"] ** 2 / q["e"] ** 2).sum())
        S(f"  [{ft:9s}] " + " ".join(f"{m} {v:.0f}" for m, v in o.items()))
open(os.path.join(X.HERE, f"dsc2_after_{c}.out"), "w").write("\n".join(S.L) + "\nAfter the fact. Adopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
