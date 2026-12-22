#!/usr/bin/env python3
"""BRC4, after set-up G: T2 reads ALL matter in the ball, so neighbours count. How much of the simulated surroundings does it take to lose the lens rows? Soft halo edge, surroundings of isolated simulated galaxies (NWT31R, mean over many) inside the balls, times a factor. T2 alone (T1 moves these rows by a few).
nice -n 10 python3 -W ignore -B brc4_surround.py -> brc4_surround.out, .json. Added after question 3 was seen (DEPARTURES D10). Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from brc4_grade import *
P = Out("brc4_surround"); RES = {}
P("BRC4: surroundings inside the balls. KRR | Li. Lines 73.68, 30.58. 'dilute': a quarter of the lenses have four times the surroundings, the rest none (the law is not straight in M, so the mean over lenses is not the law of the mean). Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED\n\nSimulated surroundings over the halo's own mass M200, isolated as Li et al. / as KiDS, inside 0.5, 1, 2, 3 Mpc:"); x = np.array([500., 1000, 2000, 3000])
for lg in (9.8, 10.4, 10.9): M = float(m200(10 ** lg)); P(f"   lg M {lg}: " + " / ".join(str((L.env3(w, L.star(lg), x) / M).round(1).tolist()) for w in ("li", "kids")))
def both(f, o, ef):
    if ef == "dilute": a, b = pair(f, o, 0.), pair(f, o, 4.); return tuple(.75 * p + .25 * q for p, q in zip(a, b))
    return pair(f, o, ef)
memo = {}
def pair(f, o, ef):
    k = (f, None if o is None else o.sig, ef)
    if k not in memo: t = table(f, o, edge="soft"); memo[k] = (t, table(f, o, edge="soft", env="kids3", envf=ef) if ef else t, table(f, o, edge="soft", env="li3", envf=ef) if ef else t)
    return memo[k]
for f in FEET:
    for n, o in (("no law", None), ("sigma 0.02", Opt(sig=.02, t1=False)), ("sigma 0.03", Opt(sig=.03, t1=False)), ("sigma 0.05", Opt(t1=False))):
        r = []
        for ef in (0., .1, .25, .5, 1., "dilute"): t, tk, tl = both(f, o, ef); v = krr(t, f, t_lens=tk), li(tl); RES[f"{f}|{n}|{ef}"] = v; r.append(f"x {ef}: {v[0]:6.1f} | {v[1]:5.1f}{ok(v[1], 'li')}")
        P(f"[{f}] {n:10s} " + "   ".join(r))
P.end(RES)
