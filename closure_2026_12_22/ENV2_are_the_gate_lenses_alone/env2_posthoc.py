#!/usr/bin/env python3
"""ENV2, POST HOC, written after the split was read; sets no word. (a) are the lenses with NONE SEEN really in emptier places, or only where DESI measured fewer redshifts? (b) company less none seen, which needs no division, against what the mock expects; also only where DESI is most complete, and nearer than z 0.3.
nice -n 10 python3 -B env2_posthoc.py -> env2_posthoc.out, .json. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from env2_stack import *
import env2_sim as SIM
from scipy.spatial import cKDTree
P = Out("env2_posthoc"); P(__doc__.split("\n")[0]); F = load("flags"); p = pool(); c = load("comp"); cl = np.full(len(p["ra"]), np.nan); cl[c["lrow"]] = c["cl"]; D = setup(); f = F["flag"][D["row"], 0]; al = np.ones(len(f), bool); w, wc = match(D, ~f, al)[0], match(D, f, al)[0]; q = np.flatnonzero(p["ok"] & (p["dec"] > -15)); T = cKDTree(unit(p["ra"][q], p["dec"][q])); X = unit(p["ra"][D["row"]], p["dec"][D["row"]]); RES = {}
for m in (1, 3): n = T.query_ball_point(X, 2 * np.sin(m / 120 * D2R), return_length=True) - 1; P(f"bright galaxies within {m} arcmin, any redshift, equal mass and redshift: none seen {np.average(n, weights=w):.2f}, company {np.average(n, weights=wc):.2f}")
n = T.query_ball_point(X, 2 * np.sin(3 / DA(D["zs"]) / 2), return_length=True) - 1; P(f"the same within 3 Mpc: none seen {np.average(n, weights=w):.1f}, company {np.average(n, weights=wc):.1f}"); k = cl[D["row"]]; P(f"completeness of redshifts within 3 Mpc over the mean: none seen {np.average(k, weights=w):.3f}, company {np.average(k, weights=wc):.3f}")
TD = SIM.term("comp")[0] - SIM.term("none")[0]
for nm, s in (("all lenses", al), ("completeness above the middle value", k > np.median(k)), ("real redshift below 0.3", D["zs"] < .3)):
    for t in (False, True):
        E = setup(ipw=t); A, B = match(E, s & ~f, s), match(E, s & f, s); a, b = sums(E, A[0]), sums(E, B[0]); cc = 1 / prof(sums(E, A[1]))[1] ** 2; d = ranges(prof(b)[0] - prof(a)[0], cc); e = half(ranges(draws(b) - draws(a), cc)); x = ranges(TD, cc); RES[f"{nm}|{t}"] = [d, e, x]
        P(f"company less none seen, {nm}{', weighted' if t else ''} ({int((A[0] > 0).sum()):,} none seen): " + " | ".join(f"{u:+.2f} +- {v:.2f} (mock {y:+.2f})" for u, v, y in zip(d, e, x)))
P.save(RES)
