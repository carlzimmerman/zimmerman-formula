"""CIR1, attacks on the reading, made after it; no vote. python3 -B cir1_attack.py A|B|Z
A: could the new pairs miss a real circling that SDSS's brighter companions show? B: where does claim B's share come from, and does the big galaxy itself move? Z: how well do two surveys agree on the redshift of the same galaxy, and does it matter for B who measured?"""
from cir1 import *
from math import asin, pi, sin
w = sys.argv[1]; f = lambda T, k, s: "%.3f +- %.3f (%d of %d)" % (*share(T[:, 0], T[:, 5 if w == "A" else 6], s, k)[:2], s[k].sum(), k.sum())
if w == "A":
    L = list_a(); T = table_a("claim"); W = table_a("wide"); m = np.where(np.isfinite(L["m"]), L["m"], 0)
    for nm, X_ in (("claim's rules", T), ("wide rules", W)):
        hit = X_[:, 2] < 0; a, b = m[X_[:, 6].astype(int)], m[X_[:, 7].astype(int)]; lo = np.minimum(a, b); new = X_[:, 4] == 0; k = X_[:, 1] < 8; dv = lambda c: np.abs((L["cz"][X_[:, c].astype(int)] - L["cz"][X_[:, 0].astype(int)]) / (1 + L["cz"][X_[:, 0].astype(int)] / C)); sl = np.minimum(dv(6), dv(7))
        print(nm, "within 8 degrees, against: all", f(X_, k, hit), "| both companions above 10^9.0", f(X_, k & (lo > 9), hit), "| new, both above 10^9.0", f(X_, k & new & (lo > 9), hit), "| new, both above 10^9.5", f(X_, k & new & (lo > 9.5), hit), "| new, both faster than 70 km/s", f(X_, k & new & (sl > 70), hit))
        n = (X_[:, 5] >= 0); s = np.isin(L["src"][X_[:, 0].astype(int)], (0, 1)) & np.isin(L["src"][X_[:, 6].astype(int)], (0, 1)) & np.isin(L["src"][X_[:, 7].astype(int)], (0, 1)); print("   all three redshifts from DESI", f(X_, k & s, hit), "| none new from SDSS's own later plates, i.e. new with a DESI redshift", f(X_, k & new & ~(~s & new), hit))
elif w == "Z":
    import pandas as pd
    Q = list_b(); u, z, m = Q["u"], Q["z"], Q["m"]; q3 = np.concatenate([pd.read_csv(p, comment="#", usecols=["ra", "dec", "z"]).values for p in sorted(glob.glob(os.path.join(X, "lam1_sdss_specobj_2026_11_03", "*.csv")))]); q3 = q3[q3[:, 2] > .0005]
    d, i = cKDTree(xyz(q3[:, 0], q3[:, 1])).query(u, distance_upper_bound=2 / 206265); k = np.isfinite(d) & Q["desi"] & (z < .15); dz = (z[k] - q3[i[k], 2]) * C / (1 + z[k]); g = np.abs(dz) < 300; st = lambda a: "middle %+.1f, scatter %.1f km/s (%d)" % (np.median(a), 1.4826 * np.median(np.abs(a - np.median(a))), len(a))
    print("same galaxy, DESI less SDSS:", st(dz[g]), "| further apart than 300 km/s: %.4f" % (1 - g.mean()), "|", " | ".join("star mass %g to %g: %s" % (a, b, st(dz[g & (m[k] > a) & (m[k] < b)])) for a, b in ((9, 10), (10, 10.5), (10.5, 11), (11, 11.5))))
    D, T, R_ = DA(z), cKDTree(u), []
    for i in np.where((m > 11) & (m < 11.5) & (z > .01) & (z < .15))[0]:
        l = np.array(T.query_ball_point(u[i], 2 * np.sin(1 / D[i] / 2))); l = l[l != i]; dv = (z[l] - z[i]) * C / (1 + z[i]); q = np.abs(dv) < 1000; l, dv = l[q], dv[q]
        if len(l) < 2: continue
        x = offsets(u, i, l, D[i]); s = pick_b(m[i], m[l], x, np.hypot(*x.T), dv, RB)
        if s is not None: a, b = int(s[0, 0]), int(s[0, 1]); R_.append((s[0, 2], dv[a] * dv[b] > 0, Q["desi"][i], Q["desi"][l[a]] and Q["desi"][l[b]]))
    R_ = np.array(R_, float); f2 = lambda k: "%.3f +- %.3f (%d)" % (R_[k, 1].mean(), np.sqrt(R_[k, 1].mean() * (1 - R_[k, 1].mean()) / k.sum()), k.sum())
    for n, h in (("within 90", R_[:, 0] < 90), ("beyond 90", R_[:, 0] >= 90)): print("claim B, all systems, same way %s: all three from DESI" % n, f2(h & (R_[:, 2] == 1) & (R_[:, 3] == 1)), "| big galaxy from SDSS", f2(h & (R_[:, 2] == 0)), "| big galaxy from DESI, a companion from SDSS", f2(h & (R_[:, 2] == 1) & (R_[:, 3] == 0)))
else:
    Q = list_b(); T = table_b(Q); new = T[:, 5] == 0; hit = T[:, 2] * T[:, 3] > 0; a = T[:, 1]
    print("same way by angle, new:", " | ".join("%d-%d %s" % (lo, lo + 30, f(T, new & (a >= lo) & (a < lo + 30), hit)) for lo in range(0, 180, 30)))
    F = json.load(open("cir1_forecast.json"))
    def own(P): r = sin(pi * (P - .5)); return (r / (1 - r)) ** .5
    v, e, n = share(T[:, 0], T[:, 6], hit, new & (a >= 60) & (a < 120)); print("the big galaxy's own motion over that of its companions, from the share at right angles: real sky %.2f (%.2f to %.2f) | simulated skies" % (own(v), own(v - e), own(v + e)), {k: round(own(F["B main %s" % k]["60-120"][0]), 2) for k in ("um", "tng", "tng2")})
    T2 = table_b(Q, zr=(.15, .20)); T3 = np.vstack([T[new], T2]); h3 = T3[:, 2] * T3[:, 3] > 0; print("all new systems to z 0.20: within 90", f(T3, T3[:, 1] < 90, h3), "| 60-120", f(T3, (T3[:, 1] > 60) & (T3[:, 1] < 120), h3), "| beyond 90", f(T3, T3[:, 1] >= 90, h3))
    TD = table_b(Q, desi=True, zr=(.01, .20)); hd = TD[:, 2] * TD[:, 3] > 0; print("DESI's own redshifts only, to z 0.20: within 90", f(TD, TD[:, 1] < 90, hd)); 
    # known answer for the power: the claim's own strength planted in the new systems
    r = np.random.default_rng(2); g = [np.mean(r.uniform(size=int((new & (a < 90)).sum())) < .649) for _ in range(2000)]; print("if the claim's 0.649 were true, these %d pairs would give 0.592 or less in %.5f of cases" % ((new & (a < 90)).sum(), np.mean(np.array(g) <= .592)))
print(END)
