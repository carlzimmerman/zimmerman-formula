"""SMD1, after the fact, not counted: who carries the slope, a resampled error, gas pressure, and the slope against each number the discs could hide it in.
nice python3 -W ignore -B smd1_after.py      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, sys, csv; sys.dont_write_bytecode = True; sys.argv = sys.argv[:1]; H = os.environ.get("SMD1", os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, H)
import numpy as np, smd1 as S; L10 = np.log10
D = S.load(); Q = {r["name"]: r for r in csv.DictReader(open(os.path.join(S.REPO, "_external_data", "smd1", "speeds.csv")))}; D["V"] = np.array([float(Q[n]["V"]) for n in D["name"]]); D["eV"] = np.array([float(Q[n]["eV"]) for n in D["name"]]); rng = np.random.default_rng(7)
for f in S.FOOT:
    for lab, k in S.samples(D).items():
        E = S.cut(D, k); n = k.sum(); y = L10(E["V"]) - S.base(E, f); g = lambda E, y, i: S.fit(S.cut(E, i), y[i], np.maximum(E["V"][i], 5), f)[0]; al = np.arange(n); b = g(E, y, al); bs = [g(E, y, rng.integers(0, n, n)) for _ in range(400)]; jk = np.array([g(E, y, np.delete(al, i)) for i in range(n)]); o = np.argsort(jk); print("[%s] %s: slope %+.3f, resampled error %.3f; left out one at a time: %+.3f to %+.3f" % (f, lab, b, np.std(bs), jk.min(), jk.max()))
        if f == "canonical":
            t = np.argsort(-abs(jk - b))[:7]; print("   carry most:", "; ".join("%s %s (log m %.2f, gas share %+.2f, tilt %.0f, miss %+.3f, without it %+.3f)" % (E["set"][i], E["name"][i][-14:], E["log_m"][i], E["x"][i], E["inc"][i], y[i], jk[i]) for i in t)); t5 = np.argsort(jk)[::-1][:5]; print("   without the five that pull it down most: %+.3f; without the three furthest off on either side: %+.3f" % (g(E, y, np.setdiff1d(al, t5)), g(E, y, np.setdiff1d(al, np.r_[np.argsort(y)[:3], np.argsort(y)[-3:]]))))
        # pressure: the gas's random motion, 8 km/s, holds up part of the disc; not taken off for WALLABY and WHISP
        W = np.isin(E["set"], ["W", "S"]); 
        for s in (8., 11.): V2 = np.where(W, np.sqrt(E["V"] ** 2 + 3 * s * s), E["V"]); print("   gas pressure %2.0f km/s taken in (W, S): %+.3f" % (s, g(dict(E, V=V2), L10(V2) - S.base(E, f), al)))
        if f == "canonical":
            for nm, v in (("last ring, disc lengths", L10(E["r_last"] / E["Rd"])), ("log tilt term", L10(np.sin(np.radians(E["inc"])))), ("log distance", L10(E["D"])), ("log last ring in kpc", L10(E["r_last"]))):
                gr = np.array([S.GROUP[s] for s in E["set"]]); A = np.stack([(gr == q).astype(float) for q in np.unique(gr)] + [E["log_m"] - 9.3, E["x"] - .4, v - v.mean()], 1); w = np.ones(n)
                for _ in range(30): c = np.linalg.lstsq(A * w[:, None] ** .5, y * w ** .5, rcond=None)[0]; u = y - A @ c; w = 1 / np.maximum(1, abs(u) / (1.5 * 1.48 * np.median(abs(u))))
                print("   with %-24s held: gas share %+.3f, its own slope %+.3f" % (nm, c[-2], c[-1]))
            for a in np.unique(E["set"]):
                i = np.where(E["set"] == a)[0]
                if len(i) > 9: print("   %s alone, %d discs: %+.3f; resampled %.3f" % (a, len(i), g(E, y, i), np.std([g(E, y, rng.choice(i, len(i))) for _ in range(200)])))
            h = E["x"] - np.polyval(np.polyfit(E["log_m"], E["x"], 1), E["log_m"]); q = np.argsort(h); print("   middle miss, from least to most gas for the mass, in fours:", ["%+.3f (%d)" % (np.median(y[z]), len(z)) for z in np.array_split(q, 4)])
# a second scale for WALLABY's stars: infrared light (AllWISE W1) of the same discs, on SPARC's scale through the discs themselves only in shape, not in level
J = {r["wallaby_name"]: r for r in csv.DictReader(open(os.path.join(S.REPO, "..", "_external_data", "wallaby_dr2", "allwise_wallaby_dr2.csv")))}; W = np.where(D["set"] == "W")[0]; m = np.full(len(D["x"]), np.nan)
for i in W:
    r = J.get(D["name"][i]); v = [float(r[c]) for c in ("w1gmag", "w1mpro") if r and r[c] not in ("", "nan", "null")]
    if v and v[0] == v[0]: m[i] = L10(.5) + .4 * (3.24 - v[0]) + 2 * np.log10(D["D"][i] * 1e5)
d = m - D["log_ms"]; ok = np.isfinite(d); s = ok & (D["log_m"] < S.CUT); ext = ok & (D["log_m"] >= S.CUT); print("infrared less my star mass: large discs %+.3f, scatter %.3f (%d); small %+.3f, scatter %.3f (%d)" % (np.median(d[ext]), 1.48 * np.median(abs(d[ext] - np.median(d[ext]))), ext.sum(), np.median(d[s]), 1.48 * np.median(abs(d[s] - np.median(d[s]))), s.sum()))
h = D["x"][s] - np.polyval(np.polyfit(D["log_m"][s], D["x"][s], 1), D["log_m"][s]); print("   does the difference run with gas share in small discs? %+.2f per tenfold" % np.polyfit(h, np.clip(d[s] - np.median(d[s]), -.5, .5), 1)[0])
for lab in ("Q1", "Q2"):
    E = dict(D); z = np.where(ok, np.clip(d, -.6, .6) - np.median(d[ok]), 0.); E["v2_stars"] = D["v2_stars"] * 10 ** z; E["x"] = D["x"] - z; E["log_m"] = L10(10 ** (D["log_ms"] + z) + 10 ** D["log_mg"]); k = S.pick(D, hi=S.CUT if lab == "Q1" else 12.); F = S.cut(E, k); y = L10(F["V"]) - S.base(F, "canonical"); print("   %s with infrared star masses for WALLABY: slope %+.3f (mine %+.3f)" % (lab, S.fit(F, y, F["V"], "canonical")[0], (lambda G: S.fit(G, L10(G["V"]) - S.base(G, "canonical"), G["V"], "canonical")[0])(S.cut(D, k))))
