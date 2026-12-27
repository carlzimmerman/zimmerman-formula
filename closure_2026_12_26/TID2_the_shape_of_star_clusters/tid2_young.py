"""TID2, a look after the reading (no vote): clusters younger than 100 million years. Has the tide had time? Are they flat in the middle as well, as clusters born flat or badly picked would be? Same measure, same lists.
python3 -B -W ignore tid2_young.py -> tid2_young.out, tid2_young.json"""
import json; from tid2_lib import *; import tid2_lib as T2; from tid2_ask import Join, SETS
OUT, J = [], {}; say = lambda s: (print(s, flush=True), OUT.append(s))
def sample():
    c, m = load(motions=False); m = m[m.rho < m.RJ]; n = m.groupby("id").size(); c["n"] = n.reindex(c.id).fillna(0).values.astype(int); c = c[c.n >= 20].sort_values("id").reset_index(drop=True); m = m[m.id.isin(c.id)]; av = np.nan_to_num(table()["AV50"][c.o.values], nan=.5); g = m.groupby("id").phot_g_mean_mag.quantile(.95).reindex(c.id).values; c["faint"] = np.clip(mass_of(g - 5 * np.log10(c.distance_50.values / 10) - .83 * av), .2, 1.2); c["sq"], c["Rgal"], c["zgal"] = squeeze(c.l.values, c.b.values, c.distance_50.values); c["f"] = [np.arctan2(e[1], e[0]) for e in (side(l, 0., D)[1] for l, D in zip(c.l, c.distance_50))]; return c, m
if __name__ == "__main__":
    c, m = sample(); O = places(c, m); n = c.n.values.astype(float); v = .5 * 1.25 / n; age = 10 ** (c.age.values - 6); H = radii(m); C2 = np.cos(2 * c.f.values)
    say("clusters with 20 or more listed stars inside the listed tidal radius, all ages: %d; younger than 100 million years: %d" % (len(c), (age < 100).sum()))
    R3 = lambda q: [mean(O[q, j], 2.5 / n[q], n=100) for j in (4, 5, 6)]
    for lo, hi in ((0, 10), (10, 20), (20, 40), (40, 60), (60, 100), (100, 200), (200, 500), (500, 5000)):
        q = (age >= lo) & (age < hi) & np.isfinite(O[:, 0]); a, e = mean(O[q, 0], v[q]); t, te = mean(O[q, 1], v[q]); d, de = mean(O[q, 0], v[q], np.stack([np.ones(q.sum()), C2[q]], 1)); r = R3(q); J.setdefault("by age", []).append([lo, hi, int(q.sum()), float(a[0]), float(e[0]), float(t[0]), float(te[0]), float(d[1]), float(de[1]), [[float(x[0][0]), float(x[1][0])] for x in r]])
        say("%4d to %4d million years, %4d clusters: mean Q %.3f +- %.3f, tilt %+.3f +- %.3f, change with direction %+.3f +- %.3f; rings %s; half-star radius %.2f, squeeze %.2f" % (lo, hi, q.sum(), a[0], e[0], t[0], te[0], d[1], de[1], " ".join("%.3f+-%.3f" % (x[0][0], x[1][0]) for x in r), np.median([np.median(H[i]) for i in c.id[q]]), np.median(c.sq[q])))
    # what Newton asks of round-born clusters at these ages: a few views of the made-up clusters, matched on nothing but age, by size
    F = np.radians(np.arange(0, 180, 30))
    for d in (.0342, .1):
        L = Join(SETS["newton"], dens=d, tmin=15.); 
        for lo, hi in ((15, 30), (30, 50), (50, 90), (100, 200), (200, 500)):
            k = np.flatnonzero((L.t >= lo) & (L.t < hi) & (L.M > 60)); h = L.half(.45)
            for a, b in ((.1, .2), (.2, .3), (.3, .45)):
                j = k[(h[k] >= a) & (h[k] < b)]
                if len(j) < 8: continue
                s = np.array([np.nanmean([shape(L.X[i][w][:, 0] * np.cos(f) + L.X[i][w][:, 1] * np.sin(f), L.X[i][w][:, 2], mid=False) for f in F], 0) for i in j[:80] for w in (L.m[i] > .45,)]); J.setdefault("asked", []).append([d, lo, hi, a, b, len(j), float(s[:, 0].mean()), float(s[:, 0].std() / len(s) ** .5)]); say("asked of clusters born round, disc %.3f, age %d to %d, size %.1f to %.1f tidal radii: Q %.3f +- %.3f (%d)" % (d, lo, hi, a, b, s[:, 0].mean(), s[:, 0].std() / len(s) ** .5, len(j)))
    open(os.path.join(HERE, "tid2_young.out"), "w").write("\n".join(OUT) + "\n"); json.dump(J, open(os.path.join(HERE, "tid2_young.json"), "w"), indent=1)
