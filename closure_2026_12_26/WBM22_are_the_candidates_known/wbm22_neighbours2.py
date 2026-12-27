"""WBM22 extra, part 2: are the close neighbours at another distance really there by chance? (a) the number expected by chance, from the ring 5 to 15 arcsec around all stars of WBM20's sample; (b) how different the two distances and motions are. All on this computer; prints counts and medians, names no star."""
from wbm22_place import *
C = stars(); W = partner(); X = SkyCoord(np.nan_to_num(A["ra"]), np.nan_to_num(A["dec"]), unit="deg"); F = lambda c, x: np.nan_to_num(A[c][x].astype(float)); all_ = G["id"]; s = np.random.default_rng(6).choice(len(all_), 20000, replace=False)
def pairs(ids, r):
    i = index(ids); b, a, d, _ = X[i].search_around_sky(X, r * u.arcsec); d = d.arcsec; k = b != i[a]; a, b, d = a[k], b[k], d[k]; e = np.hypot(F("parallax_error", i[a]), F("parallax_error", b)); return a, b, d, F("parallax", b) - F("parallax", i[a]), e, F("phot_g_mean_mag", b) - F("phot_g_mean_mag", i[a]), F("parallax", i[a]), np.hypot(F("pmra", b) - F("pmra", i[a]), F("pmdec", b) - F("pmdec", i[a]))
a, b, d, dp, e, dG, p, dm = pairs(all_[s], 15); other = abs(dp) > 4 * e + .05 * p; k = other & (dG < 4) & (d > 5); n = k.sum() / (15 ** 2 - 5 ** 2) * 1.5 ** 2 * len(all_) / len(s); print("expected by chance within 1.5 arcsec of all %d stars: %.0f" % (len(all_), n))
a, b, d, dp, e, dG, p, dm = pairs(C["id"], 1.5); other = abs(dp) > 4 * e + .05 * p; m = dG < 4
for t, q in (("another distance", other & m), ("same distance", ~other & m)):
    r = np.sort((p + dp)[q] / p[q]); vesc = 1e3 * 2 * np.pi * np.sqrt(2 * 1.5 / np.maximum(d[q] / p[q] * 1e3, 1)) / (1e3 / p[q]); mo = dm[q] < 3 * vesc + 3
    print("%-17s %d | parallax of the neighbour over the star's: under 0.5 %d, 0.5 to 0.8 %d, 0.8 to 1.25 %d, 1.25 to 2 %d, over 2 %d | motions as in a bound pair %d | separation median %.2f, dG median %.1f" % (t, q.sum(), (r < .5).sum(), ((r >= .5) & (r < .8)).sum(), ((r >= .8) & (r < 1.25)).sum(), ((r >= 1.25) & (r < 2)).sum(), (r >= 2).sum(), mo.sum(), np.median(d[q]), np.median(dG[q])))
    ix = {str(C["id"][x]): bool(y) for x, y in zip(a[q], mo)}; json.dump(ix, open(OUT / ("near_%s.json" % t.split()[0]), "w"))
