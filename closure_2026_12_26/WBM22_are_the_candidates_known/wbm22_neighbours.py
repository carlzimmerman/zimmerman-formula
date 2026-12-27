"""WBM22 extra: does another Gaia star stand so close that its light could make the sign (RUWE, double images) by itself? Neighbours within 5 arcsec in our Gaia DR4 table (stars with a measured distance only, so a lower limit), for the 338 and for WBM20's clean stars. All on this computer. -> neighbours.json"""
from wbm22_place import *
C = stars(); g = np.flatnonzero(G["grade"] == 0); g = np.random.default_rng(5).choice(g, 6000, replace=False); S = SkyCoord(np.nan_to_num(A["ra"]), np.nan_to_num(A["dec"]), unit="deg"); out = {}
def look(ids, save=False):
    i = index(ids); b, a, d, _ = S[i].search_around_sky(S, 5 * u.arcsec); d = d.arcsec; k = b != i[a]; a, b, d = a[k], b[k], d[k]; p = lambda c, x: A[c][x].astype(float)
    same = abs(p("parallax", i[a]) - p("parallax", b)) < 4 * np.hypot(p("parallax_error", i[a]), p("parallax_error", b)) + .05 * p("parallax", i[a]); dG = p("phot_g_mean_mag", b) - p("phot_g_mean_mag", i[a]); R = []
    for r in (1.5, 2.5, 5): m = (d < r) & (dG < 4); R.append((r, len(set(a[m & ~same])), len(set(a[m & same]))))
    if save: [out.setdefault(str(ids[x]), []).append([round(float(q), 2), round(float(z), 2), bool(s)]) for x, q, z, s in zip(a, d, dG, same)]
    return R
print("338: within r arcsec, less than 4 mag fainter: (r, at another distance, at the same distance)", look(C["id"], True)); print("clean, of 6,000:", look(G["id"][g])); json.dump(out, open(OUT / "neighbours.json", "w"))
