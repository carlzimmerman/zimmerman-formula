"""WBM24, after the count: why are so few controls in the census list? For each wide star of a control: is it in our star table at all, how bright, is its partner there, does the pair fail as a pair? After the fact; changes no word."""
import sys; sys.argv = ["x", "why"]
from wbm24_count import *
from astropy.coordinates import SkyCoord
import astropy.units as u
sys.path.insert(0, str(REPO / "closure_2026_12_24/WBM8_blind_rebuild")); import wbm8_data as D; A = np.load(D.SIDE / "stage_A.npz"); f = lambda k: np.nan_to_num(A[k].astype(float)); S = SkyCoord(f("ra") - 17.5 * f("pmra") / 3.6e6 / np.cos(np.radians(f("dec"))), f("dec") - 17.5 * f("pmdec") / 3.6e6, unit="deg"); G = f("phot_g_mean_mag"); plx = f("parallax"); R = systems(); print("star table: %d stars, G %.1f to %.1f, parallax from %.2f" % (len(G), *np.percentile(G, [.01, 99.99]), plx.min()))
for cls in ("control", "tight"):
    q = [r for r in R if r["cls"] == cls]; T = []
    for w in (0, 1): i, s, _ = SkyCoord([r["ra"][w] for r in q], [r["dec"][w] for r in q], unit="deg").match_to_catalog_sky(S); T.append((s.arcsec < 3, i))
    a, b = T[0][0], T[1][0]; V = np.array([r["V"] for r in q]); d = np.array([r["d"] for r in q]); print("%-8s %3d | our star in the table %3d, its partner %3d, both %3d" % (cls, len(q), a.sum(), b.sum(), (a & b).sum()), "| both, by V under 7, 7-9, 9-11, over 11:", ["%d/%d" % ((a & b)[(V >= x) & (V < y)].sum(), ((V >= x) & (V < y)).sum()) for x, y in ((0, 7), (7, 9), (9, 11), (11, 99))], "| over 11 au scale: absolute V of those missing, middle %.1f, of those there %.1f" % (np.nanmedian((V - 5 * np.log10(d / 10))[~a]), np.nanmedian((V - 5 * np.log10(d / 10))[a])))

print("\nof those with both stars in the table: which rule of the pair finder (wbm20_find.py) takes them out, one after the other")
LIM = .44428
for cls in ("control", "tight", "test"):
    q = [r for r in R if r["cls"] == cls]; T = [SkyCoord([r["ra"][w] for r in q], [r["dec"][w] for r in q], unit="deg").match_to_catalog_sky(S) for w in (0, 1)]; k = (T[0][1].arcsec < 3) & (T[1][1].arcsec < 3) & (T[0][0] != T[1][0]); i, j = T[0][0][k], T[1][0][k]; n = k.sum(); e, em = f("parallax_error"), np.hypot(f("pmra_error"), f("pmdec_error")) / 2 ** .5; pm = (plx[i] / e[i] ** 2 + plx[j] / e[j] ** 2) / (e[i] ** -2 + e[j] ** -2); th = S[i].separation(S[j]).arcsec
    dp = abs(plx[i] - plx[j]) / np.hypot(e[i], e[j]); dv = np.hypot(f("pmra")[i] - f("pmra")[j], f("pmdec")[i] - f("pmdec")[j]); lim = LIM * pm ** 1.5 * th ** -.5; rules = [("both brighter than G 17", (G[i] < 17) & (G[j] < 17)), ("parallax over 25 errors", (plx[i] > 25 * e[i]) & (plx[j] > 25 * e[j])), ("over 15 degrees from the plane", abs(f("b")[i]) > 15), ("2 to 30 thousand au", (th > 2 * pm) & (th < 30 * pm)), ("parallaxes agree within 3 errors", dp < np.where(th < 4, 6, 3)), ("motions of a bound pair", dv < lim + 2 * np.hypot(em[i], em[j]))]; on = np.ones(n, bool); print("%-8s start %3d" % (cls, n), end="")
    for t, x in rules: print(" | %s: alone %.0f %%, left %d" % (t, 100 * x.mean(), (on & x).sum()), end=""); on &= x
    rw = f("ruwe"); print("\n         RUWE of our star, middle %.2f; parallax gap in errors, middle %.1f; motion gap over the bound limit, middle %.2f" % (np.median(rw[i]), np.median(dp), np.median(dv / lim)))
