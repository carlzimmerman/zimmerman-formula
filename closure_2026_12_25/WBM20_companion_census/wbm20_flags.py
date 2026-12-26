"""WBM20 step 6: how often Gaia itself marks a star of a wide pair as disturbed (RUWE), double (two peaks in its images) or solved as two stars, by distance; all 57,249 pairs, nothing vetted. No speed.
argv: count
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from wbm20_fit import *
from astropy.io import fits
NSS = REPO / "real_research" / "data" / "widebinaries" / "dr4_extract" / "nss_ids"; DE = np.array([0, 60, 100, 150, 200, 250, 350, 500.])


def listed(ids):
    """is the star in one of Gaia DR4's lists of solved or suspected two-star systems"""
    o = {}
    for f in sorted(NSS.glob("*.fits")): t = fits.getdata(f, 1); n = [c for c in t.names if "source_id" in c.lower()][0]; o[f.stem.replace("_ids", "").replace("nss_", "")] = np.isin(ids, np.asarray(t[n]).astype(np.int64))
    return o


def stars():
    """one row per star of each pair: distance, separation, mass, absolute and seen brightness, RUWE, double-image percentage, any solved or suspected orbit, angle and brightness difference of its resolved companion"""
    D, C = load(); D, T, DG = once(D, C); r = lambda a: np.stack([D[a + "1"], D[a + "2"]], 1).ravel(); d = np.repeat(D["d"], 2); L = listed(r("id")); return dict(d=d, s=np.repeat(D["s"], 2), th=np.repeat(D["th"], 2), m=r("M"), G=r("G").astype(float), MG=r("G") - 5 * np.log10(d / 10), ruwe=r("ruwe").astype(float), ipd=r("ipd_frac_multi_peak").astype(float), snr=np.repeat(D["snr"], 2), nss=np.any(list(L.values()), 0), T=T.ravel(), DG=DG.ravel()), L


if __name__ == "__main__":
    S, L = stars(); n = len(S["d"]); print("stars", n, "| lists", {k: int(v.sum()) for k, v in L.items()}); alone = ~(S["T"] < 2.5); print("no companion of its own seen within 2.5 arcsec:", alone.sum())
    q = np.quantile(S["ruwe"], [.01, .16, .5, .84, .95]); print("RUWE quantiles", q.round(3)); print("shares among stars with no companion seen within 2.5 arcsec, by distance:  n | RUWE > 1.1 1.2 1.4 2 4 | two peaks > 2 10 40 per cent | solved | any of RUWE > 1.4, peaks > 2 | peaks > 2 with RUWE < 1.4 | solved with neither")
    for nm, sel in (("all", alone), ("G < 13", alone & (S["G"] < 13)), ("13-15", alone & (S["G"] >= 13) & (S["G"] < 15)), ("15-17", alone & (S["G"] >= 15))):
        print(nm)
        for a, b in zip(DE[:-1], DE[1:]):
            k = sel & (S["d"] >= a) & (S["d"] < b); r, p, s = S["ruwe"][k], S["ipd"][k], S["nss"][k]; m = lambda x: "%.4f" % x.mean(); print("  %3d-%3d %6d |" % (a, b, k.sum()), *[m(r > x) for x in (1.1, 1.2, 1.4, 2, 4)], "|", *[m(p > x) for x in (2, 10, 40)], "|", m(s), "|", m((r > 1.4) | (p > 2)), "|", m((p > 2) & (r < 1.4)), "|", m(s & (p <= 2) & (r < 1.4)))
