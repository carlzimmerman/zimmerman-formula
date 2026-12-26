"""WBM22 step 2b: the DR3 numbers of our stars by place, from the DR3 wide-pair catalogue on this computer (El-Badry, Rix & Heintz 2021). Nothing is sent.
A DR3 star is the same star if it lies within 1 arcsec after proper motion and within 1 mag (the rule of the frozen page). Also done for WBM20's clean stars, to see how often a number changes when Gaia saw nothing odd.
Writes _external_data/wbm22/old_numbers.json. Information only; adopts nothing; no gate word moves."""
from wbm22_lib import *
from astropy.io import fits
import gzip
from astropy.coordinates import SkyCoord
import astropy.units as u
sys.path.insert(0, str(REPO / "closure_2026_12_24" / "WBM8_blind_rebuild")); import wbm8_data as D


def catalogue():
    """the seven columns we need, read in pieces of 100,000 pairs (the whole table is 1.8 GB)"""
    F = OUT / "eb21_small.npz"; K = ("source_id", "dr2_source_id", "ra", "dec", "pmra", "pmdec", "phot_g_mean_mag")
    if not F.exists():
        g = gzip.open(REPO / "real_research/data/widebinaries/all_columns_catalog.fits.gz"); fits.Header.fromfile(g); h = fits.Header.fromfile(g); w, n = h["NAXIS1"], h["NAXIS2"]; at, off = {}, 0
        for k in range(1, h["TFIELDS"] + 1): f = h["TFORM%d" % k].strip(); r, c = int(f[:-1] or 1), f[-1]; at[h["TTYPE%d" % k].strip()] = (off, c); off += r * {"L": 1, "B": 1, "A": 1, "I": 2, "J": 4, "K": 8, "E": 4, "D": 8}[c]
        assert off == w; dt = np.dtype(dict(names=[k + e for k in K for e in "12"], formats=[{"K": ">i8", "D": ">f8", "E": ">f4", "J": ">i4"}[at[k + e][1]] for k in K for e in "12"], offsets=[at[k + e][0] for k in K for e in "12"], itemsize=w)); P = {k: [] for k in K}
        for j in range(0, n, 100000):
            t = np.frombuffer(g.read(w * min(100000, n - j)), dtype=dt)
            for k in K: P[k] += [t[k + e].astype("i8" if "id" in k else "f8") for e in "12"]
        P = {k: np.concatenate(v) for k, v in P.items()}; _, i = np.unique(P["source_id"], return_index=True); np.savez(F, **{k: v[i] for k, v in P.items()})
    return dict(np.load(F))


def find(ra, dec, pmra, pmdec, g, B, p):
    """index in B of the same star, -1 if there is none; places of B are carried from 2016.0 to 2017.5 with B's own motion"""
    i, j, s, _ = p.search_around_sky(SkyCoord(ra, dec, unit="deg"), 1 * u.arcsec); o = np.full(len(ra), -1); best = np.full(len(ra), 9.)
    for a, b, x in zip(i, j, s.arcsec):
        if abs(B["phot_g_mean_mag"][b] - g[a]) < 1 and x < best[a]: best[a] = x; o[a] = b
    return o, best


if __name__ == "__main__":
    B = catalogue(); c = np.cos(np.radians(B["dec"])); p = SkyCoord(B["ra"] + 1.5 * B["pmra"] / 3.6e6 / c, B["dec"] + 1.5 * B["pmdec"] / 3.6e6, unit="deg"); print("DR3 stars in wide pairs", len(c))
    C = stars(); o, s = find(C["ra"], C["dec"], C["pmra"], C["pmdec"], C["phot_g_mean_mag"], B, p); m = o >= 0
    N = json.load(open(OUT / "numbers_dr3.json")); viz = np.array([bool(N.get(str(i))) for i in C["id"]]); same = m & (B["source_id"][o] == C["id"])
    print("of the 338: in the DR3 list %d | same number %d | another number %d | distance between the places, middle %.3f arcsec" % (m.sum(), same.sum(), (m & ~same).sum(), np.median(s[m])))
    print("VizieR found the number: %d; of those the list says same %d, another %d | not found by VizieR: same %d, another %d, not in the list %d" % (viz.sum(), (viz & same).sum(), (viz & m & ~same).sum(), (~viz & same).sum(), (~viz & m & ~same).sum(), (~viz & ~m).sum()))
    A = np.load(D.SIDE / "stage_A.npz"); z = np.load(REPO / "_external_data/wbm20/graded_stars.npz"); k = np.random.default_rng(22).choice(np.flatnonzero(z["grade"] == 0), 20000, replace=False); q = z["id"][k]; O = np.argsort(A["source_id"]); i = O[np.searchsorted(A["source_id"][O], q)]; assert (A["source_id"][i] == q).all()
    f = lambda n: np.nan_to_num(A[n][i].astype(float)); o2, _ = find(f("ra"), f("dec"), f("pmra"), f("pmdec"), z["G"][k], B, p); m2 = o2 >= 0
    print("20,000 clean stars: in the DR3 list %d, same number %.1f per cent" % (m2.sum(), 100 * (B["source_id"][o2[m2]] == q[m2]).mean()))
    json.dump({str(a): [str(B["source_id"][b]), str(B["dr2_source_id"][b])] for a, b in zip(C["id"], o) if b >= 0}, open(OUT / "old_numbers.json", "w"))
