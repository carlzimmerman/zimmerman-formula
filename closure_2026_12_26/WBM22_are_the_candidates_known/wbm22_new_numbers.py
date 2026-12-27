"""WBM22 extra: is a changed Gaia number itself a sign of a companion? Share of WBM20's graded stars whose DR3 number (by place, local list) differs from the DR4 number, by grade, and for clean stars by brightness and distance.
Nothing is sent. Counted after the fact, information only; adopts nothing; no gate word moves."""
import wbm22_old_numbers as W
from wbm22_lib import *
from astropy.coordinates import SkyCoord
B = W.catalogue(); c = np.cos(np.radians(B["dec"])); p = SkyCoord(B["ra"] + 1.5 * B["pmra"] / 3.6e6 / c, B["dec"] + 1.5 * B["pmdec"] / 3.6e6, unit="deg")
A = np.load(W.D.SIDE / "stage_A.npz"); z = dict(np.load(REPO / "_external_data/wbm20/graded_stars.npz")); print({k: v.shape for k, v in z.items()}); O = np.argsort(A["source_id"]); i = O[np.searchsorted(A["source_id"][O], z["id"])]; assert (A["source_id"][i] == z["id"]).all()
f = lambda n: np.nan_to_num(A[n][i].astype(float)); o, s = W.find(f("ra"), f("dec"), f("pmra"), f("pmdec"), z["G"], B, p); m = o >= 0; new = m & (B["source_id"][o] != z["id"])
for g, n in ((0, "clean"), (1, "weak"), (2, "strong"), (3, "confirmed")):
    k = z["grade"] == g; print("%-10s stars %6d | in the DR3 list %6d (%.0f %%) | new number %5d = %.2f %%" % (n, k.sum(), (k & m).sum(), 100 * m[k].mean(), (k & new).sum(), 100 * new[k & m].mean()))
k = (z["grade"] == 0) & m
for a, b in ((0, 8), (8, 11), (11, 13), (13, 15), (15, 17), (17, 21)): q = k & (z["G"] >= a) & (z["G"] < b); print("  clean, G %2d to %2d: %6d, new number %.2f %%" % (a, b, q.sum(), 100 * new[q].mean() if q.any() else 0))
np.savez(OUT / "new_numbers.npz", id=z["id"], found=m, new=new)
# the 1,121 clean stars with a new number against clean stars of the same brightness and distance that kept theirs: are the faint ends of the signs higher too?
rng = np.random.default_rng(5); n = np.flatnonzero(k & new); q = np.flatnonzero(k & ~new); key = lambda x: (np.round(z["G"][x] / .25)).astype(int) * 1000 + np.round(np.log(z["d"][x]) / .15).astype(int); kq = key(q); o2 = np.argsort(kq); kq = kq[o2]; q = q[o2]; pick = []
for x, y in zip(n, key(n)):
    a, b = np.searchsorted(kq, [y, y + 1]); pick += rng.choice(q[a:b], min(10, b - a), replace=False).tolist() if b > a else []
pick = np.array(pick); print("clean with a new number %d, beside them %d that kept it" % (len(n), len(pick)))
for nm, v, t in (("RUWE", z["ruwe"], 1.2), ("two peaks, per cent of images", z["peaks"], 1.5)): print("  %-30s middle %.3f against %.3f | above %.1f: %.1f %% against %.1f %%" % (nm, np.nanmedian(v[n]), np.nanmedian(v[pick]), t, 100 * (v[n] > t).mean(), 100 * (v[pick] > t).mean()))
