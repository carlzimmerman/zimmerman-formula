"""WBM22: El-Badry, Rix & Heintz 2021 (the table VizieR cut off) from the full copy on this computer: every pair that one of our stars is in, with its separation. Nothing is sent. -> eb21_pairs.json: star -> [separation in arcsec, au]"""
from wbm22_lib import *
from astropy.io import fits
import gzip
o = json.load(open(OUT / "old_numbers.json")); back = {int(v[0]): s for s, v in o.items()}; w0 = np.array(sorted(back)); g = gzip.open(REPO / "real_research/data/widebinaries/all_columns_catalog.fits.gz"); fits.Header.fromfile(g); h = fits.Header.fromfile(g); w, n = h["NAXIS1"], h["NAXIS2"]; at, off = {}, 0
for k in range(1, h["TFIELDS"] + 1): f = h["TFORM%d" % k].strip(); r, c = int(f[:-1] or 1), f[-1]; at[h["TTYPE%d" % k].strip()] = (off, c); off += r * {"L": 1, "B": 1, "A": 1, "I": 2, "J": 4, "K": 8, "E": 4, "D": 8}[c]
K = ["source_id1", "source_id2", "pairdistance", "sep_AU", "R_chance_align"]; dt = np.dtype(dict(names=K, formats=[{"K": ">i8", "D": ">f8", "E": ">f4", "J": ">i4"}[at[k][1]] for k in K], offsets=[at[k][0] for k in K], itemsize=w)); R = {}
for j in range(0, n, 100000):
    t = np.frombuffer(g.read(w * min(100000, n - j)), dtype=dt)
    for a in (0, 1):
        for q in t[np.isin(t[K[a]], w0)]: R.setdefault(back[int(q[a])], []).append([float(q[2]) * 3600, float(q[3]), float(q[4])])
print("pairs in the table", n, "| of the 338:", len(R), "| pairs closer than 2,000 au:", sum(x[1] < 2000 for v in R.values() for x in v)); json.dump(R, open(OUT / "eb21_pairs.json", "w"))
