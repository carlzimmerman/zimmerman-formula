"""WBM12, second program, step 0: a small table of G - RP against BP - RP from the first rows of the EDR3 pair catalogue, and a list of what is there. No speed, no mass is read."""
import gzip, os, sys
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), *[".."] * 3)); EXT = os.path.join(ROOT, "_external_data"); OUT = os.path.join(EXT, "wbm12_second")
from astropy.io import fits
f = gzip.open(os.path.join(ROOT, "real_research/data/widebinaries/all_columns_catalog.fits.gz")); 
def block():
    b = f.read(2880); h = b
    while not any(h[i:i + 80].rstrip() == b"END" for i in range(0, len(h), 80)): h += f.read(2880)
    return fits.Header.fromstring(h)
h0 = block(); 
if h0.get("NAXIS", 0): sys.exit("data in the first unit")
h = block(); n, w = h["NAXIS2"], h["NAXIS1"]; names = [h["TTYPE%d" % i] for i in range(1, h["TFIELDS"] + 1)]; form = [h["TFORM%d" % i].strip() for i in range(1, h["TFIELDS"] + 1)]
size = dict(L=1, B=1, I=2, J=4, K=8, E=4, D=8, A=1); np_ = dict(L="S1", B="u1", I=">i2", J=">i4", K=">i8", E=">f4", D=">f8")
off, o = {}, 0
for a, t in zip(names, form):
    c = t[-1]; m = int(t[:-1] or 1); off[a] = (o, t); o += m * size[c]
assert o == w, (o, w)
want = [a for a in names if a.lower() in [q + s for q in ("phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "parallax", "phot_bp_rp_excess_factor") for s in "12"]]; print("rows in the catalogue", n, "bytes per row", w, want)
N = int(sys.argv[1]) if len(sys.argv) > 1 else 300000; res = {a: [] for a in want}
for i in range(0, N, 20000):
    raw = np.frombuffer(f.read(20000 * w), "u1").reshape(-1, w)
    for a in want: o, t = off[a]; res[a].append(raw[:, o:o + size[t[-1]]].copy().view(np_[t[-1]]).ravel().astype(float))
r = {a.lower(): np.concatenate(v) for a, v in res.items()}
G, B, R = (np.concatenate([r["phot_%s_mean_mag%s" % (q, s)] for s in "12"]) for q in ("g", "bp", "rp")); par = np.concatenate([r["parallax1"], r["parallax2"]])
np.savez(os.path.join(OUT, "gbr.npz"), G=G, B=B, R=R, parallax=par); print("stars", len(G), "finite", np.isfinite(G + B + R).sum())
