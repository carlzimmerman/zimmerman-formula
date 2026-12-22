#!/usr/bin/env python3
"""GOC2: cut the South Pole field out of the all-sky file (HEALPix 8192 RING) and store, per ring of constant declination, the pixels and the Fourier coefficients along right ascension up to m = 400.
    python3 goc2_extract.py -> ../_external_data/spt3g_d1_ymap/work/{pix.f32, rings.npz} (about 40 s).   No cluster is read here."""
import gzip, math, os, sys, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
from scipy import fft
HERE = os.path.dirname(os.path.abspath(__file__)); EXT = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(HERE))), "_external_data", "spt3g_d1_ymap"); WORK = os.path.join(EXT, "work"); FILE = os.path.join(EXT, "spt3g_d1_ymap_mv_full_nside8192.fits.gz")
NS = 8192; NPIX = 12 * NS * NS; MM = 400; WEST, EAST = math.radians(-55.6), math.radians(53.0)
def ring(i):
    """ring i = 1 .. 4 NS - 1 from the north: first pixel, number of pixels, z, azimuth of the first pixel"""
    if i <= 3 * NS: return 2 * NS * (NS - 1) + (i - NS) * 4 * NS, 4 * NS, 4 / 3 - 2 * i / (3 * NS), math.pi / (4 * NS) * ((i + NS + 1) % 2)
    k = 4 * NS - i; return NPIX - 2 * k * (k + 1), 4 * k, -1 + k * k / (3 * NS * NS), math.pi / (4 * k)
if __name__ == "__main__":
    t0 = time.time(); os.makedirs(WORK, exist_ok=True); lo, hi = math.sin(math.radians(-72.0)), math.sin(math.radians(-40.5)); R = [i for i in range(NS, 4 * NS) if lo < ring(i)[2] < hi]; f = gzip.open(FILE)
    for _ in range(2):
        while b"END" + b" " * 77 not in f.read(2880): pass
    pos = 0; tab = []; am = np.zeros((len(R), MM + 1), np.complex64); out = open(os.path.join(WORK, "pix.f32"), "wb"); off = 0; first = ring(R[0])[0]
    while pos < first: n = min(1 << 24, first - pos); f.read(4 * n); pos += n
    for q, i in enumerate(R):
        p0, n, z, a0 = ring(i); assert p0 == pos; y = np.frombuffer(f.read(4 * n), ">f4").astype(np.float64); pos += n; d = 2 * math.pi / n; A = fft.rfft(y)[:MM + 1] / n * np.exp(-1j * np.arange(MM + 1) * a0); am[q] = A      # a_m = mean of y exp(-i m phi)
        j0 = math.ceil((WEST + 2 * math.pi - a0) / d) - n; j1 = math.floor((EAST - a0) / d); row = np.concatenate([y[j0:], y[:j1 + 1]]).astype("<f4"); rest = y[j1 + 1:j0 + n]; assert not rest.any(); row.tofile(out); tab.append((i, n, math.degrees(math.asin(z)), a0 + j0 * d, d, off, len(row))); off += len(row)
    out.close(); t = np.array(tab, float); np.savez(os.path.join(WORK, "rings.npz"), ring=t[:, 0].astype(int), n=t[:, 1].astype(int), dec=t[:, 2], phi0=t[:, 3], dphi=t[:, 4], off=t[:, 5].astype(np.int64), len=t[:, 6].astype(int), am=am); print(f"{len(R)} rings, {off / 1e6:.1f} million pixels, {time.time() - t0:.0f} s")
