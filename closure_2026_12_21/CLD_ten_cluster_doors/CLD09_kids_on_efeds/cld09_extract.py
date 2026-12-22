#!/usr/bin/env python3
"""CLD09 step 0: cut the eFEDS field (RA 118 to 150, Dec -10 to 12) out of the two big KiDS catalogues, once, into small arrays.
    python3 -I cld09_extract.py LEGACY|K1000 OUTDIR        -> OUTDIR/<set>.npz (scratch, not the repository)
Same columns, casts and filter as X7's x7_extract.py (finite position and shape, weight > 0); sources up to Z_B = 2 are kept, the Z_B <= 1.2 cut is made later.
Rows are read in raw blocks past the page cache, only over the row range that holds the field (found from positions sampled every 500 rows). Reads no shear signal."""
import fcntl, os, sys, time
import numpy as np
from astropy.io import fits
T0 = time.time(); WHICH, OUT = sys.argv[1], sys.argv[2]; os.makedirs(OUT, exist_ok=True)
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE))); LR = os.path.join(REPO, "real_research", "data", "lensing_rar")
F = os.path.join(LR, *{"LEGACY": ("klg1_kids_legacy", "KiDS_Legacy_NS_unblind_final.fits"), "K1000": ("KiDS_DR4.1_SOM_gold_WL_cat.fits",)}[WHICH])
h = fits.open(F, memmap=True); hd = h[1].header; N, ROW, LOC = hd["NAXIS2"], hd["NAXIS1"], h.fileinfo(1)["datLoc"]; d = h[1].columns.dtype; h.close()
dt = np.dtype({"names": list(d.names), "formats": [d.fields[n][0].newbyteorder(">") for n in d.names], "offsets": [d.fields[n][1] for n in d.names], "itemsize": d.itemsize}); assert dt.itemsize == ROW
fd = os.open(F, os.O_RDONLY); oR, oD = d.fields["RAJ2000"][1], d.fields["DECJ2000"][1]; ii = np.arange(0, N, 500)
pos = np.array([[np.frombuffer(os.pread(fd, 8, LOC + int(i) * ROW + o), ">f8")[0] for o in (oR, oD)] for i in ii]); os.close(fd)
fld = lambda r, e: (r > 118) & (r < 150) & (e > -10) & (e < 12); k = ii[fld(pos[:, 0], pos[:, 1])]; a, b = max(0, int(k[0]) - 60000), min(N, int(k[-1]) + 60000); print(f"{WHICH}: {N} rows, field between rows {k[0]} and {k[-1]}; reading {b - a} rows [{time.time() - T0:.0f} s]", flush=True)
C = {"ra": ("RAJ2000", "f8"), "dec": ("DECJ2000", "f8"), "e1": ("e1", "f4"), "e2": ("e2", "f4"), "w": ("weight", "f4"), "zb": ("Z_B", "f4"), "psf1": ("PSF_e1", "f4"), "psf2": ("PSF_e2", "f4")}; keep = {n: [] for n in C}; tile = []; step = 40000
with open(F, "rb", buffering=0) as fh:
    try: fcntl.fcntl(fh.fileno(), getattr(fcntl, "F_NOCACHE", 48), 1)
    except OSError: pass
    fh.seek(LOC + a * ROW); buf = bytearray(step * ROW)
    for i in range(a, b, step):
        n = min(step, b - i); mv = memoryview(buf)[:n * ROW]; got = 0
        while got < n * ROW: got += fh.readinto(mv[got:])
        r = np.frombuffer(mv, dtype=dt, count=n); ok = fld(r["RAJ2000"], r["DECJ2000"]) & np.isfinite(r["e1"]) & np.isfinite(r["e2"]) & (r["weight"] > 0) & (r["Z_B"] <= 2.0)
        if not ok.any(): continue
        for c, (col, t) in C.items(): keep[c].append(r[col][ok].astype(np.float64).astype(t))
        tile.append(r["THELI_NAME"][ok].astype("S17"))
O = {c: np.concatenate(v) for c, v in keep.items()}; T = np.concatenate(tile); u, O["tile"] = np.unique(T, return_inverse=True); O["tile"] = O["tile"].astype("i4"); O["tilename"] = u; np.savez(os.path.join(OUT, f"{WHICH}.npz"), **O)
print(f"kept {len(O['ra'])} sources in {len(u)} tiles; RA {O['ra'].min():.2f} to {O['ra'].max():.2f}, Dec {O['dec'].min():.2f} to {O['dec'].max():.2f}; Z_B <= 1.2: {(O['zb'] <= 1.2).sum()} [{time.time() - T0:.0f} s]")
