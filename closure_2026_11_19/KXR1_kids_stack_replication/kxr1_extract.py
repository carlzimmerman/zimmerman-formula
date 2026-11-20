"""KXR1 step 0: KiDS-1000 column cache (ra, dec, e1, e2, w, zb, cell), F1 / X7's filter and order, from the SOM-gold FITS
already on disk (no download). Logic copied from X7's x7_extract.py (stream raw bytes; finite RA, DEC, e1, e2; w > 0;
Z_B <= 1.2; stable sort by 0.2 deg sky cell); PSF / tile columns dropped. Writes only into argv[1].
Usage: python -I kxr1_extract.py <out dir> <SOM-gold FITS path>"""
import os, sys, fcntl, time, numpy as np
from astropy.io import fits
T0 = time.time(); OUT, F = sys.argv[1], sys.argv[2]; os.makedirs(OUT, exist_ok=True)
CELL = 0.2; NRA = int(round(360 / CELL))
h = fits.open(F, memmap=True); hd = h[1].header; N = hd["NAXIS2"]; ROW = hd["NAXIS1"]; LOC = h.fileinfo(1)["datLoc"]; _d = h[1].columns.dtype
dt = np.dtype({"names": list(_d.names), "formats": [_d.fields[n][0].newbyteorder(">") for n in _d.names],
               "offsets": [_d.fields[n][1] for n in _d.names], "itemsize": _d.itemsize})
COLS = {"ra": "RAJ2000", "dec": "DECJ2000", "e1": "e1", "e2": "e2", "w": "weight", "zb": "Z_B"}
_r5 = h[1].data[:5]; _chk = {k: np.asarray(_r5[v], float) for k, v in COLS.items()}; del _r5; h.close()
DT = {"ra": np.float64, "dec": np.float64, "e1": np.float32, "e2": np.float32, "w": np.float32, "zb": np.float32}
step = 40000; tmp = {k: open(os.path.join(OUT, f"_tmp_{k}.bin"), "wb") for k in list(COLS) + ["cell"]}; nkeep = 0
with open(F, "rb", buffering=0) as fh:
    try: fcntl.fcntl(fh.fileno(), getattr(fcntl, "F_NOCACHE", 48), 1)
    except OSError: pass
    fh.seek(LOC); buf = bytearray(step * ROW)
    for i in range(0, N, step):
        n = min(step, N - i); mv = memoryview(buf)[:n * ROW]; assert fh.readinto(mv) == n * ROW
        rec = np.frombuffer(mv, dtype=dt, count=n)
        if i == 0: assert all(np.allclose(rec[v][:5].astype(float), _chk[k], equal_nan=True) for k, v in COLS.items())
        c = {k: rec[v].astype(np.float64) for k, v in COLS.items()}
        ok = np.isfinite(c["ra"]) & np.isfinite(c["dec"]) & np.isfinite(c["e1"]) & np.isfinite(c["e2"]) & (c["w"] > 0) & (c["zb"] <= 1.2)
        cell = (np.floor((c["dec"][ok] + 90) / CELL).astype(np.int64) * NRA + np.floor((c["ra"][ok] % 360) / CELL).astype(np.int64)).astype(np.int32)
        for k in COLS: tmp[k].write(c[k][ok].astype(DT[k]).tobytes())
        tmp["cell"].write(cell.tobytes()); nkeep += int(ok.sum())
        if (i // step) % 100 == 0: print(f"  {i + n:,}/{N:,} kept {nkeep:,} [{time.time() - T0:.0f} s]", flush=True)
for f in tmp.values(): f.close()
cell = np.fromfile(os.path.join(OUT, "_tmp_cell.bin"), np.int32); order = np.argsort(cell, kind="stable").astype(np.int32)
np.save(os.path.join(OUT, "cell.npy"), cell[order]); del cell; os.remove(os.path.join(OUT, "_tmp_cell.bin"))
for k, dtp in DT.items():
    a = np.fromfile(os.path.join(OUT, f"_tmp_{k}.bin"), dtp); np.save(os.path.join(OUT, f"{k}.npy"), a[order]); del a
    os.remove(os.path.join(OUT, f"_tmp_{k}.bin"))
print(f"rows {N:,} kept {nkeep:,} [{time.time() - T0:.0f} s]", flush=True)
