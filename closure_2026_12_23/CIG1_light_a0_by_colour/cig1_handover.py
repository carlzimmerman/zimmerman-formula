"""CIG1: the fetched CIGALE rows (cig1_fetch.py, FITS) written again as the .npz the blind program reads. Same rows, same order, same values. python3 -W ignore -B cig1_handover.py"""
import os, sys; import numpy as np; from astropy.io import fits
D = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "_external_data", "cig1")
h = fits.open(os.path.join(D, "cigale_ours.fits")); a, k = h[1].data, h[1].header
if k.get("STANDIN", True) or k["SRCSHA"][:8] != "8752fe4e": sys.exit("not the published catalogue")
c = {n: np.array(a[n]) for n in a.names}; c = {n: v.astype(str) if v.dtype.kind in "SU" else v.astype(v.dtype.newbyteorder("=")) for n, v in c.items()}
o = os.path.join(D, "cigale_rows.npz"); np.savez(o, STANDIN=np.array(False), **c); z = np.load(o)
same = all(np.array_equal(z[n], np.array(a[n]).astype(z[n].dtype), equal_nan=z[n].dtype.kind == "f") for n in a.names); print(f"{len(z['TARGETID']):,} rows, {len(a.names)} columns, read back the same: {same}"); sys.exit(0 if same else 1)
