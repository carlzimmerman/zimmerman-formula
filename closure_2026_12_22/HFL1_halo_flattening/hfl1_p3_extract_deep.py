"""HFL1 P3, step 1b: the fainter galaxies (23 <= r < 24.6) of the KiDS DR4.1 lensing catalogue, as neighbours only: position, colours, photometric redshift. python3 hfl1_p3_extract_deep.py IN.fits OUT.npy"""
import sys,numpy as np; from astropy.io import fits
K=["RAJ2000","DECJ2000","MAG_AUTO","MAG_GAAP_g","MAG_GAAP_r","MAG_GAAP_i","MAG_GAAP_Z","MAG_GAAP_Y","EXTINCTION_r","Z_B"]
h=fits.open(sys.argv[1],memmap=True); n,w=h[1].header["NAXIS2"],h[1].header["NAXIS1"]; dt=h[1].data.dtype; off=h[1].fileinfo()["datLoc"]; h.close()
d=np.dtype([(k,"f8" if k in ("RAJ2000","DECJ2000") else "f4") for k in K]); o=[]; s=150000
with open(sys.argv[1],"rb") as f:
    f.seek(off)
    for a in range(0,n,s):
        r=np.frombuffer(f.read(w*min(s,n-a)),dtype=dt); r=r[(r["MAG_AUTO"]>=23.)&(r["MAG_AUTO"]<24.6)]; q=np.empty(len(r),d)
        for k in K: q[k]=r[k]
        o.append(q)
o=np.concatenate(o); np.save(sys.argv[2],o); print("rows read",n,"kept",len(o))
