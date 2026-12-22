"""HFL1 P3, step 1: galaxies brighter than r = 23 of the KiDS DR4.1 gold catalogue (positions, colours, photometric redshift, shape), nothing else. python3 hfl1_p3_extract.py IN.fits OUT.npy"""
import sys,numpy as np; from astropy.io import fits
K=["RAJ2000","DECJ2000","MAG_AUTO","MAG_GAAP_u","MAG_GAAP_g","MAG_GAAP_r","MAG_GAAP_i","MAG_GAAP_Z","MAG_GAAP_Y","MAG_GAAP_J","MAG_GAAP_H","MAG_GAAP_Ks","EXTINCTION_r","Z_B","T_B","ODDS","e1","e2","weight","A_WORLD","B_WORLD","THETA_J2000","FLUX_RADIUS","FWHM_IMAGE","fitclass","MASK","Flag","PSF_e1","PSF_e2","neighbour_distance","neighbour_mag"]
h=fits.open(sys.argv[1],memmap=True); hd=h[1].header; n,w=hd["NAXIS2"],hd["NAXIS1"]; dt=h[1].data.dtype; off=h[1]._data_offset if hasattr(h[1],"_data_offset") else h[1].fileinfo()["datLoc"]; h.close()
d=np.dtype([(k,"f8" if k in ("RAJ2000","DECJ2000") else "f4") for k in K]); o=[]; s=150000
with open(sys.argv[1],"rb") as f:
    f.seek(off)
    for a in range(0,n,s):
        r=np.frombuffer(f.read(w*min(s,n-a)),dtype=dt); r=r[r["MAG_AUTO"]<23.]; q=np.empty(len(r),d)
        for k in K: q[k]=r[k]
        o.append(q)
o=np.concatenate(o); np.save(sys.argv[2],o); print("rows read",n,"kept",len(o))
