"""MSS1 blind: is LOGMSTAR on two scales? Star masses only; no speed, weighed mass or shear is read."""
import os
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
HERE=os.path.dirname(os.path.abspath(__file__)); REPO=os.path.abspath(os.path.join(HERE,"..","..",".."))
OUT=os.path.join(REPO,"_external_data","mss1_blind")
def uvec(r,d):
    r,d=np.radians(r),np.radians(d); return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
d=fits.getdata(os.path.join(REPO,"_external_data/desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits"),1)
print(d.columns.names)
w=fits.getdata(os.path.join(REPO,"..","_external_data/sdss_wisconsin_pca/wisconsin_pca_bc03-26.fits.gz"),1)
print(w.columns.names)
z=np.asarray(d["Z"],float); fl=np.asarray(d["Z_ASSIGNED_FLAG"]).astype(int); lm=np.asarray(d["LOGMSTAR"],float); q=np.asarray(d["QUIESCENT"]).astype(bool)
print("LOGMSTAR dtype",d["LOGMSTAR"].dtype,"flags",dict(zip(*np.unique(fl,return_counts=True))))
wz=np.asarray(w["Z"],float); wm=np.asarray(w["MSTELLAR_MEDIAN"],float); ww=np.asarray(w["WARNING"])
t=cKDTree(uvec(np.asarray(w["RA"],float),np.asarray(w["DEC"],float))); u=uvec(np.asarray(d["RA"],float),np.asarray(d["DEC"],float))
s=np.where(np.isin(fl,(0,-1))&(z>0.01)&(z<0.3))[0]; k=6
dd,j=t.query(u[s],k=k,distance_upper_bound=1.5/206264.806); ok=np.isfinite(dd); jj=np.where(ok,j,0)
ok&=(abs(wz[jj]-z[s][:,None])<0.002)&(ww[jj]==0)&(wm[jj]>7); f=np.argmax(ok,1); m=np.where(ok.any(1),jj[np.arange(len(s)),f],-1)
M=np.full(len(z),np.nan); M[s[m>=0]]=wm[m[m>=0]]
np.savez(os.path.join(OUT,"match.npz"),wis=M,z=z,fl=fl,lm=lm,q=q,absr=np.asarray(d["ABS_MAG_R"],float),appr=np.asarray(d["APP_MAG_R"],float),gr=np.asarray(d["G_R"],float))
e=lm-M
for c,n in ((True,"red"),(False,"blue")):
    for F in (0,-1):
        k=(fl==F)&(q==c)&np.isfinite(e); x=e[k]; h=k&(lm>=10.9)&(lm<=11.3)&(z<.16)&(z>.02)
        print(n,"flag",F,"measured",int(((fl==F)&(q==c)).sum()),"matched",k.sum(),"median",round(np.median(x),4),"16-84",np.round(np.percentile(x,[16,84]),3),"within 0.005:",round(np.mean(abs(x)<.005),3),"| mass 10.9-11.3 z<.16: n",h.sum(),"median",round(np.median(e[h]),3),"within .005",round(np.mean(abs(e[h])<.005),3))
        if F==0:
            for a in np.arange(10,11.8,.2): b=k&(M>=a)&(M<a+.2); print("    Wis mass",round(a,1),b.sum(),"median",round(np.median(e[b]),3),"by z:",[round(float(np.median(e[b&(z>=y)&(z<y+.05)])),3) if (b&(z>=y)&(z<y+.05)).sum()>30 else None for y in (.0,.05,.1,.15,.2)])
