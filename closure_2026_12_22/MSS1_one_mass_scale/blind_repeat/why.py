"""MSS1 blind: check 2 leaves +0.05 dex. Is it the photometry columns of flag -1, or the galaxies? No speeds."""
import os, numpy as np
np.seterr(all="ignore")   # false flags of the macOS matmul
from scipy.spatial import cKDTree
OUT=os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","..","..","_external_data","mss1_blind")
D=dict(np.load(os.path.join(OUT,"match.npz"))); z,fl,lm,q,wis,ar,ap,gr=[D[k] for k in ("z","fl","lm","q","wis","absr","appr","gr")]
new=np.load(os.path.join(OUT,"lm_cor.npy"))
zg=np.linspace(0,.4,4001); dc=np.concatenate([[0],np.cumsum(1/np.sqrt(.3*(1+zg[1:])**3+.7)*1e-4)])*299792.458/100
kc=ar-ap+5*np.log10(np.interp(z,zg,dc)*(1+z)*1e5)      # minus the K correction, h = 1
for c,n in ((True,"red"),(False,"blue")):
    for a in (.05,.08,.11,.14):
        for m in (11.05,):
            r=[]
            for F in (0,-1):
                k=(fl==F)&(q==c)&(abs(z-a)<.015)&(abs(wis-m)<.1); r+=[k.sum()]+[round(float(np.median(v[k])),3) for v in (ap,ar,gr,kc)]
            print(n,"z",a,"Wis",m,"flag 0 n, r, Mr, g-r, -K:",r[:5]," flag -1:",r[5:])
# matched on apparent magnitude as well: does the DESI less Wisconsin offset depend on brightness / colour / Mr?
for c,n in ((True,"red"),(False,"blue")):
    t=(fl==0)&(q==c)&np.isfinite(wis)&(z>.02)&(z<.16)&(wis>10.7)&(wis<11.5)&(lm>9); y=(lm-wis)[t]
    A=np.c_[np.ones(t.sum()),wis[t]-11,z[t]-.1,ar[t]+21.5,gr[t]-.8]; g=np.ones(len(y),bool)
    for _ in range(8): b=np.linalg.lstsq(A[g],y[g],rcond=None)[0]; r=y-A@b; g=abs(r-np.median(r[g]))<3*r[g].std()
    s=(fl==-1)&(q==c)&(z>.02)&(z<.16)&(lm>10.7)&(lm<11.5); p=np.c_[np.ones(s.sum()),lm[s]-11,z[s]-.1,ar[s]+21.5,gr[s]-.8]@b
    print(n,"fit of (DESI less Wis) on mass, z, Mr, g-r:",np.round(b,3),"| predicted shift for flag -1: median %.3f, mass-and-z only: %.3f"%(np.median(p),np.median((new-lm)[s])))
