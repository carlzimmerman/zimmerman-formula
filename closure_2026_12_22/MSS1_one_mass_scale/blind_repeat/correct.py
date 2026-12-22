"""MSS1 blind: own correction of the flag -1 star masses (Wisconsin's numbers) onto DESI's scale.
Main: running median. For each flag -1 galaxy the median of (DESI less Wisconsin) over the 600 flag 0 galaxies of its
own colour that lie nearest in (Wisconsin mass / 0.1 dex, redshift / 0.03) and have both numbers. No line is assumed.
Second way, not using Wisconsin's masses: star mass predicted from apparent r and redshift per colour class, learnt on flag 0.
(A first version used ABS_MAG_R and G_R. Those two columns are themselves on another scale for flag -1, see why.py: g - r
0.1 to 0.2 lower and M_r 0.05 brighter at equal mass and redshift; it left +0.05 dex. APP_MAG_R has no such step.)
Star masses and photometry only; no speed, weighed mass or shear is read."""
import os
import numpy as np
from scipy.spatial import cKDTree
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,"..","..","..","_external_data","mss1_blind")
D=dict(np.load(os.path.join(OUT,"match.npz"))); z,fl,lm,q,wis,ar,gr=[D[k] for k in ("z","fl","lm","q","wis","appr","gr")]
def knn(X,y,Xn,K):
    t=cKDTree(X); o=np.empty(len(Xn))
    for i in range(0,len(Xn),4000): o[i:i+4000]=np.median(y[t.query(Xn[i:i+4000],k=K)[1]],axis=1)
    return o
# what are the flag -1 galaxies whose number is not Wisconsin's?
e=lm-wis
for c,n in ((True,"red"),(False,"blue")):
    k=(fl==-1)&(q==c)&(lm>=10.6)&(lm<11.6)&(z<.25)&(z>.02); x=e[k&np.isfinite(e)]
    print(n,"flag -1, log mass 10.6-11.6:",k.sum(),"no Wisconsin match",int((k&~np.isfinite(e)).sum()),"off by >.005:",int((abs(x)>.005).sum()),"median of those",round(float(np.median(x[abs(x)>.005])),3),"16-84",np.round(np.percentile(x[abs(x)>.005],[16,84]),3))
new=lm.copy(); phot=np.full(len(lm),np.nan); newp=lm.copy()
S=lambda m,zz:np.c_[m/.1,zz/.03]; P=lambda k:np.c_[ar[k]/.1,z[k]/.005]
gp=np.isfinite(ar)&np.isfinite(gr)&(z>0.01)&(z<.3)
for c in (True,False):
    tr=(fl==0)&(q==c)&np.isfinite(e)&(wis>9)&(lm>7); ap=np.where((fl==-1)&(q==c)&(lm>9))[0]
    new[ap]=lm[ap]+knn(S(wis[tr],z[tr]),e[tr],S(lm[ap],z[ap]),600)
    # photometric prediction: SDSS-matched flag 0 only (same kind of bright galaxy), leave-half-out for the test on flag 0
    a=np.where(tr&gp)[0]; h=np.arange(len(a))%2==0; b=np.where((fl==-1)&(q==c)&(lm>9)&gp)[0]
    phot[a[~h]]=knn(P(a[h]),lm[a[h]],P(a[~h]),100); phot[a[h]]=knn(P(a[~h]),lm[a[~h]],P(a[h]),100); phot[b]=knn(P(a),lm[a],P(b),200)
    newp[b]=phot[b]
print("mean shift of flag -1 (log 10.6-11.6): red %.3f blue %.3f"%tuple((new-lm)[(fl==-1)&(q==c)&(lm>10.6)&(lm<11.6)].mean() for c in (True,False)))
print("CHECK 1, median (new less Wisconsin) by Wisconsin mass, flag 0 / flag -1 (same z mix, z .02-.16): line .02")
rng=np.random.default_rng(1)
for c,n in ((True,"red"),(False,"blue")):
    for a in (10.7,10.9,11.1,11.3):
        v=[]
        k0=(fl==0)&(q==c)&(wis>=a)&(wis<a+.2)&(z>.02)&(z<.16); k1=(fl==-1)&(q==c)&(wis>=a)&(wis<a+.2)&(z>.02)&(z<.16)
        zb=np.digitize(z,np.arange(.02,.17,.02)); w=np.bincount(zb[k1],minlength=20)/np.maximum(np.bincount(zb[k0],minlength=20),1)
        x=(lm-wis)[k0]; o=np.argsort(x); cw=np.cumsum(w[zb[k0]][o]); m0=x[o][np.searchsorted(cw,cw[-1]/2)]; m1=np.median((new-wis)[k1])
        print("  %s %.1f: %+.3f / %+.3f  gap %+.3f  (%d, %d)"%(n,a,m0,m1,m1-m0,k0.sum(),k1.sum()))
print("CHECK 2, independent of Wisconsin: median (mass less photometric prediction), z .02-.16; flag 0 | flag -1 as published | flag -1 corrected")
for c,n in ((True,"red"),(False,"blue")):
    for a in (10.7,10.9,11.1,11.3):
        k=(q==c)&(phot>=a)&(phot<a+.2)&(z>.02)&(z<.16); k0=k&(fl==0); k1=k&(fl==-1)
        print("  %s %.1f: %+.3f | %+.3f | %+.3f   scatter %.3f / %.3f (%d, %d)"%(n,a,np.median((lm-phot)[k0]),np.median((lm-phot)[k1]),np.median((new-phot)[k1]),np.std((lm-phot)[k0]),np.std((new-phot)[k1]),k0.sum(),k1.sum()))
np.save(os.path.join(OUT,"lm_pub.npy"),lm); np.save(os.path.join(OUT,"lm_cor.npy"),new); np.save(os.path.join(OUT,"lm_phot.npy"),newp)
for n,x in (("published",lm),("corrected",new),("photometric",newp)):
    s=np.isin(fl,(0,-1))&(z>.02)&(z<.16)&(x>=10.9)&(x<11.3); print("hosts by mass and z before the loneliness cut,",n,"red",(s&q).sum(),"blue",(s&~q).sum(),"share flag -1 red %.3f blue %.3f"%((s&q&(fl==-1)).sum()/(s&q).sum(),(s&~q&(fl==-1)).sum()/(s&~q).sum()))
