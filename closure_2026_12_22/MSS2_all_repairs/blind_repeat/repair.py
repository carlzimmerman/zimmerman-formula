"""MSS2 blind: own repairs R1 (label), R2 (star mass), R3 (colour, brightness) of the flag -1 galaxies, and checks MB1 to MB3.
No straight line is assumed anywhere. Reads catalogues only: no companion speed, no weighed mass, no shear.
R1: share of QUIESCENT among the K nearest flag 0 galaxies in nine numbers (seven spectral coefficients over CALPHA_NORM,
    Wisconsin log star mass, redshift), learnt on a random half of the matched flag 0 galaxies; K chosen inside that half.
    Each number is stretched by how well a logistic fit in that half says it tells the label (metric only).
    Cut: where the learning half has its own red share, taken LOCALLY: among the 2000 learning galaxies nearest in mass and redshift.
    (Mended before any speed or shear was read. The first version had one cut for all and failed MB1 in two of six cells,
    +0.026 and -0.026; its output is out_repair_first.txt.)
R2: running median of (DESI less Wisconsin) of the 600 nearest flag 0 galaxies of the same (repaired) colour in mass and redshift.
R3: difference of two running medians, flag 0 less flag -1, in mass, redshift and the index, per repaired colour."""
import os
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
from sklearn.linear_model import LogisticRegression
np.seterr(all="ignore")
H=os.path.dirname(os.path.abspath(__file__)); REPO=os.path.abspath(os.path.join(H,"..","..","..")); OUT=os.path.join(REPO,"_external_data","mss2_blind")
def uvec(r,d):
    r,d=np.radians(r),np.radians(d); return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
d=fits.getdata(os.path.join(REPO,"_external_data/desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits"),1)
g={k:np.asarray(d[k],float) for k in ("RA","DEC","Z","LOGMSTAR","ABS_MAG_R","APP_MAG_R","G_R")}
fl=np.asarray(d["Z_ASSIGNED_FLAG"]).astype(int); q=np.asarray(d["QUIESCENT"]).astype(bool); z,lm=g["Z"],g["LOGMSTAR"]
w=fits.getdata(os.path.join(REPO,"..","_external_data/sdss_wisconsin_pca/wisconsin_pca_bc03-26.fits.gz"),1)
wz,wm=np.asarray(w["Z"],float),np.asarray(w["MSTELLAR_MEDIAN"],float); cn=np.asarray(w["CALPHA_NORM"],float); ca=np.asarray(w["CALPHA"],float)/cn[:,None]
good=(np.asarray(w["WARNING"])==0)&(wm>7)&(cn>0)&np.isfinite(ca).all(1)
t=cKDTree(uvec(np.asarray(w["RA"],float),np.asarray(w["DEC"],float))); s=np.where(np.isin(fl,(0,-1))&(z>0.003)&(z<0.3))[0]
dd,j=t.query(uvec(g["RA"][s],g["DEC"][s]),k=6,distance_upper_bound=1.5/206264.806); ok=np.isfinite(dd); jj=np.where(ok,j,0)
ok&=(abs(wz[jj]-z[s][:,None])<0.002)&good[jj]; m=np.where(ok.any(1),jj[np.arange(len(s)),np.argmax(ok,1)],-1)
wis=np.full(len(z),np.nan); A=np.full((len(z),7),np.nan); wis[s[m>=0]]=wm[m[m>=0]]; A[s[m>=0]]=ca[m[m>=0]]
has=np.isfinite(wis); X=np.c_[A,wis-11,z]
print("matched flag 0:",(has&(fl==0)).sum()," flag -1:",(has&(fl==-1)).sum()," flag -1 without a match, z .02-.25, log mass 10.4-11.8:",((fl==-1)&~has&(z>.02)&(z<.25)&(lm>10.4)&(lm<11.8)).sum(),"of",((fl==-1)&(z>.02)&(z<.25)&(lm>10.4)&(lm<11.8)).sum())
rng=np.random.default_rng(90417)
pool=np.where(has&(fl==0)&(wis>9.8)&(wis<12.2))[0]; h=rng.random(len(pool))<.5; tr,te=pool[h],pool[~h]
box=lambda k:(z[k]>.02)&(z[k]<.25)&(wis[k]>=10.6)&(wis[k]<11.6)
b=tr[box(tr)]; mu,sd=np.median(X[b],0),(np.percentile(X[b],84,axis=0)-np.percentile(X[b],16,axis=0))/2
Y=np.clip((X-mu)/sd,-8,8); lr=LogisticRegression(C=1,max_iter=2000).fit(Y[b],q[b]); st=np.maximum(abs(lr.coef_[0])/abs(lr.coef_[0]).max(),0.15); Y=Y*st
print("stretch of the nine numbers:",np.round(st,2))
def share(train,at,K,block=20000):
    tt=cKDTree(Y[train]); o=np.empty(len(at)); same=np.array_equal(train,at)
    for i in range(0,len(at),block):
        n=tt.query(Y[at[i:i+block]],k=K+same)[1]; o[i:i+block]=q[train][n[:,1:] if same else n].mean(1)+0
    return o
f=rng.random(len(tr))<.5; best=None
for K in (15,25,40,60,100):
    a=share(tr[f],tr[~f],K); bb=box(tr[~f]); y=q[tr[~f]][bb]; c=np.quantile(a[bb]+1e-6*rng.random(bb.sum()),1-y.mean()); ag=((a[bb]>c)==y).mean()
    print("  inside the learning half: K",K,"agreement %.4f"%ag)
    if best is None or ag>best[0]: best=(ag,K)
K=best[1]
# the learning half's own index leaves the galaxy itself out; ties broken by a fixed small number
tie=1e-6*np.random.default_rng(5).random(len(z)); idx=np.full(len(z),np.nan); al=np.where(has)[0]; rest=np.setdiff1d(al,tr)
idx[tr]=share(tr,tr,K); idx[rest]=share(tr,rest,K); idx+=tie; cut=np.quantile(idx[b],1-q[b].mean()); tl=cKDTree(np.c_[wis[tr]/.1,z[tr]/.03]); lc=np.full(len(z),np.nan)
for i in range(0,len(al),3000):
    p=al[i:i+3000]; n=tr[tl.query(np.c_[wis[p]/.1,z[p]/.03],k=2000)[1]]; o=np.sort(idx[n],1); nr=q[n].sum(1); lc[p]=o[np.arange(len(p)),np.clip(2000-nr,0,1999)]
red_i=idx>=lc; print("local cut, 5, 50, 95 per cent:",np.round(np.percentile(lc[b],[5,50,95]),3))
print("K",K,"cut %.3f"%cut,"red share of the learning half %.3f"%q[b].mean())
okk=[]
v=te[box(te)]; ag=(red_i[v]==q[v]).mean(); okk.append(ag>=.9); print("MB1 other half: agreement %.4f of %d (line .90)"%(ag,len(v)),"PASS" if ag>=.9 else "FAIL")
for zz in ((.02,.1),(.1,.25)):
    for a in (10.7,10.9,11.1):
        k=v[(wis[v]>=a)&(wis[v]<a+.2)&(z[v]>=zz[0])&(z[v]<zz[1])]; e=red_i[k].mean()-q[k].mean(); okk.append(abs(e)<=.02)
        print("   z %.2f-%.2f mass %.1f: n %d red by index %.3f by QUIESCENT %.3f diff %+.3f (chance %.3f)"%(*zz,a,len(k),red_i[k].mean(),q[k].mean(),e,np.sqrt((red_i[k]!=q[k]).mean()/len(k))),"PASS" if okk[-1] else "FAIL")
print("MB1:","PASS" if all(okk) else "FAIL")
qn=q.copy(); k1=(fl==-1)&has; qn[k1]=red_i[k1]
k=k1&(z>.02)&(z<.16)&(wis>=10.7)&(wis<11.5); print("flag -1 (mass 10.7-11.5, z .02-.16): red by catalogue %.3f, by index %.3f; %d of %d go blue to red, %d red to blue; flag 0 red share there %.3f"%(q[k].mean(),qn[k].mean(),(~q&qn&k).sum(),k.sum(),(q&~qn&k).sum(),q[(fl==0)&has&(z>.02)&(z<.16)&(wis>=10.7)&(wis<11.5)].mean()))
# ---- R2, R3
def knn(P,y,Pn,K):
    tt=cKDTree(P); o=np.empty((len(Pn),y.shape[1]))
    for i in range(0,len(Pn),4000): o[i:i+4000]=np.median(y[tt.query(Pn[i:i+4000],k=K)[1]],axis=1)
    return o
S=lambda mm,zz:np.c_[mm/.1,zz/.03]
def masses(lab):
    n=lm.copy()
    for c in (True,False):
        a=(fl==0)&(q==c)&has&(wis>9)&(lm>7); p=np.where((fl==-1)&(lab==c)&(lm>9)&(z<.3))[0]
        n[p]=lm[p]+knn(S(wis[a],z[a]),(lm-wis)[a][:,None],S(np.where(has,wis,lm)[p],z[p]),600)[:,0]
    return n
new=masses(qn); newcat=masses(q)
zg=np.linspace(0,.6,6001); dc=np.concatenate([[0],np.cumsum(.5*(1/np.sqrt(.3*(1+zg[1:])**3+.7)+1/np.sqrt(.3*(1+zg[:-1])**3+.7))*1e-4)])*299792.458/100
KC=g["ABS_MAG_R"]-g["APP_MAG_R"]+5*np.log10(np.interp(z,zg,dc)*(1+z)*1e5); gr=g["G_R"].copy(); absr=g["ABS_MAG_R"].copy(); V=np.c_[gr,KC]
fin=np.isfinite(V).all(1)&(gr>-1)&(gr<3)
for c in (True,False):
    P=np.c_[wis/.1,z/.02,idx/.2]; a=(fl==0)&(qn==c)&has&fin&(wis>9); b1=(fl==-1)&(qn==c)&has&fin&(wis>9); p=np.where(b1)[0]
    sh=knn(P[a],V[a],P[p],300)-knn(P[b1],V[b1],P[p],150); gr[p]+=sh[:,0]; absr[p]+=sh[:,1]
    print("R3 mean shift","red" if c else "blue","g-r %+.3f brightness %+.3f"%tuple(sh.mean(0)))
kc=KC+absr-g["ABS_MAG_R"]
def wmed(x,ww): o=np.argsort(x); cw=np.cumsum(ww[o]); return x[o][np.searchsorted(cw,cw[-1]/2)]
def cmp(name,new_,old_,line,zmax=.25):
    allok=True
    for c in (True,False):
        for a in (10.7,10.9,11.1):
            k=has&fin&(qn==c)&(wis>=a)&(wis<a+.2)&(z>.02)&(z<zmax); k0,k1=k&(fl==0),k&(fl==-1); zb=np.digitize(z,np.arange(.02,.26,.02))
            ww=(np.bincount(zb[k1],minlength=20)/np.maximum(np.bincount(zb[k0],minlength=20),1))[zb[k0]]; m0=wmed(new_[k0],ww); m1=np.median(new_[k1]); ok=abs(m1-m0)<=line; allok&=ok
            print("   %s %.1f: flag 0 %+.3f (own z mix %+.3f), flag -1 %+.3f, gap %+.4f (plain gap %+.4f, before %+.3f) n %d %d %s"%("red " if c else "blue",a,m0,np.median(new_[k0]),m1,m1-m0,m1-np.median(new_[k0]),np.median(old_[k1])-m0,k0.sum(),k1.sum(),"PASS" if ok else "FAIL"))
    print(name,"PASS" if allok else "FAIL")
print("same redshift mix for both flags, z .02-.25"); cmp("MB2",new-wis,lm-wis,.02); cmp("MB3 g-r",gr,g["G_R"],.02); cmp("MB3 brightness",kc,KC,.02)
print("the hosts' range, z .02-.16"); cmp("MB2",new-wis,lm-wis,.02,.16)
np.savez(os.path.join(OUT,"repaired.npz"),z=z,fl=fl,q=q,qn=qn,red_i=red_i,has=has,wis=wis,lm=lm,lm_new=new,lm_cat=newcat,gr=gr,gr0=g["G_R"],absr=absr,absr0=g["ABS_MAG_R"],idx=idx)
