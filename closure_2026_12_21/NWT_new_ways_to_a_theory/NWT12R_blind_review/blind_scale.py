#!/usr/bin/env python3
"""NWT12R blind step 1: what is the mass scale of the DESI group catalogue's LOGMSTAR (the column LIP1 used)?
Matched-galaxy offsets GKV - DESI, (KiDS LePhare + 0.15) - DESI, FastSpecFit raw - DESI, on LIP1's own lens population
and on all centrals.  nice -n 10 python3 -I -B blind_scale.py -> blind_scale.out, blind_pop.npz"""
import os, csv, math
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[v]="1"
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
HERE=os.path.dirname(os.path.abspath(__file__)); REPO=os.path.abspath(os.path.join(HERE,"..","..",".."))
OUT=[]
def P(s=""): print(s,flush=True); OUT.append(str(s))
src=open(os.path.join(REPO,"closure_2026_12_16/LIP1_li_isolated_profile_test/lip1.py")).read()
a=src.index("d = fits.open(GRP"); b=src.index("lmG = np.log10(10 ** lm[I]")
import time
ns=dict(np=np,fits=fits,cKDTree=cKDTree,GRP=os.path.join(REPO,"_external_data/desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits"),P=P,time=time,T0=time.time())
exec(src[a:b],ns)
I=ns["I"]; ra,de,z,lm,qu,rm,sat,zaf=[ns[k] for k in("ra","de","z","lm","qu","rmag","sat","zaf")]
tid=np.asarray(ns["d"]["TARGETID"]); LG=np.asarray(ns["d"]["L_GAL"],float); gr=np.asarray(ns["d"]["G_R"],float)
np.savez(os.path.join(HERE,"blind_pop.npz"),lm=lm[I],z=z[I],qu=qu[I],r=rm[I],gr=gr[I],L=LG[I])
inv=np.zeros(len(z),bool); inv[I]=True
base=(~sat)&(zaf==0)&(z>=.05)&(z<=.5)&(rm<=18.75)&(lm>=8.5)&(lm<12)
# raw FastSpecFit
s=np.load(os.path.join(REPO,"_external_data/desi_dr1_fastspecfit_iron/lens_files_S_v4.0.npy")); o=np.argsort(tid); k=np.searchsorted(tid[o],s["TARGETID"]); k=np.clip(k,0,len(o)-1); m=tid[o][k]==s["TARGETID"]
dd=lm[o][k][m]-s["LOGMSTAR"][m]; P(f"group LOGMSTAR minus FastSpecFit file LOGMSTAR, by TARGETID: N {m.sum()}, median {np.median(dd):+.4f}, 16-84 {np.percentile(dd,[16,84]).round(4)}  (h-conversion would be +0.310)")
DL=lambda x:(1+x)*np.interp(x,ns["zz"],ns["chz"])
def uv(r,d): r,d=np.radians(r),np.radians(d); return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
T=cKDTree(uv(ra,de))
K=os.path.join(REPO,"real_research/data/lensing_rar"); bb=fits.open(os.path.join(K,"KiDS_DR4_brightsample.fits"),memmap=True)[1].data; LL=fits.open(os.path.join(K,"KiDS_DR4_brightsample_LePhare.fits"),memmap=True)[1].data
kr=np.array(bb["RAJ2000"],"f8"); kd=np.array(bb["DECJ2000"],"f8"); kz=np.array(bb["zphot_ANNz2"],"f8"); km=np.array(LL["MASS_MED"],"f8")+.15; kur=np.array(LL["MAG_ABS_u"],"f8")-np.array(LL["MAG_ABS_r"],"f8")
def match(r,d):
    q,j=T.query(uv(r,d),distance_upper_bound=np.radians(1/3600)); return np.isfinite(q),j
g=[]
for f in (os.path.join(REPO,"..","_external_data/gama_dr4_gkv/gkv_stellarmass_g09.csv"),os.path.join(REPO,"_external_data/sls3_gama_g23_2026_11_20/gkv_stellarmass_g23.csv")):
    g+=[(float(r["RA"]),float(r["DEC"]),float(r["redshift"]),float(r["logmstar"])) for r in csv.DictReader(open(f,newline=""))]
g=np.array(g)
def tab(name,j,D,cut):
    P(f"\n== {name}")
    for nm,S in (("all centrals",base),("LIP1 veto lenses",inv)):
        for t,ts in (("all",qu|~qu),("quiescent",qu),("star-forming",~qu)):
            s=cut&S[j]&ts[j]; x=D[s]
            if len(x)<20: P(f"  {nm} {t}: N {len(x)}"); continue
            P(f"  {nm:17s} {t:12s} N {len(x):6d} median {np.median(x):+.3f} +- {1.25*1.4826*np.median(abs(x-np.median(x)))/math.sqrt(len(x)):.3f} MAD-sd {1.4826*np.median(abs(x-np.median(x))):.3f}")
    P("  veto lenses by DESI log M* : "+"  ".join(f"{lo:.1f}-{lo+.3:.1f}: {np.median(D[q]):+.3f} (N {q.sum()})" for lo in np.arange(9.4,11.6,.3) for q in [cut&inv[j]&(lm[j]>=lo)&(lm[j]<lo+.3)] if q.sum()>=20))
    P("  veto lenses by z           : "+"  ".join(f"{lo:.2f}-{hi:.2f}: {np.median(D[q]):+.3f} (N {q.sum()})" for lo,hi in((.05,.1),(.1,.15),(.15,.2),(.2,.3),(.3,.5)) for q in [cut&inv[j]&(z[j]>=lo)&(z[j]<hi)] if q.sum()>=20))
m,j=match(g[:,0],g[:,1]); G=g[m]; j=j[m]; ok=(G[:,3]>7)&(abs(G[:,2]-z[j])<.003); DG=G[:,3]-lm[j]; tab("GKV minus DESI group LOGMSTAR",j,DG,ok)
m,jk=match(kr,kd); jk=jk[m]; zk=kz[m]; mk=km[m]; u=kur[m]; ok=(mk>7)&(mk<13)&(abs(zk-z[jk])<.05); DK=mk+2*np.log10(DL(z[jk])/DL(zk))-lm[jk]; tab("KiDS LePhare+0.15 at the spectroscopic distance, minus DESI",jk,DK,ok)
s=ok&inv[jk]
P(f"\n type cross-check, veto lenses in KiDS: fraction u-r>2 (EMR1/CENTRAL early) {np.mean(u[s]>2):.3f}; DESI QUIESCENT {np.mean(qu[jk][s]):.3f}; both {np.mean((u[s]>2)&qu[jk][s]):.3f}; u-r>2 but not quiescent {np.mean((u[s]>2)&~qu[jk][s]):.3f}")
for t,ts in(("u-r>2",u>2),("u-r<=2",u<=2)): P(f"   KiDS-DESI for {t}: {np.median(DK[s&ts]):+.3f} (N {(s&ts).sum()})")
# light: r-band luminosity as neutral ground
P(f"\n veto lenses: median log M*/L_r (column units) quiescent {np.median((lm-np.log10(LG))[I][qu[I]]):.3f}, star-forming {np.median((lm-np.log10(LG))[I][~qu[I]]):.3f}; L_GAL vs ABS_MAG_R zero point check {np.median(np.log10(LG[I])+.4*np.asarray(ns['d']['ABS_MAG_R'],float)[I]):.3f} (0.4*4.65=1.86)")
q=np.median(np.asarray(ns['d']['ABS_MAG_R'],float)[I]-(rm[I]-5*np.log10(DL(z[I])*1e5))); P(f" ABS_MAG_R minus (r - 5 log DL(h=0.7)/10pc): median {q:+.3f} (h=1 units would give about +0.77 minus the k-correction)")
open(os.path.join(HERE,"blind_scale.out"),"w").write("\n".join(OUT)+"\n")
