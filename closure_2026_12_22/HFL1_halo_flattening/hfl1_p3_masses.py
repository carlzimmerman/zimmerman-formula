"""HFL1 P3, step 2b: star masses that hold out to z = 0.6, the red flag, and the two lists the alignment step reads. No direction between galaxies is used.
Mass per light is a function of redshift (red galaxies) or of redshift and r - i (all others), taken from the LePhare masses of the bright sample. Replaces the polynomial masses of hfl1_p3_catalogue.py, which pile up beyond z = 0.5.
python3 hfl1_p3_masses.py DATA_DIR(lensing_rar) WORK_DIR"""
import sys,warnings; warnings.filterwarnings("ignore")
import numpy as np; from astropy.io import fits; from scipy.spatial import cKDTree
P,W=sys.argv[1:3]; C=299792.458; np.seterr(all="ignore")
def grid(h,o): z=np.linspace(0,2,20001); e=1/np.sqrt(o*(1+z)**3+1-o); return z,np.r_[0,np.cumsum(.5*(e[1:]+e[:-1])*np.diff(z))]*C/h
Z1,D1=grid(67.,.31); Z7,D7=grid(70.,.3); DM=lambda z,Z=Z1,D=D1: 5*np.log10(np.maximum(np.interp(z,Z,D)*(1+z),1e-3))+25; vol=lambda a,b,A: 4*np.pi/3*(np.interp(b,Z1,D1)**3-np.interp(a,Z1,D1)**3)*A/41252.96
uv=lambda a,d: np.c_[np.cos(np.radians(d))*np.cos(np.radians(a)),np.cos(np.radians(d))*np.sin(np.radians(a)),np.sin(np.radians(d))]; pc=lambda v: np.round(np.percentile(v,[16,50,84]),3)
b=fits.open(P+"/KiDS_DR4_brightsample.fits",memmap=True)[1].data; l=fits.open(P+"/KiDS_DR4_brightsample_LePhare.fits",memmap=True)[1].data; ok=(b["masked"]==0)&(l["MASS_BEST"]>6)&(b["zphot_ANNz2"]>.02)&(l["MAG_ABS_r"]>-26)&(l["MAG_ABS_r"]<-12)
B=np.load(W+"/bright.npy"); assert len(B)==ok.sum(); z=B["z"].astype("f8"); y=B["lm"]-.4*(DM(z)-B["r"]); O={x:np.array(l["MAG_ABS_"+x]+l["K_COR_"+x],"f8")[ok] for x in "gri"}; ri=O["r"]-O["i"]; ur=B["ur"]
# mass per light on the bright list's own scale (total r magnitude, H0 67)
ZG=np.arange(.10,.651,.05); red=ur>1.95; Lr=[]; Lb=[]; Lc=[]
for z0 in ZG:
    s=(abs(z-z0)<.02)&(y>.5)&(y<3.5); Lr.append(np.median(y[s&red])); q=s&~red&(ri>-.2)&(ri<1.2); X=np.c_[np.ones(q.sum()),ri[q]-.4]; w=np.ones(q.sum())
    for _ in range(8): c=np.linalg.lstsq(X*w[:,None],y[q]*w,rcond=None)[0]; w=1/np.sqrt(1+((y[q]-X@c)/.12)**2)
    Lb.append(c[0]); Lc.append(c[1])
Lr,Lb,Lc=map(np.array,(Lr,Lb,Lc)); sm=lambda v,n: np.polyval(np.polyfit(ZG[(ZG>.12)&(ZG<.58)],v[(ZG>.12)&(ZG<.58)],n),ZG); print("z grid        ",np.round(ZG,2)); print("red M/L term  ",np.round(Lr,2),"smooth",np.round(sm(Lr,2),2)); print("others at r-i .4",np.round(Lb,2),"slope with r-i",np.round(Lc,2)); Lr,Lb,Lc=sm(Lr,2),sm(Lb,1),np.full(len(ZG),np.median(Lc[(ZG>.12)&(ZG<.58)]))
# the lensing catalogue in the same order as gold.npy
g=np.load(W+"/gold_r23.npy",mmap_mode="r"); k=(g["Z_B"]>.05)&(g["Z_B"]<1.)
for x in "griZYJ": k=k&(g["MAG_GAAP_"+x]>10)&(g["MAG_GAAP_"+x]<30)
kk=np.flatnonzero(k); G=np.load(W+"/gold.npy"); rg=g["MAG_AUTO"][kk]-g["EXTINCTION_r"][kk]; U=uv(g["RAJ2000"][kk],g["DECJ2000"][kk]); T=cKDTree(uv(B["ra"],B["dec"])); d,j=T.query(U[rg<20.8],distance_upper_bound=np.radians(1/3600)); inb=np.zeros(len(kk),bool); inb[np.flatnonzero(rg<20.8)[np.isfinite(d)]]=True; keep=kk[~inb]; assert len(keep)==len(G) and np.array_equal(g["RAJ2000"][keep],G["ra"])
GR=(g["MAG_GAAP_g"][keep]-g["MAG_GAAP_r"][keep]).astype("f4"); RI=(g["MAG_GAAP_r"][keep]-g["MAG_GAAP_i"][keep]).astype("f4")
def peak(v): h,e=np.histogram(v,np.arange(.8,2.4,.02)); h=np.convolve(h,np.ones(5)/5,"same"); return e[h.argmax()]+.01
zz=np.arange(.2,.651,.05); RG=np.array([peak(GR[G["ridge"]&(abs(G["z"]-a)<.02)&(G["r"]<21.8)&(GR>1.05)]) for a in zz]); print("red sequence g - r at z",np.round(zz,2),np.round(RG,2)); isred=G["ridge"]&(GR>np.interp(G["z"],zz,RG)-.2)
lm=.4*(DM(G["z"])-G["r"])+np.where(isred,np.interp(G["z"],ZG,Lr),np.minimum(np.interp(G["z"],ZG,Lb)+np.interp(G["z"],ZG,Lc)*(RI-.4),np.interp(G["z"],ZG,Lr)))
# the galaxies in both lists: does the faint list give the bright list's masses?
i=np.flatnonzero(rg<20.8)[np.isfinite(d)]; jb=j[np.isfinite(d)]; r2=red[jb]&(z[jb]>.2)&(z[jb]<.6); m=.4*(DM(z[jb])-rg[i])+np.interp(z[jb],ZG,Lr); print("red galaxies in both lists: log M* here minus LePhare",pc((m-B["lm"][jb])[r2]))
A1,A2=777.,777.; print("red galaxies per Mpc^3 and 0.5 dex (1e-3), both lists, area taken as 777 deg^2 (steady numbers = consistent masses and redshifts):")
for a in np.arange(.2,.65,.05): print(f"   z {a:.2f}-{a+.05:.2f}",[round(float(((isred&(G['z']>a)&(G['z']<a+.05)&(lm>=lo)&(lm<lo+.5)).sum()/A1+(red&(z>a)&(z<a+.05)&(B['lm']>=lo)&(B['lm']<lo+.5)).sum()/1006.*1.0)/vol(a,a+.05,1.)*1e3),3) for lo in (10.,10.5,11.)])
eps=np.hypot(G["e1"],G["e2"]); lens=isred&(G["w"]>0)&(eps>=.05)&(eps<=.95)&(G["r"]<22.5); s2=np.clip(1/np.maximum(G["w"],1e-3)-.255**2,0,None)                                                      # shape measurement error per component, from the lensfit weight
for lo,a,c in ((10.,.30,.45),(10.5,.30,.50),(11.,.35,.55),(11.,.35,.6)): q=lens&(lm>=lo)&(lm<lo+.5)&(G["z"]>a)&(G["z"]<c); print(f"lenses log M* {lo}-{lo+.5} z {a}-{c}: {q.sum()}, median r {np.median(G['r'][q]):.2f}, <eps^2> {np.mean(eps[q]**2):.4f}, part of it from measurement error {2*np.mean(s2[q])/np.mean(eps[q]**2):.3f}")
np.savez(W+"/ml.npz",ZG=ZG,Lr=Lr,Lb=Lb,Lc=Lc,zz=zz,RG=RG)
# neighbours: 0 bright list (own redshift), 1 red with colour redshift, 2 all others with the catalogue's Z_B
F=np.load(W+"/gold_deep.npy",mmap_mode="r"); f=(F["MAG_GAAP_r"]>10)&(F["MAG_GAAP_r"]<30)&(F["MAG_GAAP_i"]>10)&(F["MAG_GAAP_i"]<30)&(F["Z_B"]<1.3); fr=(F["MAG_AUTO"]-F["EXTINCTION_r"]).astype("f4"); f&=fr<24.5
n=[len(B),len(G),int(f.sum())]; N=np.zeros(sum(n),dtype=[("ra","f8"),("dec","f8"),("z","f4"),("r","f4"),("ri","f4"),("red","?"),("cl","i1"),("lm","f4"),("id","i4")]); q=slice(0,n[0]); N["ra"][q]=B["ra"]; N["dec"][q]=B["dec"]; N["z"][q]=z; N["r"][q]=B["r"]; N["ri"][q]=ri; N["red"][q]=red; N["lm"][q]=B["lm"]; N["id"][q]=-1
q=slice(n[0],n[0]+n[1]); u=isred&(G["r"]<22.6); N["ra"][q]=G["ra"]; N["dec"][q]=G["dec"]; N["z"][q]=np.where(u,G["z"],G["zB"]); N["r"][q]=G["r"]; N["ri"][q]=RI; N["red"][q]=u; N["cl"][q]=np.where(u,1,2); N["lm"][q]=lm; N["id"][q]=np.arange(n[1]); q=slice(n[0]+n[1],None); N["ra"][q]=F["RAJ2000"][f]; N["dec"][q]=F["DECJ2000"][f]; N["z"][q]=F["Z_B"][f]; N["r"][q]=fr[f]; N["ri"][q]=(F["MAG_GAAP_r"]-F["MAG_GAAP_i"])[f]; N["cl"][q]=2; N["id"][q]=-1
np.save(W+"/neigh.npy",N); L=np.zeros(int(lens.sum()),dtype=[("ra","f8"),("dec","f8"),("z","f4"),("lm","f4"),("r","f4"),("e1","f4"),("e2","f4"),("s2","f4"),("theta","f4"),("id","i4")])
for a in ("ra","dec","z","r","e1","e2","theta"): L[a]=G[a][lens]
L["lm"]=lm[lens]; L["s2"]=s2[lens]; L["id"]=np.flatnonzero(lens); np.save(W+"/lens.npy",L); print("neighbour candidates by class",np.bincount(N["cl"]),"lenses",len(L))
