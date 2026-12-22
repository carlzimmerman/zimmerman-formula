"""HFL1 P3, step 2: redshifts, star masses and colours of the KiDS galaxies on one scale, and the angle convention. No position of any neighbour is used here.
Calibrated on galaxies found both in the bright sample (r < 20, ANNz2 redshifts, LePhare masses) and in the lensing catalogue (r > 20), and on measured redshifts (DESI, GAMA).
python3 hfl1_p3_catalogue.py DATA_DIR(lensing_rar) WORK_DIR SPEC_CSV_GLOB"""
import sys,glob,warnings; warnings.filterwarnings("ignore")
import numpy as np; from astropy.io import fits; from scipy.spatial import cKDTree
P,W,SP=sys.argv[1:4]; C=299792.458; H0,OM=67.,.31; np.seterr(all="ignore")                  # the paper's cosmology
def grid(h,o): z=np.linspace(0,2,20001); e=1/np.sqrt(o*(1+z)**3+1-o); return z,np.r_[0,np.cumsum(.5*(e[1:]+e[:-1])*np.diff(z))]*C/h
Z1,D1=grid(H0,OM); Z7,D7=grid(70.,.3); DM=lambda z,Z=Z1,D=D1: 5*np.log10(np.maximum(np.interp(z,Z,D)*(1+z),1e-3))+25
uv=lambda a,d: np.c_[np.cos(np.radians(d))*np.cos(np.radians(a)),np.cos(np.radians(d))*np.sin(np.radians(a)),np.sin(np.radians(d))]
nm=lambda v: 1.4826*np.median(abs(v-np.median(v)))
b=fits.open(P+"/KiDS_DR4_brightsample.fits",memmap=True)[1].data; l=fits.open(P+"/KiDS_DR4_brightsample_LePhare.fits",memmap=True)[1].data; ok=(b["masked"]==0)&(l["MASS_BEST"]>6)&(b["zphot_ANNz2"]>.02)&(l["MAG_ABS_r"]>-26)&(l["MAG_ABS_r"]<-12)
z=np.array(b["zphot_ANNz2"],"f8")[ok]; r=np.array(b["MAG_AUTO_CALIB"],"f8")[ok]; ap=.4*(np.array(l["MAG_ABS_r"]+l["K_COR_r"],"f8")[ok]+DM(z,Z7,D7)-r)                    # aperture term: total light against the small aperture LePhare fitted
B=np.zeros(ok.sum(),dtype=[("ra","f8"),("dec","f8"),("z","f4"),("r","f4"),("lm","f4"),("ur","f4")]); B["ra"]=b["RAJ2000"][ok]; B["dec"]=b["DECJ2000"][ok]; B["z"]=z; B["r"]=r; B["lm"]=np.array(l["MASS_BEST"],"f8")[ok]+np.clip(ap,-.1,.6)+.4*(DM(z)-DM(z,Z7,D7)); B["ur"]=np.array(l["MAG_ABS_u"]-l["MAG_ABS_r"],"f8")[ok]
g=np.load(W+"/gold_r23.npy",mmap_mode="r"); k=(g["Z_B"]>.05)&(g["Z_B"]<1.)
for x in "griZYJ": k=k&(g["MAG_GAAP_"+x]>10)&(g["MAG_GAAP_"+x]<30)
g=np.array(g[k]); rg=(g["MAG_AUTO"]-g["EXTINCTION_r"]).astype("f8"); X=np.c_[tuple(g["MAG_GAAP_"+p]-g["MAG_GAAP_"+q] for p,q in ("gr","ri","iZ","ZY","YJ"))].astype("f8"); print("lensing catalogue, r < 23, good colours:",len(g)); U=uv(g["RAJ2000"],g["DECJ2000"])
def match(T,U,a=1.): d,j=cKDTree(T).query(U,distance_upper_bound=np.radians(a/3600)); i=np.flatnonzero(np.isfinite(d)); return i,j[i]
fb=np.flatnonzero(rg<20.8); i,j=match(uv(B["ra"],B["dec"]),U[fb]); i=fb[i]
S=np.concatenate([np.loadtxt(f,delimiter=",",skiprows=1,usecols=(1,2,3)) for f in sorted(glob.glob(SP))]); S=S[(S[:,2]>.02)&(S[:,2]<1.2)]; si,sj=match(uv(S[:,0],S[:,1]),U); zs=np.full(len(g),np.nan); zs[si]=S[sj,2]; print("in both lists",len(i),"; with a measured redshift",len(si))
# red galaxies: redshift = weighted mean of the 24 nearest neighbours in five colours (and, weakly, brightness) among galaxies with a known redshift: ANNz2 near r = 20 (z < 0.5), measured ones beyond
ridge=lambda X: (X[:,1]>.33)&(X[:,1]<1.25)&(X[:,0]>.95)&(X[:,0]<2.2); F=lambda i: np.c_[X[i]/np.array([.04,.03,.03,.05,.06]),rg[i]/.6]; rng=np.random.default_rng(3); print(flush=True,end="")
rb=(B["z"][j]>.05)&(B["z"][j]<.6)&ridge(X[i]); sp=si[(zs[si]>.05)&(zs[si]<1.)&(rg[si]<22.6)&ridge(X[si])]; TI=np.r_[i[rb],sp]; TZ=np.r_[B["z"][j[rb]],zs[sp]]; h=rng.random(len(TI))<.8
def knn(Ti,Tz,Q):
    d,n=cKDTree(F(Ti)).query(F(Q),k=24,workers=6); w=1/(d**2+.3); m=np.median(Tz[n],1)[:,None]; w=w*(abs(Tz[n]-m)<.08); return (w*Tz[n]).sum(1)/w.sum(1),1.4826*np.median(abs(Tz[n]-m),1),d[:,11]
HO=np.flatnonzero(~h); pz,ps,pd_=knn(TI[h],TZ[h],TI[HO]); first=HO<rb.sum(); lmH=np.r_[B["ur"][j[rb]],np.full(len(sp),9.)][HO]
for nam,c in (("ANNz2, r near 20, u-r > 1.95, z 0.2 to 0.5",first&(lmH>1.95)&(TZ[HO]>.2)&(TZ[HO]<.5)),("measured, r > 20, z 0.35 to 0.8",~first&(rg[TI[HO]]>20)&(TZ[HO]>.35)&(TZ[HO]<.8)),("measured, r > 20, z 0.2 to 0.45",~first&(rg[TI[HO]]>20)&(TZ[HO]>.2)&(TZ[HO]<.45))):
    d=((pz-TZ[HO])/(1+TZ[HO]))[c]; e=((g["Z_B"][TI[HO]]-TZ[HO])/(1+TZ[HO]))[c]; print(f"held out, {nam}: colour redshift bias {np.median(d):+.4f} scatter {nm(d):.4f} beyond 0.05: {np.mean(abs(d)>.05):.3f} n {c.sum()} | catalogue Z_B bias {np.median(e):+.4f} scatter {nm(e):.4f}")
R=np.flatnonzero(ridge(X)&(rg<22.6)); zr=np.full(len(g),np.nan); sr=np.full(len(g),9.); dr=np.full(len(g),99.); zr[R],sr[R],dr[R]=knn(TI,TZ,R); print("colours of an old galaxy, r < 22.6:",len(R))
def rob(A,y,s):
    w=np.ones(len(y))
    for _ in range(8): c=np.linalg.lstsq(A*w[:,None],y*w,rcond=None)[0]; w=1/np.sqrt(1+((y-A@c)/s)**2)
    return c
# star mass per light and rest-frame colour from the same colours, trained on the galaxies in both lists
def q3(X,z): u=np.c_[X[:,:4]-np.array([1.3,.5,.3,.2]),z-.35]; return np.c_[np.ones(len(u)),u,u**2,*(u[:,[a]]*u[:,[c]] for a in range(4) for c in range(a+1,5)),u[:,[4]]**3,u[:,[0]]*u[:,[4]]**2]
yy=B["lm"][j]-.4*(DM(B["z"][j])-B["r"][j]); f=rng.random(len(i))<.7; good=(np.abs(X[i,0]-1.1)<1)&(B["z"][j]>.05)&(B["z"][j]<.6); cm=rob(q3(X[i],B["z"][j])[f&good],yy[f&good],.12); cu=rob(q3(X[i],B["z"][j])[f&good],B["ur"][j][f&good],.15); t=good&~f
d=q3(X[i],B["z"][j])[t]@cm-yy[t]; print(f"held out, same redshift: star mass per light {np.median(d):+.3f} +- {nm(d):.3f} dex"); d=q3(X[i],B["z"][j])[t]@cu-B["ur"][j][t]; print(f"held out, same redshift: u-r {np.median(d):+.3f} +- {nm(d):.3f}")
useR=np.isfinite(zr)&(sr<.06)&(dr<6)&(zr>.1)&(zr<.95); zf=np.where(useR,zr,g["Z_B"]); q=q3(X,np.clip(zf,.05,.75)); ur=q@cu; lm=q@cm+.4*(DM(np.clip(zf,.02,1.2))-rg)
G=np.zeros(len(g),dtype=[("ra","f8"),("dec","f8"),("z","f4"),("zs","f4"),("zB","f4"),("r","f4"),("lm","f4"),("ur","f4"),("e1","f4"),("e2","f4"),("w","f4"),("theta","f4"),("qse","f4"),("fit","i2"),("ridge","?"),("nd","f4"),("p1","f4"),("p2","f4")])
for a,c in (("ra","RAJ2000"),("dec","DECJ2000"),("zB","Z_B"),("e1","e1"),("e2","e2"),("w","weight"),("theta","THETA_J2000"),("fit","fitclass"),("nd","neighbour_distance"),("p1","PSF_e1"),("p2","PSF_e2")): G[a]=g[c]
G["z"]=zf; G["zs"]=zs; G["r"]=rg; G["lm"]=lm; G["ur"]=ur; G["qse"]=g["B_WORLD"]/g["A_WORLD"]; G["ridge"]=useR
inb=np.zeros(len(g),bool); inb[i]=True; print("removed from the faint list because the bright list has them:",inb.sum()); G=G[~inb]; np.save(W+"/gold.npy",G); np.save(W+"/bright.npy",B)
s=(G["r"]<21.5)&(np.hypot(G["e1"],G["e2"])>.2)&(G["qse"]<.8)&(G["w"]>0); pa=np.degrees(.5*np.arctan2(G["e2"][s],G["e1"][s]))
for n_,v in (("theta",G["theta"][s]),("90 + theta",90+G["theta"][s]),("90 - theta",90-G["theta"][s])): print(f"lensfit angle against {n_:11s} mean cos 2(difference) {np.cos(2*np.radians(pa-v)).mean():+.3f}")
d=(i,j); dl=G["lm"][:0]; ii=i[(B["z"][j]>.2)&(B["z"][j]<.5)]; jj=j[(B["z"][j]>.2)&(B["z"][j]<.5)]; print("same galaxy, own redshifts: log M* faint minus bright list",np.round(np.percentile(lm[ii]-B["lm"][jj],[16,50,84]),3),"u-r",np.round(np.percentile(ur[ii]-B["ur"][jj],[16,50,84]),3),"red by bright / by faint",round(np.mean(B["ur"][jj]>1.95),3),round(np.mean(ur[ii]>1.95),3))
for a,c in ((.2,.3),(.3,.4),(.4,.5),(.5,.6),(.6,.7),(.7,.8)):
    for lo,hi in ((10,10.5),(10.5,11),(11,11.5)):
        n=(G["z"]>a)&(G["z"]<c)&(G["lm"]>=lo)&(G["lm"]<hi)&(G["r"]<22.5); red=n&(G["ur"]>1.95)&G["ridge"]; bb=(B["z"]>a)&(B["z"]<c)&(B["lm"]>=lo)&(B["lm"]<hi); print(f"  z {a}-{c} log M* {lo}-{hi}: faint list {n.sum():7d}, red {red.sum():7d} (median r {np.median(G['r'][red]) if red.any() else 0:.2f}); bright list {bb.sum():6d}, red {(bb&(B['ur']>1.95)).sum():6d}")
