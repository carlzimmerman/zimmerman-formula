"""HFL1 P3, check A1: the angle convention, from lensing. Background galaxies around bright-sample galaxies above 10^11.2 Msun must be stretched tangentially. python3 hfl1_p3_angle_check.py WORK_DIR [flip]"""
import sys,numpy as np; from scipy.spatial import cKDTree; np.seterr(all="ignore")
W=sys.argv[1]; F=-1. if "flip" in sys.argv[2:] else 1.; C=299792.458; Z1=np.linspace(0,2,20001); e=1/np.sqrt(.31*(1+Z1)**3+.69); D1=np.r_[0,np.cumsum(.5*(e[1:]+e[:-1])*np.diff(Z1))]*C/67.
uv=lambda a,d: np.c_[np.cos(np.radians(d))*np.cos(np.radians(a)),np.cos(np.radians(d))*np.sin(np.radians(a)),np.sin(np.radians(d))]
B=np.load(W+"/bright.npy"); g=np.load(W+"/gold_r23.npy",mmap_mode="r"); g=np.array(g[(g["Z_B"]>.6)&(g["Z_B"]<1.2)&(g["weight"]>0)][["RAJ2000","DECJ2000","e1","e2","weight"]]); L=B[(B["lm"]>11.2)&(B["z"]>.1)&(B["z"]<.3)]; print("lenses",len(L),"background galaxies",len(g))
T=cKDTree(uv(g["RAJ2000"],g["DECJ2000"])); DA=np.interp(L["z"],Z1,D1)/(1+L["z"])*1e3; P=(np.argsort(np.argsort(L["ra"]))*40//len(L)); R=np.geomspace(100,500,5); S=np.zeros((40,4,3))
for a in range(0,len(L),4000):
    s=slice(a,min(a+4000,len(L))); l=T.query_ball_point(uv(L["ra"][s],L["dec"][s]),2*np.sin(500/DA[s]/2)); n=np.array([len(x) for x in l]); j=np.concatenate([np.asarray(x,int) for x in l]); i=np.repeat(np.arange(s.start,s.stop),n)
    dx=-(((g["RAJ2000"][j]-L["ra"][i])+180)%360-180)*np.cos(np.radians(L["dec"][i])); dy=g["DECJ2000"][j]-L["dec"][i]; d=np.radians(np.hypot(dx,dy))*DA[i]; k=d>100; i,j,d,dx,dy=i[k],j[k],d[k],dx[k],dy[k]; t=2*np.arctan2(dy,dx); b=np.digitize(d,R).clip(1,4)-1; w=g["weight"][j].astype("f8"); e1,e2=g["e1"][j],F*g["e2"][j]
    np.add.at(S,(P[i],b,0),-w*(e1*np.cos(t)+e2*np.sin(t))); np.add.at(S,(P[i],b,1),w*(e1*np.sin(t)-e2*np.cos(t))); np.add.at(S,(P[i],b,2),w)
def jk(f): q=np.array([f(S.sum(0)-S[k]) for k in range(40)]); return f(S.sum(0)),np.sqrt(39*q.var(0))
for n,c in (("tangential",0),("cross",1)):
    v,s=jk(lambda x: x[:,c]/x[:,2]); m,ms=jk(lambda x: x[:,c].sum()/x[:,2].sum()); print(f"{n}: by distance",np.round(v*1e3,2),"+-",np.round(s*1e3,2),f"(x 1000); all {m*1e3:.3f} +- {ms*1e3:.3f}, {m/ms:+.1f} errors")
    if c==0: a=m/ms
    else: b=m/ms
print("A1","PASS" if a>10 and abs(b)<3 else "FAIL")
