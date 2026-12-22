"""HFL1 P3: shared pieces of the neighbour steps (cosmology, lists, masses at the lens's redshift, windows)."""
import numpy as np; from scipy.spatial import cKDTree; np.seterr(all="ignore")
C=299792.458; Z1=np.linspace(0,2,20001); _e=1/np.sqrt(.31*(1+Z1)**3+.69); D1=np.r_[0,np.cumsum(.5*(_e[1:]+_e[:-1])*np.diff(Z1))]*C/67.; DC=lambda z: np.interp(z,Z1,D1); DM=lambda z: 5*np.log10(np.maximum(DC(z)*(1+z),1e-3))+25
uv=lambda a,d: np.c_[np.cos(np.radians(d))*np.cos(np.radians(a)),np.cos(np.radians(d))*np.sin(np.radians(a)),np.sin(np.radians(d))]
LO=[10.,10.5,11.]; ZR=[(.30,.45),(.30,.50),(.35,.50)]; ME=np.arange(9.,12.51,.5); DE=np.geomspace(40,1000,27); WB=.06; WC=(-.12,.20); NAR=(.04,(-.08,.13)); WID=(.09,(-.18,.30))                                          # mass columns, their redshifts, neighbour mass and distance bins (kpc), redshift windows / (1 + z)
def lenses(W):
    L=np.load(W+"/lens.npy"); c=np.full(len(L),-1)
    for i in range(3): c[(L["lm"]>=LO[i])&(L["lm"]<LO[i]+.5)&(L["z"]>ZR[i][0])&(L["z"]<ZR[i][1])]=i
    return L[c>=0],c[c>=0]
class Neigh:
    def __init__(s,W,zcut=True):
        N=np.load(W+"/neigh.npy",mmap_mode="r"); q=np.load(W+"/ml.npz"); s.q=q; k=np.ones(len(N),bool) if not zcut else (N["cl"]<2)&(N["z"]>.2)&(N["z"]<.62)|(N["cl"]==2)&(N["z"]>.10)&(N["z"]<.85); N=np.array(N[k]); s.N=N; s.T=cKDTree(uv(N["ra"],N["dec"]))
    def mass(s,j,z):
        """visible mass (log) if the neighbour sits at the lens's redshift z: stars, and cold gas for blue ones"""
        N,q=s.N,s.q; Lr=np.interp(z,q["ZG"],q["Lr"]); m=.4*(DM(z)-N["r"][j])+np.where(N["red"][j],Lr,np.minimum(np.interp(z,q["ZG"],q["Lb"])+q["Lc"][0]*(N["ri"][j]-.4),Lr)); b=N["cl"][j]==0; m=np.where(b,N["lm"][j]+.4*(DM(z)-DM(N["z"][j])),m)
        g=np.where(N["red"][j],0.,np.where(m<10,1.3,np.where(m<10.5,.65,np.where(m<11,.33,0.)))); return m+np.log10(1+g),m
    def window(s,j,z,wb=WB,wc=WC): d=(s.N["z"][j]-z)/(1+z); return np.where(s.N["cl"][j]<2,abs(d)<wb,(d>wc[0])&(d<wc[1]))
    def pairs(s,L,z,rmax,rmin=5.,nt=4):
        """lens index, neighbour index, distance in kpc at the lens, direction (dx east-to-west so that it matches the shape convention, dy north)"""
        DA=DC(z)/(1+z)*1e3; l=s.T.query_ball_point(uv(L["ra"],L["dec"]),2*np.sin(rmax/DA/2),workers=nt); n=np.fromiter((len(x) for x in l),int,len(l)); j=np.concatenate([np.asarray(x,int) for x in l]) if n.sum() else np.zeros(0,int); i=np.repeat(np.arange(len(L)),n)
        dx=-(((s.N["ra"][j]-L["ra"][i])+180)%360-180)*np.cos(np.radians(L["dec"][i])); dy=s.N["dec"][j]-L["dec"][i]; d=np.radians(np.hypot(dx,dy))*DA[i]; k=(d>rmin)&(s.N["id"][j]!=L["id"][i]); return i[k],j[k],d[k],dx[k],dy[k]
