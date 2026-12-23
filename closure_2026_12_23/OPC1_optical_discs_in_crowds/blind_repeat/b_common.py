"""Shared pieces of the second program. numpy, scipy, pandas only."""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(k,"2")
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from scipy.special import i0e,i1e,k0e,k1e
HERE=os.path.dirname(os.path.abspath(__file__))
TOP=os.path.abspath(os.path.join(HERE,"..","..",".."))
GIV=os.path.join(TOP,"_external_data","opc1","given")
C=299792.458; G=4.30091e-6            # kpc (km/s)^2 / Msun
KPC=3.0856775814913673e16             # km
FOOT={"canonical":9.3603e-11,"alt":1.1312e-10}
A0={k:v*1e-3*KPC for k,v in FOOT.items()}   # (km/s)^2 / kpc
DEC0=32.375; F_RAD=-0.0285; F_OPT=-0.0096

def unit(ra,dec):
    r,d=np.radians(ra),np.radians(dec)
    return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
def gal_unit(l,b):
    l,b=np.radians(l),np.radians(b); lcp=np.radians(122.93192); dn=np.radians(27.12825)
    sd=np.sin(dn)*np.sin(b)+np.cos(dn)*np.cos(b)*np.cos(lcp-l); d=np.arcsin(sd)
    a=np.arctan2(np.cos(b)*np.sin(lcp-l),np.cos(dn)*np.sin(b)-np.sin(dn)*np.cos(b)*np.cos(lcp-l))
    return unit(np.degrees(a)+192.85948,np.degrees(d))
APEX=gal_unit(264.02,48.25)[0]
def z_cmb(z,u): return (1+z)*(1+369.8/C*(u@APEX))-1
_z=np.linspace(0,0.4,4001); _E=1/np.sqrt(0.3*(1+_z)**3+0.7)
_d=np.r_[0,np.cumsum((_E[1:]+_E[:-1])/2)*(_z[1]-_z[0])]*C/70
def com(z): return np.interp(z,_z,_d)
def zof(d): return np.interp(d,_d,_z)
def law(b,a0): return (b+np.sqrt(b*b+4*a0*b))/2

def load_2mrs():
    t=pd.read_csv(os.path.join(TOP,"real_research","data","2mrs_catalog.csv")).dropna()
    u=unit(t.RAJ2000.values,t.DEJ2000.values); D=(t.cz.values+369.8*(u@APEX))/70
    ok=(D>5)&(D<140); u,D,K=u[ok],D[ok],t.Ktmag.values[ok]
    M=K-5*np.log10(D*1e5); return u,D,M,-0.4*(M-3.28)-0.2
def load_sdss():
    s=np.load(os.path.join(GIV,"sdss.npz")); u=unit(s["ra"],s["dec"])
    return u,z_cmb(s["z"],u),s["log_star"]
def load_radio(name): return pd.read_csv(os.path.join(GIV,f"radio_{name}.csv"))
def load_optical():
    o=pd.read_csv(os.path.join(GIV,"optical.csv"))
    ok=(o.group_mult==1)&(o.sersic<2)&(o.inc>=45)&(o.z>=.012)&(o.z<=.105)&(o.V>0)&(o.eV>0)&(o.sma_sb26>0)&(o.r_sma50>0)&(o.g_mag_sb26>0)&(o.r_mag_sb26>0)&(o.Ras>0)
    o=o[ok].copy(); u=unit(o.ra.values,o.dec.values)
    o["zc"]=z_cmb(o.z.values,u); o["D"]=com(o.zc.values)
    o["col"]=(o.g_mag_sb26-3.214*o.ebv)-(o.r_mag_sb26-2.165*o.ebv)
    r0=o.r_mag_sb26-2.165*o.ebv; DL=o.D*(1+o.zc); c=o.col.clip(0,1)
    o["log_star"]=-0.399+1.097*c+0.4*(4.65-r0+5*np.log10(DL*1e5)); o["r0"]=r0
    return o[(o.log_star>=8.5)&(o.log_star<=11.5)].reset_index(drop=True)

# ---- misses before the clean-up
GH=np.polynomial.hermite_e.hermegauss(9)
def raw_radio(t,a0):
    R=t.ring_kpc.values; lv=0
    for x,w in zip(*GH):
        b=G*(1.12*10**(t.log_star.values+0.12*x)+1.28*10**t.log_gas.values)/R**2
        lv=lv+w/GH[1].sum()*0.5*np.log10(R*law(b,a0))
    return t.log_speed.values-lv
def disc_pull(M,h,R):
    q=R/(2*h); return 2*G*M/h*q*q*(i0e(q)*k0e(q)-i1e(q)*k1e(q))/R
def raw_optical(o,a0,ls=None,dgas=0.):
    ls=o.log_star.values if ls is None else ls
    k=o.D.values/(1+o.zc.values)*1e3*np.pi/180/3600
    h=o.r_sma50.values*k/1.678; R=o.Ras.values*k
    Mg=1.33*10**(ls+np.minimum(4.7484-0.52133*ls,1)+dgas)
    b=disc_pull(10**ls,h,R)+disc_pull(Mg,2*h,R)
    return np.log10(o.V.values)-0.5*np.log10(R*law(b,a0))

# ---- terms taken out
def steps(m):
    k=np.floor(m/0.25).astype(int)
    while True:                         # steps with under 20 discs join the next one inward
        v,n=np.unique(k,return_counts=True)
        if len(v)<2 or n.min()>=20: return k
        i=n.argmin(); j=i+1 if i<len(v)/2 else i-1; k=np.where(k==v[i],v[j],k)
def mass_terms(m,k):
    X=[]
    for v in np.unique(k):
        s=k==v; X.append(s*1.)
        if s.sum()>=60: X.append(s*(m-m[s].mean()))
    return X
def poly(x,n):
    x=(x-x.mean())/x.std(); return [x**i for i in range(1,n+1)]
def robust(X,m,w0,k):
    f=np.ones(len(m))
    for _ in range(25):
        s=np.sqrt(w0*f); r=m-X@np.linalg.lstsq(X*s[:,None],m*s,rcond=1e-10)[0]
        q=np.abs(r)*np.sqrt(w0); sp=1.4826*np.median(q); f=np.minimum(1,1.5*sp/np.maximum(q,1e-12))
    sig=np.empty(len(m))
    for v in np.unique(k): sig[k==v]=1.4826*np.median(np.abs(r[k==v]))
    return r,sig
def decile(D,n=10): return np.minimum((np.argsort(np.argsort(D))*n)//len(D),n-1)
class S: pass
def prep_radio(t,raw,extra=()):
    """clean-up on all discs of one telescope"""
    mo=np.log10(1.12*10**t.log_star.values+1.28*10**t.log_gas.values); k=steps(mo)
    side=t.dec.values>DEC0; X=mass_terms(mo,k)+poly(t.usual_gas_excess.values,2)+poly(t.tilt.values,2)+poly(np.log10(t.D.values),3)
    if min(side.sum(),(~side).sum())>=60: X.append(side*1.)
    X=np.array(X+list(extra)).T; r,sig=robust(X,raw,np.ones(len(raw)),k)
    keep=np.abs(r)<3*sig; g=decile(t.D.values)*2+side; m=r.copy(); Gd=[]
    for v in np.unique(g):
        s=(g==v); m[s]-=r[s&keep].mean() if (s&keep).any() else 0; Gd.append(s*1.)
    o=S(); o.m=m; o.w=1/sig**2; o.T=np.c_[X,np.array(Gd).T]; o.keep=keep; o.D=t.D.values
    o.pos=unit(t.ra.values,t.dec.values)*o.D[:,None]; o.fit=raw-r; o.r=r; o.sig=sig; return o
def prep_optical(t,raw,extra=(),ls=None):
    ls=t.log_star.values if ls is None else ls; k=steps(ls); q=(t.Ras/t.sma_sb26).values
    w=1/((t.eV/(2.3026*t.V)).values**2+0.07**2)
    X=np.array(mass_terms(ls,k)+poly(t.inc.values,2)+poly(np.log10(t.D.values),3)+poly(q,2)+list(extra)).T
    r,sig=robust(X,raw,w,k); o=S(); o.m=r.copy(); o.w=w; o.T=X; o.keep=np.abs(r)<3*sig; o.D=t.D.values
    o.pos=unit(t.ra.values,t.dec.values)*o.D[:,None]; o.fit=raw-r; o.r=r; o.sig=1/np.sqrt(w); return o

# ---- weighted fit, errors by cubes and shuffles
NREP=150; CORN=[(0,0,0),(20,0,20),(0,20,20),(20,20,0)]
class Cubes:
    """one draw count for each cube, the same for every sample"""
    def __init__(s,seed=11,nrep=NREP): s.nrep=nrep; s.W=np.random.default_rng(seed).poisson(1.,(len(CORN),nrep,41**3)).astype(np.float32) if nrep else None
    def key(s,pos,c):
        i=np.clip(np.floor((pos+np.array(CORN[c]))/40).astype(int)+20,0,40); return i[:,0]*1681+i[:,1]*41+i[:,2]
def orth(T,w):
    Q=T*np.sqrt(w)[:,None]; n=np.sqrt((Q**2).sum(0)); Q=Q[:,n>0]/n[n>0]
    U,s,_=np.linalg.svd(Q,full_matrices=False); return U[:,s>1e-6*s[0]]
def fit(o,mask,cols,cubes=None,nshuf=200,seed=5):
    """value for each target column; draws (reps, ncol); error = larger of cubes and shuffles"""
    i=np.where(mask&o.keep)[0]; w=o.w[i]; sw=np.sqrt(w); Q=orth(o.T[i],w)
    Y=np.array([c[i] for c in cols]).T*sw[:,None]; m=o.m[i]*sw; R=Y-Q@(Q.T@Y); nc=Y.shape[1]
    A=np.linalg.inv(R.T@R); val=A@(R.T@m); out=S(); out.n=len(i); out.val=val; out.draw=None
    e=np.zeros(nc)
    if cubes is not None:
        sc=np.sqrt((R**2).sum(0)); X=np.c_[R/sc,Q]; p=X.shape[1]; XX=np.c_[X,m]; dr=[]
        for c in range(len(CORN)):
            key=cubes.key(o.pos[i],c); od=np.argsort(key,kind="stable"); kk,st=np.unique(key[od],return_index=True); st=np.r_[st,len(i)]
            B=np.array([XX[od[a:b]].T@XX[od[a:b]] for a,b in zip(st[:-1],st[1:])]).reshape(len(kk),-1)
            M=(cubes.W[c][:,kk].astype(float)@B).reshape(-1,p+1,p+1)
            dr.append(np.linalg.solve(M[:,:p,:p]+1e-3*np.eye(p),M[:,:p,p:])[:,:nc,0]/sc)
        out.draw=np.concatenate(dr); d=out.draw; e=1.4826*np.median(np.abs(d-np.median(d,0)),0); e=np.maximum(e,0); out.ecube=e
    if nshuf:
        rng=np.random.default_rng(seed); g=decile(o.D[i]); u=m*0+m
        P=np.array([shuf(g,rng) for _ in range(nshuf)]); V=A@(R.T@u[P].T); out.eshuf=V.std(1); e=np.maximum(e,out.eshuf)
    out.err=e; return out
def shuf(g,rng):
    p=np.arange(len(g))
    for v in np.unique(g): s=np.where(g==v)[0]; p[s]=rng.permutation(s)
    return p
def join(fs,j=0,scale=None):
    """join by 1/error^2 with common cubes; error = larger of common draws and plain"""
    sc=np.ones(len(fs)) if scale is None else 1/np.abs(np.array(scale)); sg=1 if scale is None else np.sign(np.array(scale))
    v=np.array([f.val[j] for f in fs])*sc*sg; e=np.array([f.err[j] for f in fs])*sc; w=1/e**2/np.sum(1/e**2)
    ep=np.sum(1/e**2)**-0.5
    if fs[0].draw is not None:
        d=sum(wi*f.draw[:,j]*s*q for wi,f,s,q in zip(w,fs,sc,sg*np.ones(len(fs)))); ep=max(ep,1.4826*np.median(np.abs(d-np.median(d)))); 
    else: d=None
    r=S(); r.val=np.array([v@w]); r.err=np.array([ep]); r.draw=None if d is None else d[:,None]; r.n=sum(f.n for f in fs); return r
def wordP(p,e): return "THE PLACE" if p>=.5 and p>=3*e else "NOT THE PLACE" if p<=.5 and p<=1-3*e else "CANNOT TELL"
def wordS(s,e): return "A STEP" if s<=-3*e else "NO STEP" if abs(s)<=2*e and s-2*e>=-0.011 else "CANNOT TELL"

# ---- samples with their neighbours joined
def ylog(n): return np.log10(1+n)
def nbar(D,cnt,use):
    c=np.polyfit(D[use],cnt[use],2); return cnt/np.maximum(np.polyval(c,D),0.1)
def samples():
    N=np.load(os.path.join(HERE,"b_neighbours.npz")); out={}
    for nm in ("fashi","alfalfa"):
        t=load_radio(nm); D=t.D.values; use=(D>=20)&(D<=120); q=dict(t=t,use=use)
        q["y"]=ylog(nbar(D,N[nm+"_cnt"],use)); q["r1000"]=N[nm+"_r1000"]; q["r500"]=N[nm+"_r500"]; out[nm]=q
        for s,d in (("near",-25),("far",25)):
            u2=use&(D+d>=13)&(D+d<=132); q["y_"+s]=ylog(nbar(D+d,N[f"{nm}_cnt_{s}"],u2)); q["use_"+s]=u2
    t=load_optical(); q=dict(t=t,use=N["optical_cov"]>=.7,y=ylog(N["optical_n"]),r1000=N["optical_r1000"],r500=N["optical_r500"])
    for s in ("near","far"): q["y_"+s]=ylog(N["optical_n_"+s]); q["use_"+s]=q["use"]&(N["optical_cov_"+s]>=.7)
    out["optical"]=q
    for q in out.values(): q["lone"]=~(q["r1000"]<1.0); q["comp"]=q["r500"]<0.5
    return out
def prep(nm,t,raw,**k): return prep_optical(t,raw,**k) if nm=="optical" else prep_radio(t,raw,**k)
def raw(nm,t,a0): return raw_optical(t,a0) if nm=="optical" else raw_radio(t,a0)
