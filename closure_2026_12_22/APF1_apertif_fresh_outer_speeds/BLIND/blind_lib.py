"""Blind second reader of APF1: own library. Thin-disc pull by the Abel form (Binney & Tremaine),
forecasts, matching, likelihood, made-up samples."""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(k,"1")
import numpy as np, json, csv
from scipy.special import iv, kv
from scipy.optimize import minimize_scalar
B="BLIND_FOLDER"
GIV=B+"/given/"; WORK=B+"/work/"
SGA="REPO/_external_data/dtf1_desi_tf/sga.csv"
G=4.30091727e-6          # kpc (km/s)^2 / Msun
KPC=3.0856775814913673e19 # m
A0={"canonical":9.36e-11,"alt":1.13e-10}
def a0_kms(a): return a*KPC/1e6    # (km/s)^2/kpc
LN10=np.log(10.)
H0=70.; RHOC=3*(H0/1000.)**2/(8*np.pi*G)  # Msun/kpc^3
COLD=5.41/6.41

# ---------- tables
def read_viz(fn):
    rows=[]; hdr=None; state=0
    for l in open(fn,encoding="utf-8",errors="replace"):
        l=l.rstrip("\n")
        if l.startswith("#") or not l.strip(): continue
        p=l.split("\t")
        if hdr is None: hdr=[q.strip() for q in p]; continue
        if state<2: state+=1; continue
        rows.append({h:(q.strip()) for h,q in zip(hdr,p)})
    return rows
def fl(s):
    try: return float(s)
    except: return np.nan

# ---------- disc pulls
_x,_w=np.polynomial.legendre.leggauss(400)
_th=(np.pi/4)*(_x+1); _wt=(np.pi/4)*_w
def v2_thin(Rn,Sn,R):
    """circular V^2 of a thin disc, piecewise-linear surface density Sn (Msun/kpc^2) at nodes Rn (kpc), last node zero."""
    Rn=np.asarray(Rn,float); Sn=np.asarray(Sn,float); assert Sn[-1]==0.
    s=np.diff(Sn)/np.diff(Rn); a=np.maximum(R*np.sin(_th),1e-9)[:,None]
    hi=np.maximum(Rn[1:][None,:],a); lo=np.maximum(Rn[:-1][None,:],a)
    H=(s[None,:]*(np.arccosh(hi/a)-np.arccosh(lo/a))).sum(1)
    return -4*G*np.sum(_wt*(R*np.sin(_th))**2*H)
def v2_expo(M,Rd,R):
    y=R/(2*Rd); 
    return 2*G*M/Rd*y*y*(iv(0,y)*kv(0,y)-iv(1,y)*kv(1,y))
def gas_nodes(rk,sig,taper="linear"):
    """rk kpc ring centres, sig Msun/pc2 (already with helium). inner flat; outer: tapers to zero in one more ring step"""
    rk=np.asarray(rk,float); sig=np.maximum(np.asarray(sig,float),0)*1e6
    step=np.median(np.diff(rk)) if len(rk)>1 else rk[0]
    if taper=="linear":
        return np.r_[0.,rk,rk[-1]+step], np.r_[sig[0],sig,0.]
    if taper=="cut":
        return np.r_[0.,rk,rk[-1]+0.5*step,rk[-1]+0.51*step], np.r_[sig[0],sig,sig[-1],0.]
    if taper=="expo":   # exponential fall-off carried on out to 4 lengths
        if len(rk)>2 and sig[-1]>0 and sig[-3]>sig[-1]: h=(rk[-1]-rk[-3])/np.log(sig[-3]/sig[-1])
        else: h=step
        h=min(h,4*step); e=rk[-1]+h*np.array([.25,.5,.75,1,1.5,2,2.5,3,4,5])
        return np.r_[0.,rk,e,e[-1]+h], np.r_[sig[0],sig,sig[-1]*np.exp(-(e-rk[-1])/h),0.]
def mass_nodes(Rn,Sn):
    m=0.
    for r0,r1,s0,s1 in zip(Rn[:-1],Rn[1:],Sn[:-1],Sn[1:]):
        k=(s1-s0)/(r1-r0); m+=2*np.pi*((s0-k*r0)*(r1**2-r0**2)/2+k*(r1**3-r0**3)/3)
    return m

# ---------- halos
_ht=np.array([[float(q) for q in r] for r in list(csv.reader(open(GIV+"halo_table.csv")))[1:]])
def logM200_counted(lm): return np.interp(lm,_ht[:,0],_ht[:,1])
def moster13(lms):
    """Moster+2013 z=0, from memory: M1=11.590, N=0.0351, beta=1.376, gamma=0.608; stellar mass -> halo mass."""
    g=np.linspace(9.5,15.5,1201); x=10**(g-11.590); ms=g+np.log10(2*0.0351/(x**-1.376+x**0.608))
    return np.interp(lms,ms,g)
def behroozi19(lms):
    """Behroozi+2019 z=0 (UniverseMachine, 'true' central+sat fit) from memory: M1=12.035, eps=-1.435, alpha=1.963, beta=0.482, delta=0.411, gamma=10^-1.034"""
    g=np.linspace(9.5,15.5,1201); x=g-12.035
    ms=12.035-1.435-np.log10(10**(-1.963*x)+10**(-0.482*x))+10**(-1.034)*np.exp(-0.5*(x/0.411)**2)
    return np.interp(lms,ms,g)
def v2_nfw(lm200,r,dc=0.):
    M=10**lm200; R200=(3*M/(4*np.pi*200*RHOC))**(1/3.); c=5.71*(M/(2e12/0.7))**-0.084*10**dc
    m=lambda q: np.log1p(q)-q/(1+q)
    return COLD*G*M*m(c*r/R200)/m(c)/r
class S: pass
def forecast(kind,s,dD=0.,ds=0.,dg=0.,dh=0.):
    """log10 V and log10 M_ordinary, with shifts in dex of distance, star mass, gas mass, halo mass."""
    r=s.r*10**dD; b=s.ug*10**(dD+dg)+s.us*10**(dD+ds)
    Ms=s.Ms*10**(2*dD+ds); Mg=s.Mg*10**(2*dD+dg); lm=np.log10(Ms+Mg)
    if kind[0]=="law":
        v2=(b+np.sqrt(b*b+4*a0_kms(kind[1])*r*b))/2
    else:
        if kind[0]=="counted": lh=logM200_counted(lm)
        elif kind[0]=="tuned": lh=logM200_counted(lm)+0.21-0.32*(lm-10)
        elif kind[0]=="moster": lh=moster13(np.log10(Ms))
        elif kind[0]=="behroozi": lh=behroozi19(np.log10(Ms))
        elif kind[0]=="lightgas": lh=logM200_counted(lm)-kind[1]*np.where(Mg/(Ms+Mg)>0.5,1.,0.)
        elif kind[0]=="shift": lh=logM200_counted(lm)+kind[1]
        v2=b+v2_nfw(lh+dh,r)
    return 0.5*np.log10(v2),lm

# ---------- likelihood
PRI=dict(ds=0.10,dg=0.04,dD=0.02,dh=0.10)
ERR=dict(inc=5.,ds=0.15,dg=0.05,vfloor=3.3)
def ingredients(kind,s):
    lv,lm=forecast(kind,s); h=0.01
    d={}
    for k in ("dD","ds","dg","dh"):
        if k=="dh" and kind[0]=="law": d[k]=np.zeros_like(lv); continue
        d[k]=-(forecast(kind,s,**{k:h})[0]-forecast(kind,s,**{k:-h})[0])/(2*h)
    y=np.log10(s.V)-lv
    eV=np.maximum(s.eV,ERR["vfloor"])/(s.V*LN10)
    ei=np.deg2rad(ERR["inc"])/np.tan(np.deg2rad(s.inc))/LN10
    sig2=eV**2+ei**2+(d["dD"]*s.sD)**2+(d["ds"]*ERR["ds"])**2+(d["dg"]*ERR["dg"])**2
    U=np.stack([d[k]*PRI[k] for k in ("ds","dg","dD","dh")],1)
    return y,lm-10,sig2,U
def _pieces(sc,sig2,U,Y):
    w=1/(sig2+sc*sc); UW=U*w[:,None]; K=np.eye(U.shape[1])+U.T@UW
    L=np.linalg.cholesky(K); Z=np.linalg.solve(L,UW.T@Y)
    Q=(Y*w[:,None]).T@Y-Z.T@Z
    return Q,-np.log(w).sum()+2*np.log(np.diag(L)).sum()
def fit(y,x,sig2,U,smax=0.4,fixs=None):
    n=len(y); Y=np.stack([y,np.ones(n),x],1); LP=n*np.log(2*np.pi)
    def m0(sc): Q,ld=_pieces(sc,sig2,U,Y); return Q[0,0]+ld+LP
    def m1(sc):
        Q,ld=_pieces(sc,sig2,U,Y); be=np.linalg.solve(Q[1:,1:],Q[1:,0]); return Q[0,0]-Q[0,1:]@be+ld+LP
    if fixs is None:
        s1=minimize_scalar(m1,bounds=(0,smax),method="bounded",options=dict(xatol=2e-4)).x
        s0=minimize_scalar(m0,bounds=(0,smax),method="bounded",options=dict(xatol=2e-4)).x
    else: s0=s1=fixs
    Q,ld=_pieces(s1,sig2,U,Y); C=np.linalg.inv(Q[1:,1:]); be=C@Q[1:,0]
    return dict(A=be[0],B=be[1],eA=C[0,0]**.5,eB=C[1,1]**.5,s=s1,L1=m1(s1),L0=m0(s0),s0=s0)
def grade(kind,s,**k): return fit(*ingredients(kind,s),**k)
# ---------- made-up samples of these very galaxies
def fake(kind,s,sc,rng,berkson=False):
    n=len(s.r); g=rng.standard_normal
    dD=g(n)*s.sD+g()*PRI["dD"]; ds=g(n)*ERR["ds"]+g()*PRI["ds"]; dg=g(n)*ERR["dg"]+g()*PRI["dg"]; dh=g()*PRI["dh"]
    o=S(); o.__dict__.update(s.__dict__)
    if berkson:  # truth scatters about the catalogue
        lv,_=forecast(kind,s,-dD,-ds,-dg,dh)
    else:
        lv,_=forecast(kind,s,dh=dh)
        o.r=s.r*10**dD; o.ug=s.ug*10**(dD+dg); o.us=s.us*10**(dD+ds); o.Ms=s.Ms*10**(2*dD+ds); o.Mg=s.Mg*10**(2*dD+dg)
    it=np.clip(s.inc+g(n)*ERR["inc"],5,90)
    v=10**(lv+g(n)*sc)*np.sin(np.deg2rad(it))/np.sin(np.deg2rad(s.inc))
    o.V=np.maximum(v+g(n)*np.maximum(s.eV,ERR["vfloor"]),2.)
    return o
def sub(s,m):
    o=S()
    for k,v in s.__dict__.items():
        o.__dict__[k]=v[m] if isinstance(v,np.ndarray) and len(v)==len(m) else v
    return o
