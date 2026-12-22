"""Second reader's own program for lane RIP1 (blind). Data, curves, likelihood, fit."""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import numpy as np, glob
from scipy.linalg import solve_triangular
from scipy.optimize import minimize
from scipy.special import gammaln
HERE=os.path.dirname(os.path.abspath(__file__)); GIV=os.path.join(HERE,"..","given")
KPC=3.0856775814913673e19
A0={"canonical":9.36e-11,"alt":1.13e-10}
def a0kms(a): return a*KPC/1e6            # (km/s)^2 per kpc
SM=0.11*np.log(10); SG=0.10*np.log(10); NU=7.0

def table1():
    T={}
    L=open(os.path.join(GIV,"SPARC_Lelli2016c.mrt")).read().splitlines()
    last=max(i for i,l in enumerate(L) if l.startswith("-----"))
    for l in L[last+1:]:
        w=l.split()
        if len(w)<18: continue
        T[w[0]]=dict(type=int(w[1]),D=float(w[2]),eD=float(w[3]),fD=int(w[4]),inc=float(w[5]),L36=float(w[7]),
             Reff=float(w[9]),Rd=float(w[11]),SBd=float(w[12]),MHI=float(w[13]),RHI=float(w[14]),Vf=float(w[15]),Q=int(w[17]),ref=w[18] if len(w)>18 else "")
    return T

def load(rmin=0.5, rmax=None, qmax=2, incmin=30., incmax=91., Dmax=1e9, nmin=6, nobulge=False, first_cut=None):
    """used points: r >= rmin*Rdisk, Vobs>0"""
    T=table1(); G=[]
    for n in sorted(T):
        t=T[n]
        if t["Q"]>qmax or t["inc"]<incmin or t["inc"]>incmax or t["D"]>=Dmax: continue
        f=os.path.join(GIV,"sparc_data",n+"_rotmod.dat")
        if not os.path.exists(f): continue
        d=np.atleast_2d(np.loadtxt(f))
        if nobulge and np.any(d[:,5]!=0): continue
        k=(d[:,0]>=rmin*t["Rd"])&(d[:,1]>0)
        if rmax is not None: k&=d[:,0]<=rmax*t["Rd"]
        if first_cut: 
            idx=np.where(k)[0]; k[idx[:first_cut]]=False
        if k.sum()<nmin: continue
        d=d[k]
        G.append(dict(name=n,r=d[:,0],V=d[:,1],e=d[:,2],vg=d[:,3]*abs(d[:,3]),vd=d[:,4]*abs(d[:,4]),vb=d[:,5]*abs(d[:,5]),
                      psbd=d[:,6],psbb=d[:,7],**t))
    return G

def poly_smooth(x,z,deg):
    x0=x-x.mean(); X=np.vander(x0,deg+1); c,*_=np.linalg.lstsq(X,z,rcond=None); return X@c

def bary(g,ms=1.,mg=1.): return ms*(0.5*g["vd"]+0.7*g["vb"])+mg*g["vg"]
def lawV2(b,r,A): 
    b=np.maximum(b,1e-3); return 0.5*(b+np.sqrt(b*b+4*A*r*b))

def curves(g,A,ms=1.,mg=1.,degc=2):
    """returns [S, D] = ln V smooth cloud, ln V law - ln V smooth"""
    b=np.maximum(bary(g,ms,mg),1e-3); V2=lawV2(b,g["r"],A); C=V2-b
    Cs=np.exp(poly_smooth(np.log(g["r"]),np.log(C),degc))
    S=0.5*np.log(b+Cs); L=0.5*np.log(V2)
    return np.array([S,L-S])

class Sample:
    def __init__(s,G,a0,curvefun=curves,deg=2,degc=None,star=1.0,lenvar="lnr",errmult=1.0,noise_in_v=False,ykey="V",Y=None,kernel="exp",drop_err=False):
        s.G=G; s.A=a0kms(a0); s.deg=deg; degc=deg if degc is None else degc; s.noise_in_v=noise_in_v
        s.kernel=kernel; s.names=[g["name"] for g in G]; s.items=[]
        for i,g in enumerate(G):
            f=lambda ms,mg: curvefun(g,s.A,ms*star,mg,degc)
            B=f(1,1); dM=(f(np.exp(SM),1)-f(np.exp(-SM),1))/2; dG=(f(1,np.exp(SG))-f(1,np.exp(-SG)))/2
            x=np.log(g["r"]); X=np.vander((x-x.mean())/max(np.std(x),1e-9),deg+1)
            y=np.log(g[ykey]) if Y is None else Y[i]
            K=len(B); s.K=K
            M=np.column_stack([X,y]+list(B)+list(dM)+list(dG))
            u={"lnr":x,"rd":g["r"]/g["Rd"],"kpc":g["r"],"idx":np.arange(len(x),dtype=float)}[lenvar]
            dist=abs(u[:,None]-u[None,:])
            s.items.append((M,(errmult*g["e"]/g["V"])**2,dist,g["V"]))
        s.n=np.array([len(it[1]) for it in s.items]); s.p=deg+1
        s.ls=np.arange(-2.4,3.2,0.08); s.s2=np.exp(2*s.ls)
        lp=(NU/2)*np.log(NU/2)-gammaln(NU/2)-(NU/2)*np.log(s.s2)-NU/2/s.s2+np.log(2*0.08)   # IG(nu/2,nu/2) in s2, measure d ln s2
        s.lprior=lp; s.cache=None
    def setY(s,Y):
        for i,it in enumerate(s.items): it[0][:,s.p]=Y[i]
        s.cache=None
    def gram(s,sw,sc,ell):
        key=(sw,sc,ell)
        if s.cache is not None and s.cache[0]==key: return s.cache[1:]
        p=s.p; GG=[]; ld=[]
        for M,e2,dist,V in s.items:
            w2=(sw/V)**2 if s.noise_in_v else sw**2
            z=dist/ell
            R=np.exp(-z) if s.kernel=="exp" else np.exp(-0.5*z*z) if s.kernel=="gauss" else (1+1.7320508*z)*np.exp(-1.7320508*z)
            N=(sc**2)*R/np.outer(V,V) if s.noise_in_v else (sc**2)*R
            N=N+np.diag(e2+w2+1e-10)
            L=np.linalg.cholesky(N); Z=solve_triangular(L,M,lower=True,check_finite=False)
            H=Z.T@Z; Hxx=H[:p,:p]; Lx=np.linalg.cholesky(Hxx); W=solve_triangular(Lx,H[:p,p:],lower=True,check_finite=False)
            GG.append(H[p:,p:]-W.T@W); ld.append(-np.log(np.diag(L)).sum()-np.log(np.diag(Lx)).sum())
        s.cache=(key,np.array(GG),np.array(ld)); return s.cache[1:]
    def lnLg(s,a,noise,gauss=False,nuis=True):
        """per-galaxy ln L; a = coefficients of the K curves; noise=(sw,sc,ell)"""
        G,ld=s.gram(*noise); K=s.K; a=np.asarray(a,float)
        c=np.zeros(1+3*K); c[0]=1; c[1:1+K]=-a
        u1=np.zeros(1+3*K); u1[1+K:1+2*K]=a; u2=np.zeros(1+3*K); u2[1+2*K:]=a
        Gc=G@c; Q=Gc@c; m=(s.n-s.p)
        h1=Gc@u1; h2=Gc@u2; A11=(G@u1)@u1; A12=(G@u1)@u2; A22=(G@u2)@u2
        if not nuis: h1=h1*0;h2=h2*0;A11=A11*0;A12=A12*0;A22=A22*0
        s2=np.array([1.0]) if gauss else s.s2
        i=1/s2[None,:]
        B11=1+A11[:,None]*i; B22=1+A22[:,None]*i; B12=A12[:,None]*i; det=B11*B22-B12**2
        hh=(B22*h1[:,None]**2-2*B12*(h1*h2)[:,None]+B11*h2[:,None]**2)/det*i*i
        q=Q[:,None]*i-hh
        l=-0.5*q-0.5*np.log(det)-0.5*m[:,None]*np.log(s2)[None,:]+ld[:,None]-0.5*m[:,None]*np.log(2*np.pi)
        if gauss: return l[:,0]
        l=l+s.lprior; mx=l.max(1); return mx+np.log(np.exp(l-mx[:,None]).sum(1))

LO=np.log([3e-4,3e-4,0.02]); HI=np.log([0.5,0.5,5.0])
def coef_qt(p): return (p[0],p[0]*p[1])
def fit(S,gauss=False,fix_t=None,fix_ell=None,white=False,coef=None,p0=None,x0=None,bounds_ell=None,nuis=True,fast=False):
    """ML of (coefs) and noise sizes. returns dict"""
    coef=coef or coef_qt; p0=np.array([0.8,0.5]) if p0 is None else np.array(p0,float)
    lo,hi=LO.copy(),HI.copy()
    if bounds_ell: lo[2],hi[2]=np.log(bounds_ell[0]),np.log(bounds_ell[1])
    def noise(x):
        x=np.clip(x,lo,hi); 
        ell=np.exp(x[2]) if fix_ell is None else fix_ell
        return (np.exp(x[0]),0.0 if white else np.exp(x[1]),1.0 if white else ell)
    st={"p":p0}
    def inner(x,tight=False):
        nz=noise(x)
        if fix_t is None: f=lambda p:-S.lnLg(coef(p),nz,gauss,nuis).sum()
        else: f=lambda p:-S.lnLg(coef(np.r_[p[0],fix_t,p[1:]] if len(p0)>1 else p),nz,gauss,nuis).sum()
        pp=st["p"] if fix_t is None else np.delete(st["p"],1)
        r=minimize(f,pp,method="BFGS",options=dict(gtol=1e-3 if tight else 1e-2))
        st["p"]=r.x if fix_t is None else np.r_[r.x[0],fix_t,r.x[1:]]
        return r.fun
    def outer(x):
        pen=((np.clip(x,lo,hi)-x)**2).sum()*100
        return inner(x)+pen
    x0=np.log([0.02,0.04,0.3]) if x0 is None else np.array(x0,float)
    free=[0]+([] if white else [1])+([] if (white or fix_ell is not None) else [2])
    def o2(z):
        x=x0.copy(); x[free]=z; return outer(x)
    z=x0[free]; sim=np.vstack([z]+[z+0.35*np.eye(len(free))[i] for i in range(len(free))])
    r=minimize(o2,z,method="Nelder-Mead",options=dict(initial_simplex=sim,xatol=0.03 if fast else 0.01,fatol=0.02 if fast else 0.004,maxfev=60 if fast else 150))
    x=x0.copy(); x[free]=r.x; x=np.clip(x,lo,hi); F=inner(x,True)
    return dict(p=st["p"].copy(),x=x,noise=noise(x),lnL=-F,free=free,gauss=gauss,white=white,fix_ell=fix_ell,coef=coef,nuis=nuis,it=1)

def robust(S,F,noisepar=True):
    """sandwich over galaxies for all fitted numbers; returns cov_sandwich, cov_hessian, per-galaxy influence on p"""
    th=np.r_[F["p"],F["x"][F["free"]] if noisepar else []]; np_=len(F["p"]); n=len(th)
    def lg(th):
        x=F["x"].copy()
        if noisepar: x[F["free"]]=th[np_:]
        ell=np.exp(x[2]) if F["fix_ell"] is None else F["fix_ell"]
        nz=(np.exp(x[0]),0.0 if F["white"] else np.exp(x[1]),1.0 if F["white"] else ell)
        return S.lnLg(F["coef"](th[:np_]),nz,F["gauss"],F["nuis"])
    h=np.r_[np.full(np_,0.03),np.full(n-np_,0.05)]
    l0=lg(th); E=np.eye(n)*h; P=[lg(th+E[i]) for i in range(n)]; Mi=[lg(th-E[i]) for i in range(n)]
    g=np.array([(P[i]-Mi[i])/(2*h[i]) for i in range(n)]).T
    H=np.zeros((n,n))
    for i in range(n):
        H[i,i]=(P[i]+Mi[i]-2*l0).sum()/h[i]**2
        for j in range(i):
            H[i,j]=H[j,i]=(lg(th+E[i]+E[j])-lg(th+E[i]-E[j])-lg(th-E[i]+E[j])+lg(th-E[i]-E[j])).sum()/(4*h[i]*h[j])
    J=-H
    # parameters sitting on a bound have no curvature: drop them
    ok=[i for i in range(n) if J[i,i]>1e-3 and np.isfinite(J[i,i])]
    Ji=np.linalg.pinv(J[np.ix_(ok,ok)]); gg=g[:,ok]-g[:,ok].mean(0)
    infl=gg@Ji; N=len(gg)
    cs=infl.T@infl*N/(N-1.)
    return cs,Ji,infl
def summarize(S,F):
    cs,ch,infl=robust(S,F); q,t=F["p"][:2]; se=np.sqrt(cs[1,1])
    e0=np.hypot(se,.15); e1=np.hypot(se,.35); z0=t/e0; z1=(t-1)/e1
    return dict(q=float(q),eq=float(np.sqrt(cs[0,0])),t=float(t),se=float(se),se_hess=float(np.sqrt(abs(ch[1,1]))),z0=float(z0),z1=float(z1),word=word(z0,z1),lnL=float(F["lnL"]),noise=[float(v) for v in F["noise"]],ngal=len(S.items),npts=int(S.n.sum())),infl
def word(z0,z1):
    if z1>2: return "BEYOND THE LAW"
    if z0>=3 and -2<=z1<=2: return "FOLLOWS THE MATTER"
    if 2<=z0<3 and z1>=-2: return "LEANS TO FOLLOWING"
    if z0<2 and z1<=-2: return "SMOOTH"
    if z0>=2 and z1<-2: return "IN BETWEEN"
    return "NOT DECIDED"
