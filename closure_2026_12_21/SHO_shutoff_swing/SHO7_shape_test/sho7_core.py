"""SHO7 core: SPARC reading, laws, marginal likelihood per galaxy. Information only; kappa = 1/2 is FITTED."""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import glob, hashlib
import numpy as np
from scipy.optimize import minimize
HERE=os.path.dirname(os.path.abspath(__file__))
ROOT=os.path.abspath(os.path.join(HERE,"..","..",".."))
DATA=os.path.join(ROOT,"real_research","data")
G=6.67430e-11; C=299792458.0; MPC=3.0856775814913673e22; KPC=MPC/1e3
H0=67.4e3/MPC; RHOC=3*H0**2/(8*np.pi*G); OL=0.6847
UNIT={"canonical":C*np.sqrt(G*RHOC*OL),"alt":C*np.sqrt(G*RHOC)}   # c sqrt(G rho), m/s^2
ACC=1e6/KPC                                                       # (km/s)^2/kpc -> m/s^2
AR=dict(a=(0.05,2.0),la=(-10.6,-9.5),f=(0.01,0.15))

def T_R1(a,la0,foot,p=1.5):
    return la0-np.log10(UNIT[foot])-0.5*np.log10(30/np.pi**3)-p*np.log10(a)

# ---------------- laws: ln nu on a uniform ln s grid ----------------
LS=np.linspace(-14,14,5601); DLS=LS[1]-LS[0]; _S=np.exp(LS)
def nu_F1(s,a):
    y=np.sqrt(s); return 1+a/np.expm1(np.minimum(a*y,600))
def nu_F2(s,d): return (-np.expm1(-s**(d/2)))**(-1/d)
def nu_F3(s,n):
    ls=np.log(s); q=np.exp(n*ls); u=0.5*(q+np.sqrt(q*q+4*q))
    return np.where(n*ls>200,1.0,np.exp(np.log(u)/n-ls))
_X=np.exp(np.linspace(-9,16,20001))
def nu_F4(s,X):
    sx=_X*(1-np.exp(-(_X/X)**2)/(1+_X)); return np.exp(np.interp(np.log(s),np.log(sx),np.log(_X)))/s
LAW=dict(F1=nu_F1,F2=nu_F2,F3=nu_F3,F4=nu_F4)
_cache={}
def table(fam,p):
    k=(fam,float(p))
    if k not in _cache:
        if len(_cache)>400: _cache.clear()
        t=np.log(np.maximum(LAW[fam](_S,p),1.0)); _cache[k]=(t,np.gradient(t,DLS))
    return _cache[k]
def look(tab,ls):
    u=np.clip((ls-LS[0])/DLS,0,len(LS)-1.001); i=u.astype(np.int64); w=u-i
    return tab[0][i]*(1-w)+tab[0][i+1]*w, tab[1][i]*(1-w)+tab[1][i+1]*w

def Delta(fam,p):
    """2 Int x(1-mu)dx = 4 Int y h dy + [h^2], y = sqrt s, h = s(nu-1); inf where the tail does not converge."""
    if fam=="F3" and p<=2: return np.inf
    y=np.exp(np.linspace(-14,14,400001)) if fam!="F4" else None
    if fam=="F4":
        x=np.exp(np.linspace(-14,np.log(max(p,1)*30),400001)); g=2*x*np.exp(-(x/p)**2)/(1+x)*x
        return float(np.sum((g[1:]+g[:-1])/2)*(np.log(x[1])-np.log(x[0])))
    s=y*y
    if fam=="F1": h=p*s/np.expm1(np.minimum(p*y,700))
    elif fam=="F2":
        q=np.exp(-s**(p/2)); h=s*np.expm1(-np.log1p(-np.minimum(q,1-1e-16))/p)
    else:
        w=np.where(s>1,np.minimum(s,1e12)**(-p),0); # h = s*(((1+sqrt(1+4 w))/2)^(1/n)-1)
        z=np.where(s>1,2*w/(1+np.sqrt(1+4*w)),0); hb=s*np.expm1(np.log1p(z)/p)
        h=np.where(s>1,hb,s*(nu_F3(np.maximum(s,1e-12),p)-1))
    g=4*y*h*y; d=np.log(y[1])-np.log(y[0])
    out=float(np.sum((g[1:]+g[:-1])/2)*d)
    if fam=="F3": out+=4*(1/p)*y[-1]**(4-2*p)/(2*p-4)
    return out+float(h[-1]**2-h[0]**2)

# ---------------- data ----------------
def load(emax=0.10,qmax=2,imin=30.0):
    meta={}; mrt=os.path.join(DATA,"SPARC_Lelli2016c.mrt")
    for L in open(mrt):
        w=L.split()
        if len(w)>=18 and w[1].isdigit():
            try: meta[w[0]]=dict(D=float(w[2]),eD=float(w[3]),fD=int(w[4]),inc=float(w[5]),einc=float(w[6]),Q=int(w[17]))
            except ValueError: pass
    files=sorted(glob.glob(os.path.join(DATA,"sparc_data","*_rotmod.dat")))
    h=hashlib.sha256()
    for f in files: h.update(open(f,"rb").read())
    gal=[]
    for f in files:
        n=os.path.basename(f)[:-11]; m=meta[n]
        if m["Q"]>qmax or m["inc"]<imin: continue
        d=np.loadtxt(f,ndmin=2)[:,:6]; R,V,e,vg,vd,vb=d.T
        b=vg*np.abs(vg)+0.5*vd**2+0.7*vb**2
        k=(R>0)&(V>0)&(e/np.maximum(V,1e-9)<=emax)&(b>0)
        if k.sum()==0: continue
        gal.append(dict(name=n,R=R[k],V=V[k],e=e[k],g=(vg*np.abs(vg))[k],d=vd[k]**2,b=vb[k]**2,**m))
    info=dict(n_files=len(files),sha256_rotmod_concatenated=h.hexdigest(),
              sha256_table=hashlib.sha256(open(mrt,"rb").read()).hexdigest(),n_gal=len(gal),n_pts=int(sum(len(x["R"]) for x in gal)),
              n_bulge=int(sum(x["b"].max()>0 for x in gal)))
    return gal,info

class Pack:
    def __init__(s,gal,Yc=0.5,wY=0.10):
        s.gal=gal; s.N=len(gal); n=np.array([len(x["R"]) for x in gal]); s.n=n
        s.st=np.concatenate([[0],np.cumsum(n)[:-1]]); s.id=np.repeat(np.arange(s.N),n)
        cat=lambda k:np.concatenate([x[k] for x in gal])
        s.R=cat("R"); s.V=cat("V"); s.e=cat("e"); s.g=cat("g")/s.R*ACC; s.d=cat("d")/s.R*ACC; s.b=cat("b")/s.R*ACC
        one=lambda k:np.array([x[k] for x in gal],float)
        s.sD=np.sqrt(np.log1p((one("eD")/one("D"))**2)); s.i0=np.radians(one("inc")); s.ei=np.radians(one("einc"))
        s.wl=wY*np.log(10); s.Yc=Yc; s.lR=np.log(s.R/ACC)
        s.t=np.zeros((s.N,4))
    def pred(s,t,tab,la0,jac=True):
        id=s.id
        yd=(s.Yc*np.exp(s.wl*t[:,0]))[id]*s.d; yb=(1.4*s.Yc*np.exp(s.wl*t[:,1]))[id]*s.b
        gb=s.g+yd+yb; gN=np.maximum(gb,0.02*(yd+yb)+1e-16)
        ln=np.log(gN); nu,sl=look(tab,ln-la0*np.log(10))
        inc=np.maximum(s.i0+s.ei*t[:,3],0.05)
        lv=0.5*(ln+nu+s.lR)+(0.5*s.sD*t[:,2]+np.log(np.abs(np.sin(inc)))-np.log(np.sin(s.i0)))[id]
        V=np.exp(lv)
        if not jac: return V
        q=0.5*(1+sl)*s.wl/gN*V
        return V,(q*yd,q*yb,0.5*V*s.sD[id],V*(s.ei/np.tan(inc))[id])
    def m2lnL(s,tab,la0,sig,it=30,tol=1e-4,logdet=True,t=None):
        """-2 ln L per galaxy, nuisances integrated by Laplace (logdet) or profiled."""
        t=s.t if t is None else t; w=1/sig; add=np.add.reduceat
        def c2(t):
            V=s.pred(t,tab,la0,False); return add(((s.V-V)*w)**2,s.st)+(t**2).sum(1)
        for k in range(it):
            V,J=s.pred(t,tab,la0); r=(s.V-V)*w; J=[j*w for j in J]
            c=add(r*r,s.st)+(t**2).sum(1)
            H=np.empty((s.N,4,4)); g=np.empty((s.N,4))
            for i in range(4):
                g[:,i]=add(J[i]*r,s.st)-t[:,i]
                for j in range(i+1): H[:,i,j]=H[:,j,i]=add(J[i]*J[j],s.st)
            H[:,range(4),range(4)]+=1
            dt=np.linalg.solve(H,g[...,None])[...,0]; dt=dt*np.minimum(1,4/np.maximum(np.linalg.norm(dt,axis=1),1e-12))[:,None]  # shorten, never bend, the step
            if (g*dt).sum(1).max()<tol: break
            tn=t+dt; cn=c2(tn)
            for h in range(9):
                bad=cn>c+1e-9
                if not bad.any(): break
                dt=np.where(bad[:,None],dt/3,dt); tn=t+dt; cn=c2(tn)
            t=np.where((cn>c+1e-9)[:,None],t,tn)
            if (cn>c+1e-9).all(): break
        s.t=t; s.last=(c,H)
        return c+add(2*np.log(sig),s.st)+(np.linalg.slogdet(H)[1] if logdet else 0)
    def sig(s,mode,f=0.0):
        if mode=="f": return np.sqrt(s.e**2+(f*s.V)**2)
        if mode=="abs5": return np.sqrt(s.e**2+25.0)
        return s.e.copy()

def best(P,fam="F1",mode="f",x0=(0.95,-9.95,0.06),box=(0.05,2.0),logdet=True,w=None):
    """direct maximum of the marginal likelihood, Nelder-Mead"""
    def fn(x):
        if not(box[0]<=x[0]<=box[1] and -10.6<=x[1]<=-9.5 and (mode!="f" or 0.01<=x[2]<=0.15)): return 1e9+1e6*np.sum(np.abs(x))
        L=P.m2lnL(table(fam,x[0]),x[1],P.sig(mode,x[2] if mode=="f" else 0),logdet=logdet)
        return L.sum() if w is None else (L*w).sum()
    k=3 if mode=="f" else 2; x0=np.array(x0[:k]); st=np.array([0.15,0.05,0.01])[:k]
    sim=np.vstack([x0]+[x0+st[i]*np.eye(k)[i] for i in range(k)])
    r=minimize(fn,x0,method="Nelder-Mead",options=dict(initial_simplex=sim,xatol=1e-3,fatol=1e-2,maxfev=400))
    return r.x,r.fun

def make_mock(P,a,a0,f,rng,ar=0.0,fam="F1"):
    """same galaxies; nuisances from the priors; noise errV + fraction f, optional AR(1) along radius"""
    t=rng.standard_normal((P.N,4)); V=P.pred(t,table(fam,a),np.log10(a0),False)
    z=rng.standard_normal(len(V))
    if ar>0:
        for s0,n in zip(P.st,P.n):
            for j in range(s0+1,s0+n): z[j]=ar*z[j-1]+np.sqrt(1-ar*ar)*z[j]
    Q=Pack(P.gal,P.Yc); Q.V=np.maximum(V+z*np.sqrt(P.e**2+(f*V)**2),2.0); return Q

def binned(P,rng=None,nb=0,edges=np.arange(-12.2,-8.4,0.2),w0=None):
    """route 2: median log g_obs in bins of log gN at the prior centre; returns (a, la0) and bootstrap draws"""
    gN=P.g+P.Yc*P.d+1.4*P.Yc*P.b; go=P.V**2/P.R*ACC; x=np.log10(gN); y=np.log10(go)
    ib=np.digitize(x,edges); K=[k for k in np.unique(ib) if (ib==k).sum()>=20 and len(np.unique(P.id[ib==k]))>=5]
    def med(ids):
        m=[]
        for k in K:
            s=ib[ids]==k; m.append((np.median(x[ids][s]),np.median(y[ids][s])) if s.sum()>2 else (np.nan,np.nan))
        return np.array(m)
    def fit(m,err):
        ok=np.isfinite(m[:,0])
        def c(p):
            if not(0.05<=p[0]<=3 and -10.8<p[1]<-9.2): return 1e9
            q=look(table("F1",p[0]),(m[ok,0]-p[1])*np.log(10))[0]/np.log(10)
            return (((m[ok,1]-m[ok,0]-q)/err[ok])**2).sum()
        return minimize(c,(0.9,-9.95),method="Nelder-Mead",options=dict(xatol=1e-3,fatol=1e-3)).x
    allp=np.arange(len(x)); m0=med(allp)
    if nb==0: return fit(m0,w0),None,None
    pts=[np.flatnonzero(P.id==i) for i in range(P.N)]
    B=[med(np.concatenate([pts[i] for i in rng.integers(0,P.N,P.N)])) for _ in range(nb)]
    err=np.maximum(np.nanstd(np.array(B)[:,:,1]-np.array(B)[:,:,0],axis=0),0.01)
    return fit(m0,err),np.array([fit(b,err) for b in B]),err
