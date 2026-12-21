"""SHO15 core: SPARC reading, laws, routes A and B. Information only; kappa = 1/2 is FITTED."""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import glob
import numpy as np
from scipy.optimize import minimize, brentq
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.abspath(os.path.join(HERE,"..","..",".."))
DATA=os.path.join(ROOT,"real_research","data")
G=6.67430e-11; C=299792458.0; MPC=3.0856775814913673e22; KPC=MPC/1e3; ACC=1e6/KPC; OL=0.6847; LN10=np.log(10)
GPC=4.30091e-3                                                     # pc (km/s)^2 / Msun
def unit(foot,H0=67.4):
    rho=3*(H0*1e3/MPC)**2/(8*np.pi*G)*(OL if foot=="canonical" else 1.0); return C*np.sqrt(G*rho)
def kap(lna,foot,H0=67.4): return np.exp(lna)/unit(foot,H0)

def nu(s,law):
    if law=="simple": return 0.5*(1+np.sqrt(1+4/s))
    if law=="usual": return 1/(-np.expm1(-np.sqrt(s)))
    if law=="alpha1": return np.sqrt(1+1/s)
    raise ValueError(law)
_LS=np.linspace(-16,16,6401); _D=_LS[1]-_LS[0]; _T={}
for _l in ("simple","usual","alpha1"):
    _t=np.log(nu(np.exp(_LS),_l)); _T[_l]=(_t,np.gradient(_t,_D))
def lnnu(ls,law):
    u=np.clip((ls-_LS[0])/_D,0,len(_LS)-1.001); i=u.astype(np.int64); w=u-i; a,b=_T[law]
    return a[i]*(1-w)+a[i+1]*w, b[i]*(1-w)+b[i+1]*w

def load():
    """all 175 galaxies, raw table values"""
    meta={}
    for L in open(os.path.join(DATA,"SPARC_Lelli2016c.mrt")):
        w=L.split()
        if len(w)>=18 and w[1].isdigit():
            try: meta[w[0]]=dict(D=float(w[2]),eD=float(w[3]),fD=int(w[4]),inc=float(w[5]),einc=float(w[6]),L=float(w[7]),
                                 MHI=float(w[13]),RHI=float(w[14]),Q=int(w[17]))
            except ValueError: pass
    out=[]
    for f in sorted(glob.glob(os.path.join(DATA,"sparc_data","*_rotmod.dat"))):
        n=os.path.basename(f)[:-11]; d=np.loadtxt(f,ndmin=2); m=meta[n]
        R,V,e,vg,vd,vb,sb=d.T[:7]; k=(R>0)&(V>0)
        # gas disc scale length from M_HI and R_HI (surface density 1 Msun/pc^2 at R_HI): exp(x)/x^2 = q, x = R_HI/h > 2
        h=np.nan
        if m["RHI"]>0:
            q=m["MHI"]*1e9/(2*np.pi*(m["RHI"]*1e3)**2)
            x=brentq(lambda x:x-2*np.log(x)-np.log(q),2,60) if q>np.e**2/4 else 2.0
            h=m["RHI"]/x
        if not np.isfinite(h): h=R[-1]/3.5
        S0=m["MHI"]*1e9/(2*np.pi*(h*1e3)**2)
        out.append(dict(name=n,R=R[k],V=V[k],e=e[k],g=(vg*np.abs(vg))[k],d=vd[k]**2,b=vb[k]**2,sb=sb[k],h=h,S0=S0,**m))
    return out

BASE=dict(H0=67.4,Yd=0.5,Yb=0.7,gas=1.0,stars=1.0,dist=1.0,incshift=0.0,sigma=0.0,law="simple",geo=False,e_ext=0.0)
def prepare(raw,**kw):
    """apply the physical settings; the cuts of the routes use baseline baryons stored in g0,d0,b0"""
    o=dict(BASE,**kw); out=[]
    for x in raw:
        y=dict(x); f=o["dist"]*(73.0/o["H0"] if x["fD"]==1 else 1.0)
        i0=np.radians(x["inc"]); i1=np.radians(min(x["inc"]+o["incshift"]*x["einc"],90.0)); c=np.sin(i0)/np.sin(i1)
        y["g0"],y["d0"],y["b0"],y["Rl"]=x["g"],x["d"],x["b"],x["R"]
        y["V"]=np.sqrt((x["V"]*c)**2+o["sigma"]**2*x["R"]/x["h"]); y["e"]=x["e"]*c; y["inc"]=np.degrees(i1)
        y["ecut"]=x["e"]/x["V"]
        y["R"]=x["R"]*f; y["D"]=x["D"]*f; y["eD"]=x["eD"]*f
        y["g"]=x["g"]*f*o["gas"]; y["d"]=x["d"]*f; y["b"]=x["b"]*f; y["h"]=x["h"]*f
        y["Yd"]=o["Yd"]*o["stars"]; y["Yb"]=o["Yb"]*o["stars"]
        gN=(y["g"]+y["Yd"]*y["d"]+y["Yb"]*y["b"])/y["R"]*ACC
        y["off"]=np.zeros(len(gN))
        if o["geo"]:
            S=o["Yd"]*o["stars"]*x["sb"]+1.33*o["gas"]*x["S0"]*np.exp(-x["R"]/x["h"])
            gz=2*np.pi*GPC*S*1e3*ACC; y["off"]=0.5*np.log1p((gz/np.maximum(np.abs(gN),1e-16))**2)
        y["sN"]=o["e_ext"]**2/(1+o["e_ext"]) if o["e_ext"] else 0.0
        y["law"]=o["law"]; out.append(y)
    return out
def good(x,Qmax=2,imin=30): return x["Q"]<=Qmax and x["inc"]>=imin-1e-9
def lng(gN,off,sN,la,law):
    """ln g_pred and d ln g/d ln gN; la = ln a0"""
    l=np.log(gN); ls=l+off-la
    if sN: s=np.exp(ls); a,b=lnnu(np.log(s+sN),law); return l+a,1+b*s/(s+sN)
    a,b=lnnu(ls,law); return l+a,1+b

# ------------------------------------------------------------------ route A
CUTA=dict(fgas=0.6,gmax=3e-11,rin=0.5,nmin=3,emax=None)
def selA(gal,names=None,**cut):
    """names and point masks from raw baseline baryons (never the observed speed)"""
    c=dict(CUTA,**cut); out={}
    for x in gal:
        if x["Q"]>2 or x["inc"]<30: continue
        b=x["g"]+0.5*x["d"]+0.7*x["b"]
        k=(b>0)&(x["e"]>0)&(x["R"]>=c["rin"]*x["R"][-1])
        with np.errstate(divide="ignore",invalid="ignore"): k&=(x["g"]/b>=c["fgas"])&(b/x["R"]*ACC<c["gmax"])
        if c["emax"]: k&=(x["e"]/x["V"]<=c["emax"])
        if k.sum()>=c["nmin"]: out[x["name"]]=k
    return out
LA=np.log(10)*np.linspace(-10.9,-9.3,161); SI=np.concatenate([[0],np.geomspace(0.01,0.5,24)])
def gridA(gal,sel,mode="base",la=LA,si=SI,full=False):
    """-2 ln L per galaxy on (ln a0, s_int)"""
    D=[];S=[];nm=[]
    for x in gal:
        if x["name"] not in sel: continue
        k=sel[x["name"]]; st=x["Yd"]*x["d"][k]+x["Yb"]*x["b"][k]; b=x["g"][k]+st; gN=b/x["R"][k]*ACC; fs=np.mean(st/b); fg=np.mean(x["g"][k]/b)
        r=np.maximum(x["e"][k]/x["V"][k],0.03); w=1/r**2; w/=w.sum(); y=np.log10(x["V"][k]**2/x["R"][k]*ACC)
        p=np.array([(w*lng(gN,x["off"][k],x["sN"],a,x["law"])[0]).sum() for a in la])/LN10
        D.append((w*y).sum()-p)
        q=(w*lng(gN,x["off"][k],x["sN"],np.log(1e-10),x["law"])[1]).sum()
        ic=np.radians(x["inc"]); s2=(x["eD"]/x["D"]/LN10)**2+(2/np.tan(ic)*np.radians(x["einc"])/LN10)**2
        s2+=(q*fs*0.1)**2+(q*fg*0.1/LN10)**2+(2/LN10)**2*(w*r**2).sum()/max(1,k.sum()/3)
        S.append(s2); nm.append(x["name"])
    D=np.array(D);S=np.array(S)
    if mode=="base": v=S[:,None]+si[None]**2; L=np.log(v)[:,None,:]+D[:,:,None]**2/v[:,None,:]
    elif mode=="equal": L=(D[:,:,None]/0.1)**2
    elif mode=="median": L=np.abs(D[:,:,None])/0.1
    return (L,nm,D,S) if full else (L,nm)
def peak(T,la):
    """minimum over the second axis, then parabola in ln a0"""
    p=T.min(axis=1); i=int(np.clip(np.argmin(p),1,len(la)-2)); a,b,c=p[i-1:i+2]; den=a-2*b+c
    return la[i]+(0.5*(a-c)/den if den>0 else 0)*(la[1]-la[0])
def fitA(gal,sel,mode="base"): L,_=gridA(gal,sel,mode); return peak(L.sum(0),LA)

# ------------------------------------------------------------------ route B
class Pack:
    def __init__(s,gal,emax=0.10,sub=None,Qmax=2):
        G_=[];
        for x in gal:
            if x["Q"]>Qmax or RAWINC[x["name"]]<30 or (sub and not sub(x)): continue
            b0=x["g0"]+0.5*x["d0"]+0.7*x["b0"]; k=(x["ecut"]<=emax)&(b0>0)&(x["g"]+x["Yd"]*x["d"]+x["Yb"]*x["b"]>0)
            if k.sum()==0: continue
            G_.append((x,k))
        s.N=len(G_); s.names=[x["name"] for x,_ in G_]; n=np.array([k.sum() for _,k in G_]); s.n=n
        s.st=np.concatenate([[0],np.cumsum(n)[:-1]]); s.id=np.repeat(np.arange(s.N),n)
        cat=lambda q:np.concatenate([x[q][k] for x,k in G_]); one=lambda q:np.array([x[q] for x,_ in G_],float)
        s.R=cat("R"); s.V=cat("V"); s.e=cat("e"); s.off=cat("off"); s.g=cat("g")/s.R*ACC
        s.d=cat("d")/s.R*ACC*one("Yd")[s.id]; s.b=cat("b")/s.R*ACC*one("Yb")[s.id]
        s.sD=np.sqrt(np.log1p((one("eD")/one("D"))**2)); s.i0=np.radians(one("inc")); s.ei=np.radians(one("einc"))
        s.sN=G_[0][0]["sN"]; s.law=G_[0][0]["law"]; s.lR=np.log(s.R/ACC); s.wl=0.1*LN10; s.t=np.zeros((s.N,4)); s.Vf=s.V
    def pred(s,t,la,jac=True):
        id=s.id; yd=np.exp(s.wl*t[:,0])[id]*s.d; yb=np.exp(s.wl*t[:,1])[id]*s.b
        gN=np.maximum(s.g+yd+yb,0.02*(yd+yb)+1e-16); lg,q=lng(gN,s.off,s.sN,la,s.law)
        inc=np.maximum(s.i0+s.ei*t[:,3],0.05)
        V=np.exp(0.5*(lg+s.lR)+(0.5*s.sD*t[:,2]+np.log(np.abs(np.sin(inc)))-np.log(np.sin(s.i0)))[id])
        if not jac: return V
        z=0.5*q*s.wl/gN*V
        return V,(z*yd,z*yb,0.5*V*s.sD[id],V*(s.ei/np.tan(inc))[id])
    def m2(s,la,sig,it=40):
        w=1/sig; add=np.add.reduceat; t=s.t
        c2=lambda t:add(((s.V-s.pred(t,la,False))*w)**2,s.st)+(t**2).sum(1)
        for _ in range(it):
            V,J=s.pred(t,la); r=(s.V-V)*w; J=[j*w for j in J]; c=add(r*r,s.st)+(t**2).sum(1)
            H=np.zeros((s.N,4,4)); g=np.zeros((s.N,4))
            for i in range(4):
                g[:,i]=add(J[i]*r,s.st)-t[:,i]
                for j in range(i+1): H[:,i,j]=H[:,j,i]=add(J[i]*J[j],s.st)
            H[:,range(4),range(4)]+=1
            dt=np.linalg.solve(H,g[...,None])[...,0]; dt*=np.minimum(1,4/np.maximum(np.linalg.norm(dt,axis=1),1e-12))[:,None]
            if (g*dt).sum(1).max()<1e-4: break
            cn=c2(t+dt)
            for _ in range(9):
                bad=cn>c+1e-9
                if not bad.any(): break
                dt=np.where(bad[:,None],dt/3,dt); cn=c2(t+dt)
            ok=cn<=c+1e-9; t=np.where(ok[:,None],t+dt,t)
            if not ok.any(): break
        s.t=t; s.c=c
        return c+add(2*np.log(sig),s.st)+np.linalg.slogdet(H)[1]
    def sig(s,mode,f):
        return np.sqrt(s.e**2+(f*s.Vf)**2) if mode=="f" else np.sqrt(s.e**2+25) if mode=="abs5" else s.e.copy()
RAWINC={}
def fitB(P,mode="f",x0=(np.log(1e-10),0.05),ref="model"):
    """maximum of the marginal likelihood. ref='model': the fractional error floor is a fraction of the fitted speed, not of the
    observed one (DEPARTURES.md, item 1); two re-weighting passes. ref='obs' is the planned version."""
    k=2 if mode=="f" else 1
    def fn(x):
        if not(-25.5<x[0]<-21) or (k==2 and not 0.005<=x[1]<=0.2): return 1e9+1e5*abs(x[0]+23)
        return P.m2(x[0],P.sig(mode,x[1] if k==2 else 0)).sum()
    P.Vf=P.V
    for it in range(3 if (mode=="f" and ref=="model") else 1):
        sim=np.array([x0[:k]]+[[x0[j]+(0.1 if i==j==0 else 0.01 if i==j else 0) for j in range(k)] for i in range(k)])
        x=minimize(fn,x0[:k],method="Nelder-Mead",options=dict(initial_simplex=sim,xatol=1e-3,fatol=1e-2,maxfev=200)).x; x0=x
        if k==2 and ref=="model" and it<2: P.m2(x[0],P.sig(mode,x[1])); P.Vf=P.pred(P.t,x[0],False)
    return x
def start():
    raw=load(); RAWINC.update({x["name"]:x["inc"] for x in raw}); return raw
