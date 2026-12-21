"""SHO23: mass model and field of each galaxy; T = log10(g_disc/(nu g_N)) at the data radii. Writes tables/<name>.npz. No observed speed is used."""
import os,sys,time
import numpy as np, sho23_solver as S
from scipy.optimize import nnls
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,"..","SHO15_measured_kappa")); import sho15_core as c
UN=np.array([.2,.32,.5,.8,1.28]); AN=np.array([.4,.6,.9,1.35,2.025])*1e-10; TD=os.path.join(HERE,"tables")
def rows():
    """raw SPARC rows as SHO15 plus the catalogue disc length"""
    raw=c.start(); L={}
    for l in open(os.path.join(c.DATA,"SPARC_Lelli2016c.mrt")):
        w=l.split()
        if len(w)>=18 and w[1].isdigit():
            try: L[w[0]]=float(w[11])
            except ValueError: pass
    for x in raw: x["Rd"]=max(L[x["name"]],0.05)
    return raw
def used(raw): return [x for x in raw if c.good(x)]
class Model:
    def __init__(s,x,nr=160,nt=48,fzs=1.0,fzg=1.0,smooth=0.03,ft=0.5):
        R=x["R"]; s.R=R; g=s.g=S.Grid(.02*R[0],300*R[-1],nr,nt); zd=fzs*.196*x["Rd"]**.633; zg=fzg*.3; pi=np.pi
        ps=x["sb"]>0; s.Md=np.zeros((nr,nt))
        if ps.sum()>=2:
            lr=R[ps]; lS=np.log(x["sb"][ps]*1e6); out=lambda q:np.where(q<=lr[-1],np.interp(q,lr,lS),lS[-1]-(q-lr[-1])/x["Rd"])
            s.Md=g.mass(lambda q,z:np.where(q<lr[-1]+8*x["Rd"],np.exp(out(q)-z/zd),0)/(2*zd))
        s.Mb=np.zeros((nr,nt))
        if x["b"].max()>0:
            m=np.maximum.accumulate(x["b"]*R/S.G); rr=np.concatenate([[0],R]); d=np.diff(np.concatenate([[0],m]))/(4/3*pi*np.diff(rr**3)); d=np.append(d,0)
            s.Mb=g.mass(lambda q,z:d[np.searchsorted(rr,np.sqrt(q*q+z*z),side="right")-1])
        ed=np.concatenate([[0],np.sqrt(R[1:]*R[:-1]),[R[-1]]]); n=len(R); h=ft*x["h"]; prof=1/(2*zg*np.cosh(np.clip(g.z/zg,0,60))**2)
        sig=[(g.R>=ed[k])&(g.R<ed[k+1]) for k in range(n)]; sig[-1]=np.where(g.R>=ed[n-1],np.where(g.R<=R[-1],1.,np.exp(-np.maximum(g.R-R[-1],0)/h)),0)*(g.R<R[-1]+8*h)
        M=[(q*prof*g.w).sum((2,3))*1e6 for q in sig]; B=np.array([g.gplane(g.newton(m),R)*R for m in M]).T        # per 1 Msun/pc^2
        y=x["g"]; cn=np.maximum(np.linalg.norm(B,axis=0),1e-30); A=B; t=y; ref=max(np.sqrt((y**2).mean()),1e-9); S0=max(x["S0"],1e-3)
        if smooth and n>=3:
            D=np.zeros((n-2,n)); i=np.arange(n-2); D[i,i]=1; D[i,i+1]=-2; D[i,i+2]=1; A=np.vstack([B,smooth*ref/S0*D]); t=np.concatenate([y,np.zeros(n-2)])
        cn=np.linalg.norm(A,axis=0)
        if (y>0).any():
            try: w=nnls(A/cn,t,maxiter=500*n)[0]/cn
            except RuntimeError:
                from scipy.optimize import lsq_linear
                w=lsq_linear(A/cn,t,bounds=(0,np.inf),max_iter=10000).x/cn
        else: w=np.zeros(n)
        s.sig=w; s.Mg=np.tensordot(w,np.array(M),1); s.gc=[g.gplane(g.newton(m),R) for m in (s.Mg,s.Md,s.Mb)]; s.P=None
        s.mass_ratio=2*s.Mg.sum()/max(1.33e9*x["MHI"],1)
        b=y+.5*x["d"]+.7*x["b"]; s.recon=(s.gc[0]+.5*s.gc[1]+.7*s.gc[2])*R/np.where(b==0,1e-9,b)-1
    def T(s,U,a,eq="aqual",law="simple"):
        M=s.Mg+U*s.Md+1.4*U*s.Mb; a0=a/S.ACC; gN=s.gc[0]+U*s.gc[1]+1.4*U*s.gc[2]; res=0
        if eq=="aqual": s.P,res,_=s.g.aqual(M,a0,law,P=s.P); P=s.P
        else: P=s.g.qumond(M,a0,law)
        gx=s.g.gplane(P,s.R); ok=(gx>0)&(gN>0); s.res=res
        return np.where(ok,np.log10(np.where(ok,gx,1)/np.where(ok,S.LAW[law][1](np.maximum(gN,1e-9)/a0)*gN,1)),np.nan)
def one(j):
    i,x=j; f=os.path.join(TD,x["name"]+".npz")
    if os.path.exists(f): return 0
    m=Model(x); o={}; r=[]
    def tab(**k):
        t=[]
        for u in UN:
            for a in AN: t.append(m.T(u,a,**k)); r.append(m.res)
        return np.array(t).reshape(5,5,-1)
    o["T"]=tab(); o["Tq"]=tab(eq="q"); m.P=None; two=lambda M,**k:np.array([M.T(.5,a,**k) for a in (AN[1],AN[3])])
    o["base2"]=o["T"][2][[1,3]]; m.P=None; o["Tu"]=tab(law="usual"); o["recon"]=m.recon; o["mass_ratio"]=m.mass_ratio; o["sig"]=m.sig
    for n,k in (("zs2",dict(fzs=2)),("zs05",dict(fzs=.5)),("zg2",dict(fzg=2)),("zg05",dict(fzg=.5)),("raw",dict(smooth=0)),("t1",dict(ft=1.0)),("t025",dict(ft=.25))): o[n]=two(Model(x,**k))
    if i%13==0:
        m.P=None; o["held"]=np.array([m.T(.4,1.1e-10),m.T(.63,.75e-10)]); M=Model(x,320,96); o["fine"]=np.array([M.T(.5,a) for a in (.6e-10,1.35e-10)]); o["fine_res"]=M.res
    o["res"]=max(r); np.savez_compressed(f,**{k:np.asarray(v,dtype=np.float64) for k,v in o.items()}); return 1
if __name__=="__main__":
    from multiprocessing import Pool
    os.makedirs(TD,exist_ok=True); u=used(rows()); t0=time.time(); J=sorted(enumerate(u),key=lambda j:-len(j[1]["R"]))
    with Pool(3) as p:
        for k,_ in enumerate(p.imap_unordered(one,J),1):
            if k%25==0 or k==len(J): print(k,"of",len(J),f"{time.time()-t0:.0f} s",flush=True)
