"""SYN18 R4c: form A (one potential, strictly convex) in ideal exponential discs, against form Q and the round relation. Newton's method with GMRES on an (R,z) grid; far field from the round solution.
python3 -B syn18_formA.py part <y0> [n] -> $SYN18_SCRATCH/formA_<y0>_<n>.json ; show -> syn18_formA.out. Units Rd = a0 = 1. No data. Information only."""
import os,sys,json,time,numpy as np
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[v]="1"
sys.dont_write_bytecode=True; HERE=os.path.dirname(os.path.abspath(__file__)); SC=os.environ.get("SYN18_SCRATCH","/tmp"); arg=sys.argv[1:]
from scipy.interpolate import CubicSpline
from scipy.sparse.linalg import gmres,LinearOperator
from syn18_disc import rker,zprof,boost,law,law_extra,NF,LX,Pull,Matter
from syn18_round import Round,plummer,plummer_rho,FUNC,value
N=NF[1]; F=FUNC["A1"]
class Tensor:
    def __init__(s,x,Ls):
        """x: nodes used for both R and z; Ls: sizes"""
        s.x=x; n=len(x); B=CubicSpline(np.log(x),np.eye(n)); lo,hi=x[0],x[-1]; s.op=[]
        def B_(q,odd): return B(np.log(np.clip(q,lo,hi)))*np.where(q<lo,q/lo if odd else 1.,np.where(q>hi,0.,1.))[...,None]
        for l in Ls:
            t=l*l; st=.35*l; q=(np.floor(x[:,None]/st)+np.arange(-16,17)+.5)*st; w=np.where(q>0,st,0.); q=np.where(q>0,q,1.); be,bo=B_(q,0),B_(q,1)
            k0,k1,k2,k3=rker(x[:,None],q,t); wr=np.where(q<.6*st,w*11/12,w)*q; m=lambda k,b:np.einsum("ij,ijk->ik",k,b)
            R=(m(k3*wr,bo),m(k1*wr,be),m(k2*wr,bo),m(k0*wr,be)); z=x[:,None]; em,ep=np.exp(-(z-q)**2/2/t),np.exp(-(z+q)**2/2/t); c=w/np.sqrt(2*np.pi)/l
            g0=c*(em+ep); gd=c*(-(z-q)*em+(z+q)*ep)/t; ge=c*(-(z-q)*em-(z+q)*ep)/t; g2=c*(((z-q)**2/t-1)*em-((z+q)**2/t-1)*ep)/t; s.op.append((-N*t,R,(m(g0,be).T,m(gd,bo).T,m(ge,be).T,m(g2,bo).T)))
    def P(s,i,V):
        c,(k3,k1,k2,k0),(g0,gd,ge,g2)=s.op[i]; return c*np.stack([k3@V[0]@g0+k1@V[1]@gd,k2@V[0]@ge+k0@V[1]@g2])
def run(y0,n=72,h=.15,lc=30.,dl=.25,lmin=.045):
    t0=time.time(); G=Round(dl=dl,lmin=lmin,lo=.01,hi=1e4,n=200).newton(plummer_rho); r=G.r; X0=G.A(plummer(r,y0),y0); E=lambda g:g*(1-value("A",F,abs(g))); near=[i for i,l in enumerate(G.L) if l<lc]
    x=np.geomspace(.03,150.,n); T=Tensor(x,G.L[near]); R,Z=np.meshgrid(x,x,indexing="ij"); rr=np.hypot(R,Z); u=np.stack([R,Z])/rr; vec=lambda f:np.interp(np.log(rr),np.log(r),f)*u
    e=np.concatenate([np.linspace(0,14,1401)]); xm=(e[1:]+e[:-1])/2; sg=2*y0*np.exp(-xm)*xm*np.diff(e); base=[]; g0=[]; pd=[]
    for i in near:
        l=G.L[i]; p=y0*G.pn[i]+G.M[i]@X0; base.append(vec(G.Z[i]@E(p)*dl)); g0.append(vec(G.M[i]@X0)); k0,k1,_,_=rker(x[:,None],xm[None],l*l); pz,dz=zprof("exp",h,x,l); pd.append(-N*l*l*np.stack([np.outer(k1@sg,pz),np.outer(k0@sg,dz)]))
    lx=LX; mu=lambda a:value("A",F,a); hh=1e-3; base=sum(base)
    def parts(d): return [pd[i]+g0[i]+T.P(i,d) for i in near]
    def res(g):
        o=-base
        for i,q in zip(near,g): a=np.hypot(*q); o=o+T.P(i,q*(1-mu(a)))*dl
        return o
    d=np.zeros((2,)+rr.shape); sc=law_extra(y0/(1+rr**2)); hist=[]
    for it in range(12):
        g=parts(d); F0=res(g)-d; err=float((np.hypot(*F0)/sc)[rr<30].max()); hist.append(err)
        if err<2e-4: break
        C=[]
        for q in g: a=np.maximum(np.hypot(*q),1e-300); m=mu(a); C.append((1-m,-(mu(a*(1+hh))-mu(a*(1-hh)))/(2*hh*a**2),q))
        def J(v):
            v=(v.reshape(d.shape))*sc; o=v.copy()
            for i,(A,Bm,q) in zip(near,C): w=T.P(i,v); o=o-T.P(i,A*w+Bm*(q*w).sum(0)*q)*dl
            return (o/sc).ravel()
        s,info=gmres(LinearOperator((d.size,d.size),matvec=J),(F0/sc).ravel(),restart=40,maxiter=2,atol=0,**({"rtol":1e-3} if "rtol" in gmres.__doc__ else {"tol":1e-3})); d=d+s.reshape(d.shape)*sc
    q=sum(T.P(i,p*boost(np.hypot(*p)))*dl for i,p in zip(near,pd)); far=sum(G.Z[i]@(y0*G.pn[i]*boost(abs(y0*G.pn[i])))*dl for i in range(len(G.L)) if i not in near); q=q+vec(far)
    RR=np.array([.25,.5,.75,1,1.5,2,3,4,5,6,8,10.]); at=lambda f:np.interp(np.log(RR),np.log(x),f[0][:,0]); XA=at(vec(X0)+d); XQ=at(q); pl=Pull(Matter([(lambda S:2*np.exp(-S),[1,2,4,8],14.,"exp",h,0)]),RR,ngrp=1,dl=dl,lmin=lmin).pull([y0])[0]
    z1=np.array([.2,.4,.8]); iR=np.searchsorted(x,2.5); vA=np.interp(np.log(z1),np.log(x),(vec(X0)+d)[1][iR]); vQ=np.interp(np.log(z1),np.log(x),q[1][iR])
    from scipy.special import j1 as J1
    k=np.linspace(1e-4,60,40000); f=k/(1+k*k)**1.5/(1+k*h); gN=y0*np.array([np.trapz(f*J1(k*a),k) for a in RR])
    return dict(y0=y0,n=n,R=list(RR),gN=list(gN),A=list(XA),Q2=list(XQ),Q=list(pl),vertA=list(vA),vertQ=list(vQ),hist=hist,sec=time.time()-t0)
if __name__=="__main__" and arg[0]=="part":
    y0=float(arg[1]); n=int(arg[2]) if len(arg)>2 else 72; o=run(y0,n); json.dump(o,open(f"{SC}/formA_{arg[1]}_{n}.json","w")); g=np.array(o["gN"]); L=lambda e:" ".join(f"{v:+.3f}" for v in np.log10((g+np.array(e))/law(g))/2)
    print("R/Rd         "," ".join(f"{v:6.2f}" for v in o["R"]),"\nQ (disc code)",L(o["Q"]),"\nQ (this grid)",L(o["Q2"]),"\nA            ",L(o["A"]),"\nvertical extra at R=2.5, z=.2 .4 .8: A",np.round(o["vertA"],4),"Q",np.round(o["vertQ"],4),"\nNewton steps' largest error",[f"{h:.1e}" for h in o["hist"]],f"{o['sec']:.0f} s",flush=True)
