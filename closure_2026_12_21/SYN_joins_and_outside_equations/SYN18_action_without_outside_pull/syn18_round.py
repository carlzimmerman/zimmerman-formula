"""SYN18: round bodies, forms Q and A, with the size cut at L*. Units a0 = 1, any length unit. Newton's method on the full equation for form A.
python3 -B syn18_round.py -> known answers (syn18_round.out). Information only."""
import os,sys,numpy as np
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v,"1")
sys.dont_write_bytecode=True
from scipy.interpolate import CubicSpline
from syn18_point import HERE,NF,LX,value,law,law_extra,pker
FUNC={k:np.load(f"{HERE}/func_{k}.npz")["F"] for k in ("Q1","A1","Q2","A2")}
class Round:
    """radii r (log grid); matrices of P_l for sizes l >= lcut. tail: how a field continues beyond the grid (power of 1/r)"""
    def __init__(s,lcut=0.,lo=.01,hi=1e4,n=200,dl=.2,lmin=.02,lmax=None,f=1,tail=1.):
        s.r=np.geomspace(lo,hi,n); s.f=f; s.dl=dl; x=np.log(s.r); B=CubicSpline(x,np.eye(n)); lmax=lmax or 3*hi; a=np.log(max(lmin,lcut)); L=np.arange(a+dl/2,np.log(lmax),dl); s.L=np.exp(L); t=np.arange(-34,35); hh=.18; s.M=[]; s.Z=[]; eps=.02
        for l in s.L:
            q=(np.floor(s.r[:,None]/(hh*l))+t+.5)*hh*l; p=np.zeros(q.shape); ok=q>0; k=lambda la:np.where(ok,np.stack([pker([ri],np.where(o,qi,1.),la)[0] for ri,qi,o in zip(s.r,q,ok)]),0)
            p=k(l) if f==1 else NF[2]/NF[1]*(2*k(l)-(k(l*np.exp(eps))-k(l*np.exp(-eps)))/2/eps); p=p*.18*l; qq=np.where(ok,q,1.); W=B(np.log(np.clip(qq,lo,hi)))*(np.where(qq<lo,qq/lo,np.where(qq>hi,(hi/qq)**tail,1.)))[...,None]; s.M.append(np.einsum("ij,ijk->ik",p,W)); s.Z.append(np.einsum("ij,ijk->ik",np.where(qq>hi,0,p),W))
    def newton(s,rho4pi):
        """P_l g_N = -N l^2 d/dr (4 pi G rho smoothed over l), from the density itself: no cancellation far outside. rho4pi: callable, 4 pi G rho in units of a0 per length"""
        if s.f!=1: raise SystemExit("first filter only")
        s.pn=[]; lo,hi=s.r[0],s.r[-1]
        for l in s.L:
            t=l*l
            if l<.5: h=.18*l; q=(np.floor(s.r[:,None]/h)+np.arange(-34,35)+.5)*h; w=np.where(q>0,h,0.); q=np.where(q>0,q,1.)
            else: a=np.exp(np.arange(np.log(1e-3),np.log(5*l),.03)); b=np.arange(a[-1]+.18*l,max(hi+6*l,a[-1]+.4*l),.18*l); q=np.concatenate([a,b]); w=np.gradient(q)[None]; q=q[None]
            r=s.r[:,None]; x=r*q/t; e=np.exp(-(r-q)**2/2/t); z=np.exp(-2*np.minimum(x,300)); xs=np.maximum(x,1e-3); i0=np.where(x<1e-3,1-x,(1-z)/2/xs); i1=np.where(x<2e-2,x/3*(1-x+.6*x*x),(xs*(1+z)-(1-z))/2/xs**2)
            s.pn.append(-NF[1]*t*(4*np.pi*(2*np.pi*t)**-1.5*e*(-r*i0+q*i1)/t*q*q*w*rho4pi(q)).sum(1))
        return s
    def share(s,lcut): return np.clip((np.log(s.L)+s.dl/2-np.log(max(lcut,1e-30)))/s.dl,0,1)*s.dl      # weight of each size when sizes below lcut carry no law
    def Q(s,amp=1.,lcut=0.):
        """extra pull for amp times the stored density"""
        o=0
        for M,g,w in zip(s.Z,s.pn,s.share(lcut)):
            if w>0: g=amp*g; o=o+M@(np.sign(g)*value("Q",FUNC[f"Q{s.f}"],abs(g)))*w
        return o
    def A(s,gN,amp=1.,X=None,lcut=0.,tol=1e-6,itmax=14):
        """extra pull X solving X = sum P[(1-mu(g)) g], g = P gN + P X; gN = amp times the stored density's pull"""
        F=FUNC[f"A{s.f}"]; X=(s.Q(amp,lcut) if lcut>0 else law_extra(np.maximum(gN,1e-300))) if X is None else X; W=s.share(lcut); n=len(s.r); h=1e-4
        E=lambda x:np.sign(x)*abs(x)*(1-value("A",F,abs(x)))
        for it in range(itmax):
            res=-X; J=np.eye(n)
            for M,Z,p,w in zip(s.M,s.Z,s.pn,W):
                if w==0: continue
                g=amp*p+M@X; res=res+Z@E(g)*w; d=(E(g*(1+h))-E(g*(1-h)))/(2*h*np.where(g==0,1,g)); J-=Z@(d[:,None]*M)*w
            st=np.linalg.solve(J,res); sc=law_extra(np.maximum(gN,1e-300)); q=abs(st)/sc; X=X+st*min(1,.7/max(q.max(),1e-30)); e=q.max(); s.hist=getattr(s,'hist',[])+[(it,float(e),float(s.r[q.argmax()]))]
            if e<tol: break
        s.last=(it,e); return X
plummer=lambda r,y:y*r/(1+r*r)**1.5; plummer_rho=lambda r:3*(1+r*r)**-2.5
if __name__=="__main__":
    import time; T=time.time(); O=open(HERE+"/syn18_round.out","w"); BAD=0
    def P(*x): print(*x,flush=True); print(*x,file=O,flush=True)
    def ck(ok,m):
        global BAD; P(("PASS " if ok else "FAIL ")+m); BAD+=not ok
    G=Round(hi=1e5,n=230).newton(plummer_rho); r=G.r; 
    for y in (1.,1e2,1e4):
        m=(r>max(100,3*y**.5))&(r<1000)
        gN=plummer(r,y); q=G.Q(y); a=G.A(gN,y); e=law_extra(gN); ck(abs(q/e-1)[m].max()<5e-3 and abs(a/e-1)[m].max()<5e-3,f"far outside a round body of g_N/a0 = {y:.0e} at one length: both forms give the law, largest errors {abs(q/e-1)[m].max():.1e} (Q) and {abs(a/e-1)[m].max():.1e} (A), {G.last[0]} Newton steps")
    G=Round().newton(plummer_rho); r=G.r; H=Round(n=300,dl=.12,lmin=.013).newton(plummer_rho); w=[0,0]; hr=np.log(H.r); mm=(r>.2)&(r<100)
    for y in (.03,1,30): w[0]=max(w[0],abs(np.interp(np.log(r),hr,H.Q(y))/G.Q(y)-1)[mm].max()); w[1]=max(w[1],abs(np.interp(np.log(r),hr,H.A(plummer(H.r,y),y))/G.A(plummer(r,y),y)-1)[mm].max())
    ck(max(w)<.01,f"finer grid moves the extra pull by at most {w[0]:.1e} (Q) and {w[1]:.1e} (A)")
    P("Plummer ball, no size cut: extra pull over the round relation's (Q), total pull over the round relation's (Q, A)\n   r/a:            "+" ".join(f"{q:6.2f}" for q in (.1,.3,.6,1,1.5,2,3,5,10,30)))
    for y in (.01,.1,1,10,100):
        g=plummer(r,y); q=G.Q(y); a=g+G.A(g,y); I=lambda v:" ".join(f"{np.interp(np.log(z),np.log(r),v):6.3f}" for z in (.1,.3,.6,1,1.5,2,3,5,10,30)); P(f"   y={y:6.2f} Q extra "+I(q/law_extra(g))); P("            Q total "+I((g+q)/law(g))); P("            A total "+I(a/law(g)))
    P(f"{'ALL PASS' if not BAD else str(BAD)+' FAIL'} ({time.time()-T:.0f} s)"); sys.exit(BAD>0)
