"""SYN22: the peaks law of SYN20 for a few round bodies anywhere in space, each a sum of Gaussian balls. Peaks are followed from each body's centre; the size at which a peak dies (a fold) is found and the
integral over sizes is split there, with steps that shrink like a square root toward it. Forces are the law's potential acting on each body (its full variation), not differences of the energy.
Units kpc, km/s, Msun unless the caller sets G and a0. Information only; kappa = 1/2 FITTED."""
import os,sys
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v,"1")
sys.dont_write_bytecode=True; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE+"/../SYN20_peaks")
import numpy as np
from numpy.polynomial.legendre import leggauss
from syn20_lib import E_n,law,xlaw
GN=4.30091e-6; A0={"canonical":9.3603e-11*3.0856775814913673e16/1e3**2*1e3*1.0,"alt":1.1312e-10*3.0856775814913673e16/1e3**2*1e3*1.0}   # (km/s)^2 per kpc
SHIFT=True                                                    # the controlled fault leaves the shift of the peak out
_x,_w=leggauss(8); I3=np.eye(3)
class Bodies:
    """m, V: Gaussian balls (mass, variance); own: which body each belongs to; n bodies"""
    def __init__(s,m,V,own,G=GN,a0=A0["canonical"],L=0.,far=300.): s.far=far; s.m,s.V,s.own=np.array(m,float),np.array(V,float),np.array(own,int); s.n=s.own.max()+1; s.G,s.a0,s.L=G,a0,L; s.M=np.bincount(s.own,s.m); s.order=np.argsort(-s.M)
    def rho(s,x,sz,X,k=3):
        """blurred matter at x (N,3), sizes sz (N): value, slope, second and third derivatives"""
        v=sz[:,None]+s.V; b=x[:,None]-X[s.own]; g=s.m*(2*np.pi*v)**-1.5*np.exp(-(b*b).sum(2)/2/v); r=g.sum(1); q=g/v; d1=-(q[...,None]*b).sum(1); q2=q/v; d2=np.einsum("ij,ija,ijb->iab",q2,b,b)-q.sum(1)[:,None,None]*I3
        if k<3: return r,d1,d2
        t=np.einsum("ij,ija->ia",q2,b); d3=-np.einsum("ij,ija,ijb,ijc->iabc",q2/v,b,b,b)+np.einsum("ia,bc->iabc",t,I3)+np.einsum("ib,ac->iabc",t,I3)+np.einsum("ic,ab->iabc",t,I3); return r,d1,d2,d3
    def climb(s,x,sz,X,it=400):
        """uphill from x to the peak above it, for all sizes at once"""
        x=x.copy(); act=np.arange(len(x)); w=np.sqrt(sz+s.V.min())
        for _ in range(it):
            r,d1,d2=s.rho(x[act],sz[act],X,2); u=d1/r[:,None]; h=w[act]; g=np.sqrt((u*u).sum(1))*h; H=d2/r[:,None,None]*(h*h)[:,None,None]; e,Q=np.linalg.eigh(H); p=np.einsum("iab,ia->ib",Q,u*h[:,None]); good=e[:,-1]<0
            st=np.where(good[:,None],-p/np.where(e<0,e,-1),p/np.maximum(abs(e),1e-6)); nn=np.sqrt((st*st).sum(1)); st*=np.minimum(1,np.where(good,.4,.15)/np.maximum(nn,1e-300))[:,None]; done=(g<1e-13)|((nn<1e-11)&good); x[act]+=(np.einsum("iab,ib->ia",Q,st)*h[:,None])*(~done)[:,None]; act=act[~done]
            if not len(act): break
        return x
    def ends(s,X,l0,l1):
        """for each body, heaviest first: the ln size where its own peak dies (l1 if never)"""
        out=np.full(s.n,l1); xs=X[s.order]
        for k in range(1,s.n):
            j=s.order[k]; lo,hi=l0,l1; g=getattr(s,'last',None); near=g is not None and l0+.1<g[j]<l1-.1
            if near: lo,hi=g[j]-.05,g[j]+.05
            for rd in range(10):
                l=np.linspace(lo,hi,34); z=np.exp(l); mine=s.climb(np.repeat(X[j][None],34,0),z,X); alive=np.ones(34,bool)
                for i in s.order[:k]: other=s.climb(np.repeat(X[i][None],34,0),z,X); alive&=((mine-other)**2).sum(1)>1e-12*z
                if near and rd==0 and (alive.all() or not alive[0]): lo,hi,near=l0,l1,False; continue
                if alive.all(): lo=hi=l1; break
                a=int(np.argmin(alive))
                if a==0: lo=hi=l0; break
                lo,hi=l[a-1],l[a]
                if hi-lo<1e-10: break
            out[j]=(lo+hi)/2 if hi>lo else lo
        s.last=out.copy(); return out
    def nodes(s,X,l0,l1,h=.35):
        """per body: ln sizes and weights, split at every end and graded toward it from both sides"""
        c=s.ends(X,l0,l1); cut=np.unique(np.concatenate([[l0,l1],c])); P=[]
        for j in range(s.n):
            L_,W=[],[]
            for a,b in zip(cut[:-1],cut[1:]):
                if b>c[j]+1e-12: continue
                m=(a+b)/2
                for u,v,e in ((a,m,a),(m,b,b)):
                    T=np.sqrt(v-u); n=max(2,int(np.ceil((v-u)/h))+2); ed=np.linspace(0,T,n+1); t=((ed[1:]+ed[:-1])/2)[:,None]+((ed[1:]-ed[:-1])/2)[:,None]*_x; wt=((ed[1:]-ed[:-1])/2)[:,None]*_w; t,wt=t.ravel(),wt.ravel(); L_.append(e+t*t if e==a else e-t*t); W.append(2*t*wt)
            P.append((np.concatenate(L_) if L_ else np.zeros(0),np.concatenate(W) if W else np.zeros(0)))
        return P,c
    def terms(s,X,l0,l1,h=.35):
        """all peaks at all sizes: size, weight*F*D, place, inverse of the curvature, T, bracket constant"""
        P,c=s.nodes(X,l0,l1,h); R=[]
        for j in range(s.n):
            l,w=P[j]
            if not len(l): continue
            z=np.exp(l); x=s.climb(np.repeat(X[j][None],len(l),0),z,X); r,_,H,D3=s.rho(x,z,X); D=np.linalg.det(-z[:,None,None]*H/r[:,None,None]); ok=(D>1e-14)&(np.linalg.eigvalsh(H)[:,-1]<0); z,w,x,r,H,D3,D=[q[ok] for q in (z,w,x,r,H,D3,D)]
            e,n=E_n(s.G*r*np.sqrt(z)/s.a0,1); Hi=np.linalg.inv(H); T=np.einsum("iab,icab->ic",Hi,D3)*(1. if SHIFT else 0.); R.append((z,w*z*s.G*r*r*z**1.5*e*D*1.,x,Hi,np.einsum("iab,ib->ia",Hi,T),(n-3)/r))
        return [np.concatenate(q) for q in zip(*R)],c
    def span(s,X): return np.log(max(1e-3*s.V.min(),s.L**2)),2*np.log(200*s.far)          # far: the largest distance asked for; sizes go to 200 times it
    def newton(s,X,force=True):
        """ordinary gravity between the bodies' Gaussian balls: energy and forces"""
        from scipy.special import erf
        U=0.; F=np.zeros((s.n,3))
        for a in range(len(s.m)):
            for b in range(a):
                if s.own[a]==s.own[b]: continue
                q=X[s.own[a]]-X[s.own[b]]; d=np.sqrt(q@q)+1e-300; v=s.V[a]+s.V[b]; k=s.G*s.m[a]*s.m[b]; z=d/np.sqrt(2*v); U-=k*erf(z)/d; f=-k*(erf(z)-2*z/np.sqrt(np.pi)*np.exp(-z*z))/d**3 if z>1e-3 else -k*np.sqrt(2/np.pi)/3/v**1.5; F[s.own[a]]+=f*q; F[s.own[b]]-=f*q
        return U,F
    def solve(s,X,h=.35):
        """energy (between bodies and extra) and force on each body"""
        X=np.asarray(X,float); (z,q,x,Hi,HT,k),c=s.terms(X,*s.span(X),h); U,F=s.newton(X); U-=q.sum()
        for j in range(len(s.m)):
            v=z+s.V[j]; b=x-X[s.own[j]]; g=(2*np.pi*v)**-1.5*np.exp(-(b*b).sum(1)/2/v); Hb=np.einsum("iab,ib->ia",Hi,b); Q=k+(b*Hb).sum(1)/v**2-np.einsum("iaa->i",Hi)/v+(HT*b).sum(1)/v; F[s.own[j]]+=s.m[j]*((q*g)[:,None]*(b*(Q/v)[:,None]-2*Hb/v[:,None]**2-HT/v[:,None])).sum(0)
        return U,F,c
    def pull(s,Y,X,h=.35,block=2000):
        """the law's whole acceleration of a speck at places Y"""
        from scipy.special import erf
        (z,q,x,Hi,HT,k),_=s.terms(X,*s.span(X),h); tr=np.einsum("iaa->i",Hi); o=np.zeros_like(Y)
        for i in range(0,len(Y),block):
            y=Y[i:i+block]; b=x[None]-y[:,None]; g=q*(2*np.pi*z)**-1.5*np.exp(-(b*b).sum(2)/2/z); Hb=np.einsum("iab,pib->pia",Hi,b); Q=k+(b*Hb).sum(2)/z**2-tr/z+(HT*b).sum(2)/z; o[i:i+block]=np.einsum("pi,pia->pa",g,b*(Q/z)[...,None]-2*Hb/z[:,None]**2-HT/z[:,None])
        for j in range(len(s.m)): b=Y-X[s.own[j]]; d=np.sqrt((b*b).sum(1)); t=d/np.sqrt(2*s.V[j]); o-=s.G*s.m[j]*((erf(t)-2*t/np.sqrt(np.pi)*np.exp(-t*t))/np.maximum(d,1e-9)**3)[:,None]*b
        return o
if __name__=="__main__":
    import time
    B=Bodies([1.],[1e-4],[0],1.,1.,far=30.); Y=np.array([[.3,0,0],[0,1.,0],[0,0,3.],[10.,10.,0]]); g=B.pull(Y,np.zeros((1,3))); r=np.sqrt((Y**2).sum(1)); print("one body, pull over the law:",(np.sqrt((g*g).sum(1))/law(1/r**2)).round(5))
    for m2,d,a in ((.5,3.,1.),(.1,1.,1.),(1.,30.,1.),(.5,3.,1e4)):
        B=Bodies([1.,m2],[.04,.02],[0,1],1.,a,far=3*d); X=np.array([[0,0,0],[d,.3,0.]]); t=time.time(); U,F,c=B.solve(X); t=time.time()-t; N=[]
        for i in range(2):
            for k in range(2): e=3e-3; Y=X.copy(); Y[i,k]+=e; up=B.solve(Y)[0]; Y[i,k]-=2*e; N.append(-(up-B.solve(Y)[0])/2/e)
        print(f"m2 {m2} d {d} a0 {a}: force {F[:,:2].ravel()} from energy {np.array(N)}; sum {F.sum(0)}; end of peak 2 at size {np.exp(c[1]/2):.3f}; {t:.2f} s")
