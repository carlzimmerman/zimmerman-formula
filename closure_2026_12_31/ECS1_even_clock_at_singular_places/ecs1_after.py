"""ECS1 C4, C6: the two ends of what is allowed after the meeting (between them: ecs1_between.py).
caught: the slice ends on p, just below the first light ray out of p, with a pull (psi -> infinity at p)
past:   the slice passes p through the throat of the new-born hole, R -> 1.5 m, tanh psi -> sqrt(3)/2, down to p, with no pull"""
import sys, warnings, numpy as np
from scipy.optimize import brentq
import ecs1_core as E
from ecs1_core import *
from ecs1_scan import touching, ray, light_roots, even_roots
warnings.filterwarnings('ignore')
def caught(cl,lnC,x0=1e-10):
    l0=np.log(cl.b*x0); m,mlp,dts,tsl=cl.shell(l0)
    if cl.n==3:
        L=light_roots(dts/m)
        if not L: return None
        X=max(L); d=z_of(X,dts/m)*X*m; R=X*m
    else:
        d=0.0
        for _ in range(80): g=cl.geo(l0,d); d=g[5]/(1-g[6])
        R=cl.geo(l0,d)[5]
    psi=np.log(2)+lnC-2*np.log(R) if cl.n<3 else lnC
    s=run(cl,l0,d,psi); r=finish(cl,s); r['sol']=s; return r
def neck_start(cl,l):
    """critical point on the throat at shell l: between falling into the singular moment and getting out"""
    m,mlp,dts,tsl=cl.shell(l)
    if cl.n==3 and tsl/m<3e4:
        X=min(even_roots(dts/m)) if even_roots(dts/m) else 1.5; v,z,Rv,th=cone(X,dts/m)
        if not abs(th)<1: X,th=1.5,np.sqrt(.75)
    else: X,th=1.5,np.sqrt(.75)
    ps=np.arctanh(th)
    def out(x):
        D=(2/3)*(x*m)**1.5/np.sqrt(2*m); s=run(cl,l,dts-D,ps,l1=min(np.log(cl.b),l+max(3.0,80*m/tsl)),rtol=1e-9)
        if s.status==1 or not s.success: return False
        g=cl.geo(s.t[-1],s.y[0,-1])
        if s.t[-1]>np.log(cl.b)-1e-12: return bool(outside(g[5],s.y[1,-1],cl.ts0+s.y[0,-1],g[6])[2])   # at the surface: does it get out to infinity?
        return g[5]/g[0]>1.6
    lo,hi=X*.7,X*1.5
    if out(lo) or not out(hi): return None
    for _ in range(50):
        mid=.5*(lo+hi)
        if out(mid): hi=mid
        else: lo=mid
        if hi-lo<1e-13: break
    return hi,ps,m,dts
def past(cl,l,eps=1e-6):
    q=neck_start(cl,l)
    if q is None: return None
    x,ps,m,dts=q; x=x*(1+eps); D=(2/3)*(x*m)**1.5/np.sqrt(2*m); s=run(cl,l,dts-D,ps); r=finish(cl,s); r['sol']=s; r['x']=x; r['m']=m; r['d0']=dts-D; r['psi0']=ps; return r
if __name__=='__main__':
    n,b=int(sys.argv[1]),float(sys.argv[2]); cl=Cloud(n,b,tuple(map(float,sys.argv[3:5])) if len(sys.argv)>3 else None); p=touching(cl); Tp=p['T']; q=ray(cl)
    print("n = %d, b = %g: p is met at T_p = %.6f, C_p = %.6f, R_surface %.5f ; light from p: %s"%(n,b,Tp,p['C'],p['Rb'],'none leaves p' if q is None else 'falls back' if q==0 else 'gets out of the cloud at R = %.4f'%q))
    A=[]; 
    if q is not None:
        print("  CAUGHT   T - T_p        pull C_0      C outside     R_surface   below the first ray at the surface?")
        rng=np.arange(-14,19,.5) if n<3 else np.arange(118,163,.75)
        for k in rng:
            r=caught(cl,k)
            if r and r['ok'] and r['T']-Tp>1e-4: A.append((r['T']-Tp,k,r['C'],r['Rb'],r['tb']))
        A.sort(key=lambda a:a[1]); Ts=np.array([a[0] for a in A])
        for a in A[::max(1,len(A)//11)]+A[-1:]: print("         %12.5f   %s   %12.6f  %10.5f   %s"%(a[0],'%10.3e'%np.exp(a[1]) if n<3 else 'psi0 %5.1f'%a[1],a[2],a[3],'-' if not q else ('yes, by %.3e'%(a[3]-q) if a[3]>q else 'NO')))
        print("  T rises with the pull without turning back: %s (%d slices, up to T - T_p = %.1f)"%(bool(np.all(np.diff(Ts)>0)),len(A),Ts.max()))
    else: print("  CAUGHT   none: no light ray leaves p, so there is nothing for a slice to lean on")
    B=[]
    for lx in np.concatenate([np.linspace(-9,-3,13),np.linspace(-2.75,-.05,13)]):
        r=past(cl,np.log(cl.b)+lx)
        if r and r['ok']: B.append((r['T']-Tp,lx,r['C'],r['Rb'],r['tb'],r['x'],r['m']))
    print("  PAST     T - T_p        throat leaves at r/b   mass of new hole there   C outside     R_surface")
    for a in B[::2]: print("         %12.6f   %.3e            %.4e            %12.6f  %10.5f"%(a[0],np.exp(a[1]),a[6],a[2],a[3]))
    Tb=np.array([a[0] for a in B]); print("  T rises along the family: %s ; smallest T - T_p = %.3e (T_p itself %.3f)"%(bool(np.all(np.diff(Tb)>0)),Tb.min(),Tp))
