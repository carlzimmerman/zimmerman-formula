"""ECS1 C2, C3: is the first singular point p met by an even slice, and can light from p get out of the cloud before the cloud is in its hole?"""
import sys, numpy as np
from scipy.optimize import brentq
import ecs1_core as E
from ecs1_core import *
def start_even(cl,x0):
    """even slice that ends on p with no pull there; returns l0, d0, psi0 or None"""
    l0=np.log(cl.b*x0); m,mlp,dts,tsl=cl.shell(l0)
    if cl.n<3:
        al=1+2*cl.n/3; ga=1-cl.n/3; d=0.0
        for _ in range(60):
            R=cl.geo(l0,d)[5]; v=cl.geo(l0,d)[6]; d=al/(al+ga)*R*v
        return l0,d,v
    eta=dts/m; X=even_roots(eta)
    if not X: return None
    X=max(X); v,z,Rv,th=cone(X,eta); return l0,z*X*m,np.arctanh(th)
_c={}
def even_roots(eta):
    k=round(eta,9)
    if k in _c: return _c[k]
    Xs=np.exp(np.linspace(np.log(2/1.45),np.log(60*(eta+1)**(2/3)),4000)); v=np.sqrt(2/Xs); z=eta/Xs-(S2/3)*np.sqrt(Xs); th=v-(v/4)*z/(eta/Xs+(S2/6)*np.sqrt(Xs)); y=z*(1-v*th)-th
    out=[]
    for i in np.nonzero(y[:-1]*y[1:]<0)[0]:
        r=brentq(cone_even,Xs[i],Xs[i+1],args=(eta,),xtol=1e-14,rtol=1e-14)
        if abs(cone(r,eta)[3])<1: out.append(r)
    _c[k]=out; return out
def light_roots(eta):
    Xs=np.exp(np.linspace(np.log(2.0001),np.log(60*(eta+1)**(2/3)),4000)); v=np.sqrt(2/Xs); y=(eta/Xs-(S2/3)*np.sqrt(Xs))*(1-v)-1
    return [brentq(cone_light,Xs[i],Xs[i+1],args=(eta,),xtol=1e-14,rtol=1e-14) for i in np.nonzero(y[:-1]*y[1:]<0)[0]]
def touching(cl,x0=1e-10,**k):
    s=start_even(cl,x0)
    if s is None: return dict(ok=False,why='no even cone at p')
    sol=run(cl,*s,**k); r=finish(cl,sol); r['sol']=sol; return r
def ray(cl,x0=1e-10):
    """first light ray out of p: returns R_surface at its exit, or None if no ray leaves p, or 0 if it falls back before the surface"""
    l0=np.log(cl.b*x0); m,mlp,dts,tsl=cl.shell(l0)
    if cl.n==3:
        L=light_roots(dts/m)
        if not L: return None
        X=max(L); d=z_of(X,dts/m)*X*m
    else:
        d=0.0
        for _ in range(80):
            g=cl.geo(l0,d); d=g[5]/(1-g[6])
    f=lambda l,y:[cl.geo(l,y[0])[7]] if cl.geo(l,y[0])[4]>0 else [0.]
    hit=lambda l,y:cl.geo(l,y[0])[4]/max(abs(cl.geo(l,y[0])[2]),1e-300)-1e-9
    hit.terminal=True
    s=solve_ivp(f,(l0,np.log(cl.b)),[d],method='DOP853',rtol=1e-11,atol=1e-300,events=[hit],max_step=.5)
    if s.status==1: return 0.0
    return cl.geo(s.t[-1],s.y[0,-1])[5]
def bis(f,lo,hi,it=40):
    for _ in range(it):
        mid=np.sqrt(lo*hi)
        if f(mid): hi=mid
        else: lo=mid
        if hi/lo-1<1e-7: break
    return hi
if __name__=='__main__':
    n=int(sys.argv[1]); print("n = %d   b       met?  T_p          C_p        R_surface  depth 2m/R at p   light from p: R_surface when it leaves the cloud   visible from far?"%n)
    bad=0
    for b in (3,5,7,10,15,20,30,40,50,60,80,100,200,300,1000,1e4,1e5):
        cl=Cloud(n,b); r=touching(cl); q=ray(cl); vis=(q is not None and q>2); g=None
        if 'sol' in r: g=cl.geo(r['sol'].t[0],r['sol'].y[0,0]); dep=2*g[0]/g[5]
        else: dep=np.nan
        print("      %8g   %-4s %-12s %-10s %-10s %-12.4g     %-12s %s"%(b,'yes' if r['ok'] else 'no','%.5f'%r['T'] if r['ok'] else '('+r['why']+')','%.6f'%r['C'] if r['ok'] else '','%.5f'%r['Rb'] if r['ok'] else '',dep,'none leaves p' if q is None else ('falls back' if q==0 else '%.5f'%q),'YES' if vis else 'no')); bad+=vis and not r['ok']
    for x0 in (1e-10,1e-13):
        bm=bis(lambda b:touching(Cloud(n,b),x0)['ok'],3,1000); bv=bis(lambda b:(lambda q:q is not None and q>2)(ray(Cloud(n,b),x0)),3,100000)
        print("start at %g of the radius: met from b = %.5f on; visible from far from b = %.5f on"%(x0,bm,bv))
    if n==3: print("b at which light can leave p at all: %.5f ; b at which an even cone at p exists: %.5f"%((24*17.326921)**(2/3),(24*7.30559)**(2/3)))
    print("visible from far but not met:",bad)
