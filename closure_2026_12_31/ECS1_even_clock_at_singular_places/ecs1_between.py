"""ECS1: at one and the same clock time T after the meeting, which even slices from infinity end on p? Shoot inward from the surface with
the time T and the outside constant C; see where the slice goes; compare volumes (carried along as a third unknown).
A slice whose lean is beyond psi = 40 is a light ray to 1e-34; from there it ends on p if it lies above the first ray out of p, else before p."""
import sys, warnings, numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
from ecs1_core import *
from ecs1_scan import touching, light_roots
from ecs1_after import past, caught, neck_start
from scipy.interpolate import CubicSpline
warnings.filterwarnings('ignore')
def first_ray(cl,x0=1e-10):
    l0=np.log(cl.b*x0); m,mlp,dts,tsl=cl.shell(l0)
    if cl.n==3:
        L=light_roots(dts/m)
        if not L: return None
        X=max(L); d=z_of(X,dts/m)*X*m
    else:
        d=0.0
        for _ in range(80): g=cl.geo(l0,d); d=g[5]/(1-g[6])
    hit=lambda l,y:cl.geo(l,y[0])[4]/max(abs(cl.geo(l,y[0])[2]),1e-300)-1e-9
    hit.terminal=True
    return solve_ivp(lambda l,y:[cl.geo(l,y[0])[7]] if cl.geo(l,y[0])[4]>0 else [0.],(l0,np.log(cl.b)),[d],method='DOP853',rtol=1e-11,atol=1e-300,events=[hit],max_step=.5,dense_output=True)
def surface(cl,T,C):
    m,mlp,dts,tsl=cl.shell(np.log(cl.b)); tsb=cl.ts0+dts; Rof=lambda t:(1.5*S2*(tsb-t))**(2/3)
    def TT(R,t):
        w=lambda R: np.sqrt(1-2/R+C*C/R**4); R1=max(R,4.)
        t1=t+(quad(lambda q:(np.sqrt(2/q)*w(q)-C/q**2)/((1-2/q)*w(q)),R,R1)[0] if R1>R else 0)
        G=2*np.sqrt(2*R1)+2*np.log((np.sqrt(R1)-S2)/(np.sqrt(R1)+S2)); return t1-G-quad(lambda y:C/((1-2*y)*np.sqrt(1-2*y+C*C*y**4)),0,1/R1,limit=200,epsabs=1e-12)[0]
    t=brentq(lambda t:TT(Rof(t),t)-T,cl.ts0-20*cl.ts0,tsb-(2/3)/S2*2.02**1.5,xtol=1e-12*abs(T)); return t,Rof(t)
def rhsV(l,y,cl):
    a=rhs(l,y[:2],cl); g=cl.geo(l,y[0]); return [a[0],a[1],4*np.pi*g[5]**2*g[7]/np.cosh(min(abs(y[1]),300.)) if g[4]>0 else 0.]
def Vout(C,R):
    """volume outside the cloud, less that of the C = 0 slice from 30 on; the difference of the two roots is written out, so nothing cancels"""
    def f(y):                                            # y = 1/q ; q^2 (1/sqrt(a) - 1/sqrt(c)) dq, a = 1 - 2y + C^2 y^4, c = 1 - 2y
        a,c=np.sqrt(1-2*y+C*C*y**4),np.sqrt(1-2*y); return -4*np.pi*C*C/(a*c*(a+c))
    ys=1/np.sqrt(abs(C)) if C else 1.; cut=[0.]+[x for x in (.1*ys,.3*ys,ys,3*ys) if x<1/R]+[1/R]
    return sum(quad(f,a,c,limit=400,epsabs=1e-10,epsrel=1e-12)[0] for a,c in zip(cut[:-1],cut[1:]))-quad(lambda q:4*np.pi*q*q/np.sqrt(1-2/q),30.,R,limit=400,epsabs=1e-9,epsrel=1e-13)[0]
def throat_volume(cl,lx,q):
    """volume of the slice with no pull: along the throat from p to where it leaves it, then out to the surface, then outside"""
    l1=np.log(cl.b); s=run(cl,lx,q['d0'],q['psi0'],dense=True)
    dV=lambda l,d,ps:(lambda g:4*np.pi*g[5]**2*g[7]/np.cosh(ps))(cl.geo(l,d))
    a=sum(quad(lambda l:dV(l,*s.sol(l)),u,w,limit=200,epsabs=1e-9,epsrel=1e-12)[0] for u,w in zip(np.linspace(lx,l1,13)[:-1],np.linspace(lx,l1,13)[1:]))
    x,w=np.polynomial.legendre.leggauss(9); t=0.
    for u,c in ((lx-.35,lx),(lx-1.2,lx-.35),(lx-3.2,lx-1.2)):
        for xi,wi in zip(x,w):
            l=.5*(u+c)+.5*(c-u)*xi; k=neck_start(cl,l)
            if k: X,ps,m,dts=k; t+=.5*(c-u)*wi*dV(l,dts-(2/3)*(X*m)**1.5/np.sqrt(2*m),ps)
    return a+t+Vout(q['C'],q['Rb']),t
def shoot(cl,T,C,ray,x0=1e-7,rtol=1e-10):
    t,R=surface(cl,T,C); v=np.sqrt(2/R); e=np.sqrt(1-2/R+C*C/R**4); nn=-C/R**2; sh=(nn+v*e)/(1-v*v)
    lean=lambda l,y,*_:40-y[1]
    def sing(l,y,*_):
        g=cl.geo(l,y[0]); return (g[4]/max(abs(g[2]),abs(y[0]),1e-300) if g[4]==g[4] else -1.)-1e-9
    lean.terminal=True; sing.terminal=True
    s=solve_ivp(rhsV,(np.log(cl.b),np.log(cl.b*x0)),[t-cl.ts0,np.arcsinh(sh),0.],method='DOP853',rtol=rtol,atol=[1e-300,1e-12,1e-7],args=(cl,),events=[lean,sing],max_step=.5)
    l,d,ps=s.t[-1],s.y[0,-1],s.y[1,-1]; V=-s.y[2,-1]+Vout(C,R)
    if len(s.t_events[1]) or not s.success: end='singular'
    elif ray is None: end='before p' if d<0 else 'on p?'
    else: end='on p' if (l>ray.t[-1] or d>ray.sol(l)[0]) else 'before p'
    return end,V,R,l,d,ps
if __name__=='__main__':
    n,b,dT=int(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]); cl=Cloud(n,b,tuple(map(float,sys.argv[4:6])) if len(sys.argv)>4 else None); p=touching(cl); T=p['T']+dT; ray=first_ray(cl)
    print("n = %d, b = %g%s, T = T_p + %g ; %s"%(n,b,' core '+str(cl.core) if cl.core else '',dT,'no light leaves p' if ray is None else 'light leaves p'))
    # the slice with no pull at p at this T, from the throat side
    fT=lambda lx:(lambda r:r['T']-T if r and r['ok'] else 1e9)(past(cl,np.log(cl.b)+lx)); lx=brentq(fT,-7,-.03,xtol=1e-10); q=past(cl,np.log(cl.b)+lx); print("   no pull at p (throat): C = %.6f, R_surface = %.5f"%(q['C'],q['Rb']))
    def f(C):
        try: return shoot(cl,T,C,ray,rtol=1e-9)[0]
        except ValueError: return 'no such slice'
    C0=q['C']
    grid=[C0+x for x in (1,.3,.1,.03,.01,.003,.001,1e-4,-1e-4,-.001,-.003,-.01,-.03,-.1,-.3,-1,-3)]+[C0-a for a in np.geomspace(5,6*max(dT,1)**2,9)]
    ends=[(C,f(C)) for C in grid]; print("   where slices at this T go:",' | '.join('%s: C %.4f to %.4f'%(e,max(c for c,x in ends if x==e),min(c for c,x in ends if x==e)) for e in dict.fromkeys(x for _,x in ends)))
    on=[c for c,e in ends if e.startswith('on p')]
    if on:
        def edge(a,c,it=36):
            for _ in range(it):
                mid=.5*(a+c)
                if f(mid).startswith('on p'): a=mid
                else: c=mid
            return a
        up=edge(max(on),min(c for c,e in ends if c>max(on))); lo=edge(min(on),max(c for c,e in ends if c<min(on)))
        print("   EVERY C between %.6f and %.6f ends on p"%(lo,up)); vs=[]
        V0,t=throat_volume(cl,np.log(cl.b)+lx,q); print("      C %12.6f   the slice with no pull; volume %.6f, of which %.6f in the throat below the place where it leaves it"%(C0,V0,t))
        for w in (1e-5,1e-3,.01,.05,.2,.5,.8,.95,1):
            C=up-(up-lo)*w; e,V=shoot(cl,T,C,ray)[:2]; vs.append(V0-V); print("      C %12.6f   volume less than with no pull by %14.6f   (%s)"%(C,vs[-1],e))
        print("   the slice with no pull has the largest volume, and volume falls all the way to the other end:",bool(vs[0]>0 and np.all(np.diff(vs)>0)))
        # second way: dV/dT = -4 pi C for both ends, so the difference at T is 4 pi times the running total of C(no pull) - C(most pull)
        A=[(0.,p['C'])]; B=[(0.,p['C'])]
        for k in (np.arange(-12,12,.2) if cl.n<3 else np.arange(100,163,.35)):
            r=caught(cl,k)
            if r and r['ok'] and r['T']-p['T']>1e-4: A.append((r['T']-p['T'],r['C']))
        for x in np.linspace(-5,-.03,90):
            r=past(cl,np.log(cl.b)+x)
            if r and r['ok'] and r['T']-p['T']>1e-6: B.append((r['T']-p['T'],r['C']))
        I=[]
        for a in (B,A): a=np.array(sorted(a)); a=a[np.concatenate([[True],np.diff(a[:,0])>1e-4])]; I.append(CubicSpline(a[:,0],a[:,1]).integrate(0,dT))
        print("   second way, 4 pi x running total of the difference in pull between the two ends: %.6f"%(4*np.pi*(I[0]-I[1])))
    else: print("   exactly one slice ends on p: the one with no pull")
