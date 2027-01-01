"""ECS1 C3: points that are met but hidden from far. How far can the free number (the pull of p) move the slices OUTSIDE the hole?
For each moment t_b at which a slice crosses the cloud's surface, two edges in its lean psi_b: above 'no pull' it falls into the singular
moment of an outer shell, below 'most pull' it ends before p. Each edge gives T and C; at equal T the shift at R >= 2 follows from C alone."""
import sys, warnings, numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.integrate import solve_ivp
from ecs1_core import *
from ecs1_scan import touching, ray as rayout
from ecs1_between import first_ray
warnings.filterwarnings('ignore')
n,b=int(sys.argv[1]),float(sys.argv[2]); cl=Cloud(n,b,tuple(map(float,sys.argv[3:5])) if len(sys.argv)>3 else None)
p=touching(cl); q=rayout(cl); ray=first_ray(cl); g=cl.geo(p['sol'].t[0],p['sol'].y[0,0])
print("n = %d, b = %g%s: depth 2m/R at p %.2g ; met at T_p = %s ; light from p: %s"%(n,b,' core %s'%(cl.core,) if cl.core else '',2*g[0]/g[5],'%.5f'%p['T'],'none' if q is None else 'falls back' if q<=2 else 'GETS OUT'))
lb=np.log(cl.b); tsb=cl.ts0+cl.shell(lb)[2]; Rof=lambda t:(1.5*S2*(tsb-t))**(2/3)
def where(t,ps):
    lean=lambda l,y,*_:40-y[1]
    def sing(l,y,*_):
        g=cl.geo(l,y[0]); return (g[4]/max(abs(g[2]),abs(y[0]),1e-300) if g[4]==g[4] else -1.)-1e-9
    lean.terminal=True; sing.terminal=True
    s=solve_ivp(rhs,(lb,np.log(cl.b*1e-7)),[t-cl.ts0,ps],method='DOP853',rtol=1e-9,atol=[1e-300,1e-11],args=(cl,),events=[lean,sing],max_step=.7)
    if len(s.t_events[1]) or not s.success: return 'singular'
    l,d=s.t[-1],s.y[0,-1]; return 'on' if l>ray.t[-1] or d>ray.sol(l)[0] else 'before'
def edges(t):
    R=Rof(t); a,c=-3.,12.
    def cut(f,a,c):
        for _ in range(44):
            mid=.5*(a+c)
            if f(where(t,mid)): c=mid
            else: a=mid
        return .5*(a+c)
    u=cut(lambda e:e!='singular',a,c); d=cut(lambda e:e=='before',u,c); return [outside(R,x,t) for x in (u,d)]
w=lambda R,C: np.sqrt(max(1-2/R+C*C/R**4,1e-300)); dpg=lambda R,C:(2/R-C*C/R**4)/(w(R,C)*(np.sqrt(2/R)*w(R,C)+C/R**2))
def tpg(C,T,R,R1=6.):
    G=2*np.sqrt(2*R1)+2*np.log((np.sqrt(R1)-S2)/(np.sqrt(R1)+S2)); s=quad(dpg,R,R1,args=(C,),epsabs=1e-13)[0] if R<R1 else -quad(dpg,R1,R,args=(C,),epsabs=1e-13,limit=300)[0]
    return T+G+quad(lambda y:C/((1-2*y)*np.sqrt(1-2*y+C*C*y**4)),0,1/R1,epsabs=1e-13)[0]-s
t1=tsb-(2/3)/S2*1.3**1.5; A=[[],[]]; x=np.linspace(0,1,26)
for t in p['tb']+(t1-p['tb'])*(1-(1-x)**2)[1:]:
    for k,(C,e,out,T) in enumerate(edges(t)):
        if out and np.isfinite(T): A[k].append((T,C))
print("   no-pull edge followed to T_p + %.1f, most-pull edge to T_p + %.1f"%(max(a[0] for a in A[0])-p['T'],max(a[0] for a in A[1])-p['T']))
I=[]
for a in A: a=np.array(sorted([(p['T'],p['C'])]+a)); keep=np.concatenate([[True],np.diff(a[:,0])>1e-9]); I.append((PchipInterpolator(a[keep,0],a[keep,1]),a[-1,0]))
print("   T - T_p    C no pull    C most pull   difference     shift of the slice at R = 2, 3, 10, 1000 (G M/c^3)"); big=0
for dT in (.3,1,2,3,4,6,8,10,12,15,18,20,25):
    T=p['T']+dT
    if T>min(I[0][1],I[1][1]): break
    c=[float(f(T)) for f,_ in I]; sh=[tpg(c[1],T,R)-tpg(c[0],T,R) for R in (2.,3.,10.,1000.)]; big=max(big,max(map(abs,sh))); print("   %6.1f    %.6f     %.6f     %+.2e     %s"%(dT,c[0],c[1],c[0]-c[1],'  '.join('%+.2e'%s for s in sh)))
print("   largest shift at R >= 2: %.2e G M/c^3 = %.1e s for 10 Msun (the page allows 10 G M/c^3)"%(big,big*4.925491e-5))
