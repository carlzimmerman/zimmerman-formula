"""ECS1: how many free numbers after the meeting? Take one slice that hangs on a light ray out of p. Neighbouring even slices differ from it by the
clock's rate N = (move of the slice) x cosh(psi). Two independent neighbours: same T and another C; same C and another T. If either moves to another
light ray, R^2 N tends to a constant at p and N grows without bound. Only one mixture stays finite: then the next slice is fixed by this one."""
import sys, warnings, numpy as np
from scipy.integrate import solve_ivp
from ecs1_core import *
import ecs1_between as B
from ecs1_scan import touching
warnings.filterwarnings('ignore')
n,b,dT=int(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]); cl=Cloud(n,b); p=touching(cl); T=p['T']+dT
def sl(T,C):
    t,R=B.surface(cl,T,C); v=np.sqrt(2/R); e=np.sqrt(1-2/R+C*C/R**4); sh=(-C/R**2+v*e)/(1-v*v)
    lean=lambda l,y,*_:16-y[1]
    def sing(l,y,*_):
        g=cl.geo(l,y[0]); return (g[4]/max(abs(g[2]),abs(y[0]),1e-300) if g[4]==g[4] else -1.)-1e-9
    lean.terminal=True; sing.terminal=True
    return solve_ivp(rhs,(np.log(cl.b),np.log(cl.b*1e-4)),[t-cl.ts0,np.arcsinh(sh)],method='DOP853',rtol=1e-13,atol=[1e-16,1e-13],args=(cl,),events=[lean,sing],max_step=.1,dense_output=True)
print("n = %d, b = %g, T = T_p + %g"%(n,b,dT))
for C in map(float,sys.argv[4:]):
    hC,hT=2e-6,2e-6; s0=sl(T,C); a=[sl(T,C+hC),sl(T,C-hC),sl(T+hT,C),sl(T-hT,C)]; lo=max(x.t[-1] for x in [s0]+a)+1e-6; ls=np.linspace(np.log(cl.b)-1e-9,lo,400)
    dC=(a[0].sol(ls)[0]-a[1].sol(ls)[0])/(2*hC); dTt=(a[2].sol(ls)[0]-a[3].sol(ls)[0])/(2*hT); ps=s0.sol(ls)[1]; R=np.array([cl.geo(l,d)[5] for l,d in zip(ls,s0.sol(ls)[0])])
    NC,NT=dC*np.cosh(ps),dTt*np.cosh(ps); cd=-NT[-1]/NC[-1]; N=NT+cd*NC; k=[0,200,300,340,370,390,397]
    print("  C = %9.4f : slice followed to r/b = %.4f, lean %.1f"%(C,np.exp(lo)/cl.b,ps[-1]))
    print("     r/b                      "+' '.join('%10.4f'%(np.exp(ls[i])/cl.b) for i in k))
    print("     R^2 N, same T, other C   "+' '.join('%10.3g'%(R[i]**2*NC[i]) for i in k))
    print("     R^2 N, same C, other T   "+' '.join('%10.3g'%(R[i]**2*NT[i]) for i in k))
    print("     N of the one mixture     "+' '.join('%10.4f'%N[i] for i in k)+"    dC/dT = %.5f"%cd)
