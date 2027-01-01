"""ECS1: how strong is the pull AT p? The constant C of a slice counts all the pull inside it: outside the cloud it is one number, inside it
runs with the shell, dC/dm = R sinh(psi). Where a slice has become a light ray: d ln|C|/dm = -1/(R(1-v)). Follow it down to p."""
import sys, warnings, numpy as np
from scipy.integrate import solve_ivp
from ecs1_core import *
import ecs1_between as B
from ecs1_scan import touching
warnings.filterwarnings('ignore')
n,b,dT=int(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]); cl=Cloud(n,b); p=touching(cl); T=p['T']+dT; ray=B.first_ray(cl)
lo,up=float(sys.argv[4]),float(sys.argv[5])
print("n = %d, b = %g, T = T_p + %g: pull inside shell r/b for slices that share this moment (first ray out of p: top row)"%(n,b,dT))
xs=[1e-1,3e-2,1e-2,3e-3,1e-3,3e-4,1e-4]
def follow(l0,d0,L0,name):
    f=lambda l,y:[cl.geo(l,y[0])[7], -cl.geo(l,y[0])[0]*cl.geo(l,y[0])[1]/(cl.geo(l,y[0])[5]*(1-cl.geo(l,y[0])[6]))]
    big=lambda l,y:y[1]-L0-250; big.terminal=True
    s=solve_ivp(f,(l0,np.log(cl.b*1e-4)),[d0,L0],method='LSODA',rtol=1e-10,atol=[1e-300,1e-9],events=[big],dense_output=True)
    row=[]
    for x in xs:
        l=np.log(cl.b*x)
        if l>l0: row.append('      -     '); continue
        if l<s.t[-1]-1e-12: row.append('  > 1e%d    '%(s.y[1,-1]/np.log(10))); continue
        y=s.sol(l); g=cl.geo(l,y[0]); row.append('%.2e(%.2f)'%(np.exp(min(y[1],690)),2*g[0]/g[5]))
    print("   %-26s"%name,' '.join(row))
print("   %-26s"%"r/b =",' '.join('%-12s'%('%g'%x) for x in xs),"   in brackets: depth 2m/R on the slice there")
l0=np.log(cl.b*.3); follow(l0,float(ray.sol(l0)[0]),0.0,"first ray (ln|C| from 0)")
for w in (.999,.9,.5,.1):
    C=up-(up-lo)*w
    try: end,V,R,l,d,ps=B.shoot(cl,T,C,ray,rtol=1e-10)
    except ValueError: continue
    g=cl.geo(l,d); L=np.log(g[5]**2*(1-g[6])/2)+ps; follow(l,d,L,"C outside %.4f (%s)"%(C,end))
