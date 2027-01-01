"""ECS1, added after the second program's finding: smooth the singular point away and ask the action as written. The innermost shells (r < a) are replaced
by an even ball of the same mass that collapses at one moment; no light leaves it, every slice has a smooth centre and nothing is added by hand.
Which slice does it give at the time T, as the core shrinks?   usage: ecs1_smooth_core.py n b dT C_held C_free"""
import sys, warnings, numpy as np
from scipy.optimize import brentq
from ecs1_core import *
from ecs1_scan import touching
warnings.filterwarnings('ignore')
class Smooth(Cloud):
    def __init__(s,n,b,a): super().__init__(n,b); s.a=a; s.la=np.log(a*b); s.ma,_,s.da,_=Cloud.shell(s,s.la)
    def shell(s,l): return Cloud.shell(s,l) if l>s.la else (s.ma*np.exp(3*(l-s.la)),3.0,s.da,0.0)
n,b,dT,CA,CB=int(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),float(sys.argv[5]); p=touching(Cloud(n,b)); T=p['T']+dT
print("n = %d, b = %g, T = T_p + %g. Held hardest: C = %.6f ; without pull: C = %.6f"%(n,b,dT,CA,CB))
def slice_(cl,left):                                     # left = own time left to the core's collapse, at the centre
    l0=cl.la-np.log(1e5); d0=cl.da-left
    s1=run(cl,l0,d0+.5*cl.geo(l0,d0)[5]*cl.geo(l0,d0)[6],cl.geo(l0,d0)[6],l1=cl.la,rtol=1e-12)
    if s1.status!=0: return None
    q=finish(cl,run(cl,cl.la+1e-13,s1.y[0,-1],s1.y[1,-1],rtol=1e-12)); return q if q['ok'] else None
for a in map(float,sys.argv[6:]):
    cl=Smooth(n,b,a); F=lambda x:(lambda q: (q['T'] if q else 1e9)-T)(slice_(cl,np.exp(x)))
    xs=np.linspace(np.log(cl.ts0),np.log(1e-4*cl.ma),90); f=[F(x) for x in xs]; roots=[brentq(F,xs[i],xs[i+1],xtol=1e-15,rtol=1e-15) for i in range(len(xs)-1) if f[i]*f[i+1]<0 and max(abs(f[i]),abs(f[i+1]))<1e8 or (f[i]<0<=f[i+1])]
    for x in roots:
        q=slice_(cl,np.exp(x)); 
        if q: print("   core r/b = %-7g mass %.2e : slice with a smooth centre at this T: C = %.6f (T off by %.0e), from the free one %+.1e, share of the way to the held one %.1e"%(a,cl.ma,q['C'],q['T']-T,q['C']-CB,(CB-q['C'])/(CB-CA)))
    if not roots: print("   core r/b = %g: none found"%a)
