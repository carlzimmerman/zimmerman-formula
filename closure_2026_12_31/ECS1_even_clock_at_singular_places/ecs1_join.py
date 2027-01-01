"""ECS1 C4 (b), C6, C8: does the outside notice the meeting? does the history with no pull go on for ever? sizes in seconds and km."""
import sys, warnings, numpy as np
from scipy.integrate import quad
from ecs1_core import *
from ecs1_scan import touching
from ecs1_after import past
warnings.filterwarnings('ignore')
if sys.argv[1]!='sizes':
    n,b=int(sys.argv[1]),float(sys.argv[2]); cl=Cloud(n,b); p=touching(cl); Tp=p['T']
    B=[]; A=[]
    for dc in -cl.ts0*np.geomspace(3e-5,2e-2,16): r=finish(cl,from_centre(cl,dc)); B.append((r['T']-Tp,r['C'],r['tb']))
    for lx in np.linspace(-4.2,-1.25,16):
        r=past(cl,np.log(cl.b)+lx)
        if r and r['ok']: A.append((r['T']-Tp,r['C'],r['tb']))
    B=np.array(sorted(B)); A=np.array(sorted(A)); print("n = %d, b = %g, T_p = %.4f"%(n,b,Tp))
    w=min(-B[0,0],A[-1,0],3.0); b1=B[B[:,0]>-w]; a1=A[A[:,0]<w]
    for name,c,val in (('C outside',1,p['C']),('falling time at the surface',2,p['tb'])):
        fb=np.polyfit(b1[:,0],b1[:,c]-val,3); fa=np.polyfit(a1[:,0],a1[:,c]-val,3)
        print("   %-28s slope in T just before %.6f, just after %.6f ; jump in value %.1e"%(name,fb[-2],fa[-2],abs(fa[-1]-fb[-1])))
    # late: the no-pull slice at the cloud's surface moment t_b -> its last value
    lo,hi=-.02,0.0; out=lambda lx,eps:past(cl,np.log(cl.b)+lx,eps)
    rows=[]
    for eps in (1e-2,1e-3,1e-4,1e-5,1e-6,1e-7,1e-8,1e-9):
        r=out(-.3,eps); rows.append((eps,r['T']-Tp,r['C'],r['Rb'],r['ok'],r['eR']))
    print("   late: the slice leaves the throat ever later:"); 
    ok=[q for q in rows if q[4]]; d=np.diff([q[1] for q in ok]); print("      T grows by %s for each factor of ten (an ordinary hole: %.4f)"%(np.round(d[-4:],4),1.5*np.sqrt(6)/2*np.log(10)))
    for q in rows: print("      start %.0e off the throat: out %s, T - T_p = %.3f, C - 3 sqrt(3)/4 = %+.2e, R_surface %.4f"%(q[0],q[4],q[1],q[2]-CC,q[3]))
else:
    f=lambda E2:quad(lambda r:1/np.sqrt(E2-1+2/r),1.5,2)[0]; h=quad(lambda x:2*x/np.sqrt(2/(2-x*x)-1) if x>0 else 2*np.sqrt(2.),0,np.sqrt(.5))[0]
    t1=(2/3)*(2**1.5-1.5**1.5)/S2
    print("own time between the horizon and the last slice (R = 1.5 G M/c^2), in G M/c^3: falling from rest far away %.4f, longest possible %.4f"%(t1,h))
    for nm,M in (('10 Msun',10),('Sgr A*, 4.3e6 Msun',4.3e6),('M87*, 6.5e9 Msun',6.5e9)): s=M*4.925491e-6; print("   %-20s %.3e s , longest %.3e s ; last slice at %.3e km"%(nm,t1*s,h*s,1.5*M*1.476625))
    print("lean of even slices outside an ordinary hole, 3 sqrt(3)/4 (G M/R c^2)^2 : at 1000 G M/c^2 %.1e of light speed"%(CC*1e-6))
    print("slices held for good by a point in empty space (most pull), after a clock time T since the meeting: lean at distance R")
    for x in (1,1.5,2,3,5,10,30): C=(1/1.8540746773)**2; print("   R = %4.1f c T : %.4f of light speed"%(x,C/np.sqrt(x**4+C*C)))
