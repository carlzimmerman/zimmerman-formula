from rays1 import *
from scipy.optimize import brentq
r0,b=3.1688611207631516,5.217611957373552
r1=brentq(lambda r:r**3-b*b*(r-2),3.0001,4); print('turning radius',r1,'start',r0,'(dr/ds)^2/E^2',1-(1-2/r0)*b*b/r0**2)
def start(r0,b,sc):
    v=np.sqrt(2/r0); f=1-2/r0; kr=-np.sqrt(max(0,1-f*b*b/r0**2)); k0=(1+v*kr)/f
    return np.array([0,r0,0,0.]),sc*np.array([k0,kr,b/r0,0])
n=bad=0
for j in range(60):
    if j==0: r,B=r0,b
    else:
        B=np.sqrt(27)*(1+10**rng.uniform(-4,-.5)); rt=brentq(lambda r:r**3-B*B*(r-2),3.0001,30); r=rt+10**rng.uniform(-8,0)
    x,k=start(r,B,1.); sq=q(x,k,1.,1); 
    F=lambda t,y:np.r_[y[4:],bend(y[:4],y[4:],1.,1)]
    ev=lambda t,y:y[1:4]@y[5:8]
    S=solve_ivp(F,(0,60),np.r_[x,k],method='DOP853',rtol=1e-9,atol=1e-11,events=[ev]); 
    te=[t for t in S.t_events[0] if t>1e-12]; ok=len(te)==1 and rad(S.y_events[0][-1][:4])>3 and rad(S.y[:4,-1])>r
    n+=1; bad+=not ok
    if j==0 or not ok: print(j,'r-start,b',r,B,'turn params',S.t_events[0],'r end',rad(S.y[:4,-1]))
print('near-turning rays',n,'bad',bad)
