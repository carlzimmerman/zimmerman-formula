from lib2 import *
# 1. the orbits against step-by-step motion; 2. Newton limit against Kepler's formula
from scipy.integrate import solve_ivp
for law in ('newt','can','alt'):
    b,y,a0=LAW[law]; g0=.06*a0; Y=y*a0/g0
    acc=lambda r:(1+b*Y*r*r/(1+Y*r*r))**2/r**2
    v,e,w=orbits(law,40,g0,400000,np.random.default_rng(1)); print(law,'boost',round(boost(law,g0),4),'mean v2 even/x=1/x=3',[round(float((w*e**x*(v**2).sum(1)).sum()/(w*e**x).sum()),4) for x in (0,1,3)],'max v',round(float(np.hypot(*v.T).max()),4))
    # brute force: one shape, many a: chance and mean v2 at separation 1 from walked orbits
    rng=np.random.default_rng(2); num=den=0; vr2=0
    for a in np.exp(np.linspace(np.log(.56),np.log(7.4),160)):
        ee=.8; r1=a*(1+ee); lo,hi=.2,1.5
        def go(f,T=None):
            v0=f*np.sqrt(acc(r1)*r1)
            pe=lambda t,Y_:Y_[0]*Y_[2]+Y_[1]*Y_[3]
            pe.terminal=True; pe.direction=1
            return solve_ivp(lambda t,Y_:[Y_[2],Y_[3],-acc(np.hypot(Y_[0],Y_[1]))*Y_[0]/np.hypot(Y_[0],Y_[1]),-acc(np.hypot(Y_[0],Y_[1]))*Y_[1]/np.hypot(Y_[0],Y_[1])],[0,50*a**1.5],[r1,0,0,v0],events=pe,rtol=1e-8,atol=1e-10,dense_output=True)
        from scipy.optimize import brentq
        def per(f): S=go(f); return np.hypot(S.y[0,-1],S.y[1,-1])-a*(1-ee)
        f=brentq(per,.25,.75,xtol=1e-5); S=go(f); t=np.linspace(0,S.t[-1],20001)[1:-1]; X=S.sol(t); r=np.hypot(X[0],X[1]); k=r>1.0005
        vr=(X[0]*X[2]+X[1]*X[3])/r; vt=(X[0]*X[3]-X[1]*X[2])/r; W=(1/(r*np.sqrt(np.maximum(r*r-1,1e-9))))*k; st2=1/r**2
        A=a*40; Na=(A**-1.99)*a; den+=Na*W.mean(); num+=Na*(W*(vr**2*st2+vt**2*.5*(1-st2)+.5*vt**2)).mean(); vr2+=Na*(W*(vr**2*st2+vt**2*.5*(1-st2))).mean()
    k=abs(e-.8)<.01; print('  e=.8: walked v2 %.4f radial part %.4f | program %.4f %.4f'%(num/den,vr2/den,(w*(v**2).sum(1))[k].sum()/w[k].sum(),(w*v[:,0]**2)[k].sum()/w[k].sum()))
