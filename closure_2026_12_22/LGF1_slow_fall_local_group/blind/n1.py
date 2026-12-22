# solutions with one later minimum: trajectory shape, forward re-integration from time 0
from core import *
import json
r=json.load(open('m1.json')); L=770*82.4
def fw(dp,GM,K,mu,lb):
    ton=T0-lb; y=[dp,1e-12]; ev=lambda t,y:y[1]; o=[]
    for a,b,on in((0,ton,False),(ton,T0,True)):
        f=lambda t,y:[y[1],acc(y[0],GM,K,mu,L,on)]
        s=solve_ivp(f,(a,b),y,method='LSODA',rtol=1e-11,atol=1e-10,events=ev); y=list(s.y[:,-1])
        o+=[(round(t/U,2),round(float(q[0]),1)) for t,q in zip(s.t_events[0],s.y_events[0]) if t>1e-3]
        if not on: o.append(('t_on',round(y[0],1),round(y[1],1)))
    return y,o
for k,e in r.items():
    s,nm=k.split('|'); M,K=pair(s); mu,z=[(m,q) for n,m,q in CASES if n==nm][0]; lb=lb_on(z)
    for tag in('vr','vr1'):
        for v in e[tag]:
            # periapsis distance at time 0 by backward integration
            y=[770.,v]
            for a,b,on in ((0,min(lb,T0),True),(min(lb,T0),T0,False)):
                if b<=a: continue
                g=lambda t,y:[-y[1],-acc(y[0],G*M,K,mu/1e3,L,on)]
                y=list(solve_ivp(g,(a,b),y,method='LSODA',rtol=1e-11,atol=1e-10).y[:,-1])
            out='' 
            if z and z>0: Y,o=fw(y[0],G*M,K,mu/1e3,lb); out='forward: d,v today %.2f %.2f extrema %s'%(Y[0],Y[1],o)
            print(k,tag,round(v,3),'d at time0 = %.2f v=%.1e'%tuple(y),out)
