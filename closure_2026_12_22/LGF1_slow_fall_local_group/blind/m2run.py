from m2 import *
import json
r=json.load(open('m1.json')); L=770*82.4
print('quadrature check: set case | vr ODE quad | lam ODE quad | T(v=0-) Gyr by quadrature')
for s in 'AB':
    M,K=pair(s)
    for nm,mu,z in CASES:
        e=r[s+'|'+nm]; lb=lb_on(z); o=[]
        for v in e['vr']: o.append(sroot(lambda x:tper(770.,x,G*M,K,mu/1e3,L,lb),v))
        l=[sroot(lambda x:tper(770.,-109.3,G*M*x,K,mu/1e3,L,lb),v) for v in e['lam']]
        # dense scan for vr by quadrature, independent root count
        g=np.concatenate([-np.geomspace(500,.02,160),np.geomspace(.02,500,160)])
        T=np.array([min(tper(770.,x,G*M,K,mu/1e3,L,lb),1e5) for x in g])-T0
        T[~np.isfinite(T)]=1e5
        sc=[(round(g[i],1),round(g[i+1],1)) for i in range(len(g)-1) if T[i]*T[i+1]<0]
        n=159; 
        print(s,nm,'|',np.round(e['vr'],4),np.round(o,4),'|',np.round(e['lam'],5),np.round(l,5),'| T(0-)=%.2f T(0+)=%.2f'%((T[n]+T0)/U,(T[n+1]+T0)/U),'crossings',sc,flush=True)
