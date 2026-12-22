from m2 import *
import m2
def lam(M,K,mu,lb,d=770.,v=-109.3,vt=82.4,t0=T0):
    L=d*vt
    f=lambda x:min(tper(d,v,G*M*x,K,mu/1e3,L,lb),1e4)-t0
    g=np.geomspace(.4,40,60); a=f(g[0])
    for i in range(1,len(g)):
        b=f(g[i])
        if a>0>=b:
            x=brentq(f,g[i-1],g[i],xtol=1e-8)
            if abs(f(x))<1e-3: return x
        a=b
    return np.nan
C=[('none',0,None),('mu0 always',0.,-1),('mu0 z0.5',0.,.5)]
if __name__=='__main__':
    for s in 'AB':
        M,K=pair(s)
        for nm,mu,z in C:
            lb=lb_on(z); o={}
            o['base']=lam(M,K,mu,lb)
            o['vt0']=lam(M,K,mu,lb,vt=0.); o['vt57']=lam(M,K,mu,lb,vt=57.)
            o['d750']=lam(M,K,mu,lb,d=750.); o['v-125']=lam(M,K,mu,lb,v=-125.)
            if z and z>0:
                for lag in (1,2,3): o['lag%d'%lag]=lam(M,K,mu,lb-lag*U)
            if z:
                o['K+1%']=lam(M,K*1.01,mu,lb); o['K+2.3%']=lam(M,K*1.023,mu,lb)
            # periapsis distance at base lam
            print(s,nm,{k:round(float(v),3) for k,v in o.items()},flush=True)
