from core import *
import sys,json,time
res={}
print('t_on(z=.5) lookback Gyr',tlook(.5),' t_on',13.8-tlook(.5),' age LCDM',2/3/np.sqrt(OL)/H0/U*np.arcsinh(np.sqrt(OL/Om)))
def T(n,**k):
    p=back(tmax=1.25*T0,**k)
    return p[n]/U if len(p)>n else np.inf
def roots(fun,grid):
    v=[fun(x) for x in grid]; r=[]
    for i in range(len(grid)-1):
        a,b=v[i]-13.8,v[i+1]-13.8
        if np.isfinite(a) and np.isfinite(b) and a*b<0 or (np.isfinite(a)!=np.isfinite(b) and min(a,b)<0):
            g=lambda x: min(fun(x)-13.8,50)
            x=brentq(g,grid[i],grid[i+1],xtol=1e-9)
            if abs(fun(x)-13.8)<1e-3: r.append(x)
    fin=[(q,x) for q,x in zip(v,grid) if np.isfinite(q)]
    return r,(max(fin) if fin else None)
if __name__=='__main__':
    t00=time.time()
    L=770*82.4
    for s in sys.argv[1]:
        M,K=pair(s)
        for nm,mu,z in CASES:
            kw=dict(d0=770.,GM=G*M,K=K,mu=mu/1000.,L=L,lbon=lb_on(z))
            grid=np.concatenate([-np.geomspace(400,.05,40),np.geomspace(.05,400,40)])
            r0,mx=roots(lambda v:T(0,v0=v,**kw),grid)
            r1,_=roots(lambda v:T(1,v0=v,**kw),grid)
            lg=np.geomspace(.3,60,45)
            k2={k:v for k,v in kw.items() if k!='GM'}
            l0,_=roots(lambda lam:T(0,v0=-109.3,GM=G*M*lam,**k2),lg)
            l1,_=roots(lambda lam:T(1,v0=-109.3,GM=G*M*lam,**k2),lg)
            pos=[(T(0,v0=v,**kw),v) for v in np.geomspace(.05,400,40)]
            pos=[p for p in pos if np.isfinite(p[0])]
            res[s+'|'+nm]=dict(vr=r0,vr1=r1,lam=l0,lam1=l1)
            print(s,nm,'K=%.5f'%K,'vr n0',np.round(r0,3),'vr n1',np.round(r1,3),'maxT(v>0)=%.2f at %.1f'%max(pos),'| lam n0',np.round(l0,4),'lam n1',np.round(l1,4),'%.0fs'%(time.time()-t00),flush=True)
    json.dump(res,open('m1_'+sys.argv[1]+'.json','w'),indent=1)
