"""which weight outward gives the clearest shape? made-up clusters only"""
import time; from core import *
c,P=clusters(); o=pd.read_pickle(EXT+'/open.pkl'); rh=hists(o.id.values,o.r.values,c); L=Lib('newton'); print(len(L.q)); g=np.arange(0,len(c),6); cc=c.iloc[g].reset_index(drop=True)
t0=time.time(); cw=lost(L,c,P,rh,'far'); print('share listed',cw.round(2),'%.0f s'%(time.time()-t0)); nb=neighbours(L,cc,cw,1.,1.,1.,10); rng=np.random.default_rng(1)
W={'r':lambda r,u:r,'r2':lambda r,u:r*r,'u2/(1+u2)':lambda r,u:u*u/(1+u*u),'u3/(4+u2)':lambda r,u:u**3/(4+u*u),'min(u,2)^1.5':lambda r,u:np.minimum(u,2)**1.5,'min(u,2.5)^2':lambda r,u:np.minimum(u,2.5)**2,'min(u,2)':lambda r,u:np.minimum(u,2),'1':lambda r,u:1+0*r}
R={k:[] for k in W}; R['log width']=[]; R['log mad']=[]; Lx={k:np.zeros((len(cc),2)) for k in R}
for i in range(len(cc)):
    A={k:[] for k in R}
    for s in nb[i]:
        z=look(L,s,P[g[i]],cc.mlim[i],1.,cw,'far',rng,min(cc.n[i],300),10)
        if z is None: continue
        x,y=(q-np.median(q,-1,keepdims=True) for q in z); r=np.hypot(x,y)+1e-9; co=(x*x-y*y)/r**2; u=r/np.median(r,-1,keepdims=True)
        for k,f in W.items(): w=f(r,u); A[k].append((w*co).sum(-1)/w.sum(-1))
        A['log width'].append(np.log(x.std(-1)/y.std(-1))); A['log mad'].append(np.log(np.median(abs(x),-1)/np.median(abs(y),-1)))
    for k in A: q=np.concatenate(A[k]); Lx[k][i]=q.mean(),q.std()
for k in R: print('%-14s mean %.4f one-sky %.4f  power %.2f'%(k,*Lx[k].mean(0),np.sqrt((Lx[k][:,0]**2/Lx[k][:,1]**2).sum())))
