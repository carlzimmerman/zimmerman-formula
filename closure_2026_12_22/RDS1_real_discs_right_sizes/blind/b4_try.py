import time; from b3_bend import *
t=time.time(); g=Geo(); d=data(); Rd,M2,R2,rs,au=prep(d); print('light check',g.light_check,'weights sum (shift costs no w1)',g.w.sum(),abs(g.w).sum())
for n,x in(('Rd',Rd),('lgMb',np.log10(d['Mb'])),('M2/Mb',M2),('R2/Rd',R2),('rs/Rd',rs),('eta can',au/A0['canonical'])): print(n,np.percentile(x,[0,5,16,50,84,95,100]))
i=np.arange(0,3968,16); pc=lambda x:np.percentile(x,[1,16,50,84,99]).round(4)
def run(g,**k): return solve(g,(au/A0['canonical'])[i],M2[i],R2[i],rs[i],**k)
u=1e-12/au[i]*d['ob'][i]; u0=1e-12/au[i]
b=run(g); print('rigid w1 per 1e-12',pc(b['rigid']*u0),'live',pc(b['live']*u0)); print('live/rigid',pc(b['live']/b['rigid']),'ah/asys',pc(b['ah']),'bal',abs(b['bal']).max(),time.time()-t,flush=True)
for k in('centre','far','strict'):
    c=run(g,gauge=k); print(k,'live/rigid',pc(c['live']/c['rigid']),'ah/asys',pc(c['ah']))
c=run(g,gauge='disc',source=False); print('no disc source',pc(c['live']/c['rigid']),pc(c['ah'])); c=run(g,gauge='strict',source=False); print('no disc source strict',pc(c['live']/c['rigid']))
for lab,k in(('coarse FE',dict(tab='t_m1n1.npz')),('finer rings',dict(tab='t_m2n2.npz')),('finer radial',dict(nr=320)),('coarser radial',dict(nr=80))):
    c=run(Geo(**k)); print(lab,'rigid ratio',pc(c['rigid']/b['rigid']),'live ratio',pc(c['live']/b['live']),flush=True)
