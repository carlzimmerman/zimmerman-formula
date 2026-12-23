import numpy as np
F='_external_data/universemachine_dr1_bolshoip/sfr_catalog_0.842842.bin'
DT=np.dtype([("id","i8"),("descid","i8"),("upid","i8"),("flags","i4"),("ud","f4"),("pos","f4",(6,)),("vmp","f4"),("lvmp","f4"),("mp","f4"),("m","f4"),("v","f4"),("r","f4"),("rank1","f4"),("rank2","f4"),("ra","f4"),("rarank","f4"),("A_UV","f4"),("sm","f4"),("icl","f4"),("sfr","f4"),("obs_sm","f4"),("obs_sfr","f4"),("obs_uv","f4"),("empty","f4")])
assert DT.itemsize==128
fh=open(F,'rb'); G=[];Hh=[];n=0;fl={}
while True:
    b=np.fromfile(fh,dtype=DT,count=1000000)
    if len(b)==0: break
    n+=len(b); u,cn=np.unique(b['flags'],return_counts=True)
    for a,c in zip(u,cn): fl[int(a)]=fl.get(int(a),0)+int(c)
    b=b[(b['flags']&16)==0]
    g=(np.maximum(b['sm'],b['obs_sm'])>10**8.2)
    q=b[g]; G.append(dict(cen=q['upid']==-1,orph=(q['flags']&8)>0,pos=q['pos'].copy(),m=q['m'],mp=q['mp'],v=q['v'],vmp=q['vmp'],r=q['r'],sm=q['sm'],osm=q['obs_sm'],id=q['id'],upid=q['upid']))
    h=(b['upid']==-1)&(b['m']>1e10); q=b[h]; Hh.append(dict(pos=q['pos'][:,:3].copy(),m=q['m'],v=q['v'],r=q['r'],id=q['id']))
np.savez('sim_gal.npz',**{k:np.concatenate([a[k] for a in G]) for k in G[0]}); np.savez('sim_hal.npz',**{k:np.concatenate([a[k] for a in Hh]) for k in Hh[0]})
print(n,fl,sum(len(a['m']) for a in G),sum(len(a['m']) for a in Hh))
g=np.load('sim_gal.npz')
for k in ('pos','m','v','r','sm','osm'): print(k,np.percentile(g[k],[0,1,50,99,100]))
c=g['cen']; k=c&(g['m']>1e13); print('r(kpc/h?) of 1e13 halos',np.median(g['m'][k]),np.median(g['r'][k]),'orphans',g['orph'].sum(),'orph & cen',(g['orph']&c).sum())
