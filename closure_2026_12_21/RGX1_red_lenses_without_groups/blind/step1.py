# lens sample + isolation
from lib import *
b=dict(np.load(D+'bright.npz')); lm=np.where(b['med']<0,b['best'],b['med'])+.18; col=b['mu']-b['mr']
print('K check: Sigma_crit(zl=.3,zs=.8)=%.1f Msun/pc2'%(1/(K*chi(.3)/1.3*(chi(.8)-chi(.3))/chi(.8))),' Da(.3)=%.1f'%Da(.3),'DM(.3)=%.2f'%DM(.3))
good=(np.abs(b['mr'])<40)&(b['z']>0)
fin=np.isfinite(col)&(np.abs(b['mu'])<40)
print('mr bad %d, mu bad %d'%((~good).sum(),(np.abs(b['mu'])>=40).sum()))
cand=np.where((b['masked']==0)&(b['z']>.1)&(b['z']<.5)&(lm>=10.9)&(lm<11.3)&good&fin)[0]
cu=np.where((b['masked']==0)&(b['z']>.1)&(b['z']<.5)&(lm>=10.9)&(lm<11.3)&good)[0]
print('candidates',len(cand),'if |mu|<40 not asked',len(cu),'colour of those',np.unique(col[np.setdiff1d(cu,cand)]>2.2,return_counts=True))
for nm,sel in (('all bright',good),('unmasked only',good&(b['masked']==0))):
    i=np.where(sel)[0]; c=Cat(b['ra'][i],b['dec'][i]); n=isol(c,np.ascontiguousarray(b['mr'][i][c.o]),np.ascontiguousarray(b['z'][i][c.o]),b['ra'][cand],b['dec'][cand],b['z'][cand],b['mr'][cand])
    k=cand[n==0]; print(nm,'isolated',len(k),'red',(col[k]>2.2).sum(),'blue',(col[k]<=2.2).sum())
    if nm=='all bright': np.savez(D+'lens.npz',idx=k,ra=b['ra'][k],dec=b['dec'][k],z=b['z'][k],lm=lm[k],col=col[k],red=col[k]>2.2,mr=b['mr'][k],blank=b['med'][k]<0)
l=np.load(D+'lens.npz')
for q,s in (('red',l['red']),('blue',~l['red'])): print(q,s.sum(),'z med %.3f'%np.median(l['z'][s]),'z pct',np.percentile(l['z'][s],[10,25,75,90]).round(3),'lm mean %.3f'%l['lm'][s].mean(),'blank %.3f'%l['blank'][s].mean(),'south',(l['dec'][s]<-10).sum())
