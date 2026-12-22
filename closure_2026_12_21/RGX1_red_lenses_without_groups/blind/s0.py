import numpy as np
c={k:np.load(f's_{k}.npy') for k in ('ra','dec','e1','e2','w','zb','mag','ext','mask')}
for k,v in c.items(): print(k,np.isfinite(v).mean(),np.percentile(v,[0,1,50,99,100]))
print(np.unique(c['mask'])[:20], (c['w']>0).mean())
n=np.load('REPO/_external_data/gap1/src_north.npy',mmap_mode='r').shape[1]
print('mag hist',np.histogram(c['mag'],bins=np.arange(17,26,.5)))
