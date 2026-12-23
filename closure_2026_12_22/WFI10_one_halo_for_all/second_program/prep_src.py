import numpy as np
E='_external_data/'
x=np.load(E+'fsk1/legacy_north.npy',mmap_mode='r')
C=.1; R0,D0=120.,-8.; NX,NY=1260,160
ra=np.array(x[0]); de=np.array(x[1]); print(ra.min(),ra.max(),de.min(),de.max(),flush=True)
cell=(((de-D0)/C).astype('i4')*NX+((ra-R0)/C).astype('i4')); o=np.argsort(cell,kind='stable').astype('i4'); cs=cell[o]
ST=np.searchsorted(cs,np.arange(NX*NY+1)).astype('i8'); np.save('s_start.npy',ST); del cs,cell
np.save('s_ra.npy',ra[o]); np.save('s_de.npy',de[o]); del ra,de
for i,n in ((2,'e1'),(3,'e2'),(4,'w'),(5,'zb'),(7,'tb')): v=np.array(x[i]); print(n,v.min(),v.max(),flush=True); np.save(f's_{n}.npy',v[o].astype('f4' if n!='tb' else 'i4')); del v
