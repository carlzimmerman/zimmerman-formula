from lib import *; import time
from scipy.cluster.vq import kmeans2
from scipy.spatial import cKDTree
l=dict(np.load(D+'lens.npz')); rd=np.load(D+'rand.npz'); c,o=loadsrc(); t=time.time(); ed=[60,100,160,250]
def sums(ra,de,z): return shear(c,o['e1'],o['e2'],o['w'],o['zb'],o['chi'],ra,de,z,ed,e2s=-1.)
SL=sums(l['ra'],l['dec'],l['z']); SR=np.concatenate([sums(rd['ra'][i:i+400000],rd['dec'][i:i+400000],l['z'][rd['parent'][i:i+400000]]) for i in range(0,len(rd['ra']),400000)]); print('pairs %.0fs'%(time.time()-t))
u=lambda ra,dec: np.c_[np.cos(np.radians(dec))*np.cos(np.radians(ra)),np.cos(np.radians(dec))*np.sin(np.radians(ra)),np.sin(np.radians(dec))]
xr=u(rd['ra'],rd['dec']); cen,_=kmeans2(xr[::20],40,minit='++',seed=11,iter=60); T=cKDTree(cen); pl=T.query(u(l['ra'],l['dec']))[1]; prn=T.query(xr)[1]
print('patches: randoms per patch',np.sort(np.bincount(prn,minlength=40))[[0,1,20,38,39]],'lenses',np.sort(np.bincount(pl,minlength=40))[[0,1,20,38,39]])
np.savez(D+'sums.npz',SL=SL.astype('f8'),SR=SR.astype('f4'),pl=pl,pr=prn)
