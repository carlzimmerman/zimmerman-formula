from lib import *; from mask import Map
from astropy.io import fits
a=fits.getdata(R+'_external_data/lam1_kids_bright_2026_11_03/KiDS_DR4_brightsample.fits',1); mk=np.asarray(a['MASK']).astype('i8'); md=np.asarray(a['masked'])
b=np.load(D+'bright.npz'); u=Map()(wrap(b['ra']),b['dec'])
for bit in range(16):
    s=(mk>>bit)&1==1; print(bit,s.sum(),'masked frac %.3f'%(md[s].mean() if s.any() else -1),'usable %.3f'%(u[s].mean() if s.any() else -1))
print('bits of masked==0:',np.unique(mk[md==0])[:20])
v,c=np.unique(mk[(md==1)&u],return_counts=True); o=np.argsort(-c)[:12]; print('masked & usable:',list(zip(v[o],c[o])))
v,c=np.unique(mk[(md==0)&~u],return_counts=True); print('unmasked & unusable:',list(zip(v,c))[:10])
sm=np.load(D+'s_mask.npy'); print('src mask',np.unique(sm,return_counts=True))
