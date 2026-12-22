"""Blind check: the bright-sample mask is stricter than the shear mask. Flag random points whose nearest bright-sample
galaxy (masked or not) is masked, and look at the pair-count boost in the outer rings, where it must go to 1."""
from stacklib import *
from astropy.io import fits
from scipy.spatial import cKDTree
B=fits.getdata('_external_data/lam1_kids_bright_2026_11_03/KiDS_DR4_brightsample.fits',1)
x=lambda a,d:np.c_[np.cos(np.deg2rad(d))*np.cos(np.deg2rad(a)),np.cos(np.deg2rad(d))*np.sin(np.deg2rad(a)),np.sin(np.deg2rad(d))]
t=cKDTree(x(np.asarray(B['RAJ2000'],float),np.asarray(B['DECJ2000'],float))); mk=np.asarray(B['masked'])
for tag,regs in(('W',('north','south')),('S',('north',))):
    R=[np.load(TMP+f'rand_{tag}_{r}.npz') for r in regs]; ra=np.concatenate([q['ra'] for q in R]); dec=np.concatenate([q['dec'] for q in R])
    d,j=t.query(x(ra,dec),k=3); f=(mk[j]==0).all(1)&(np.rad2deg(d[:,0])<0.1); np.save(TMP+f'rgood_{tag}.npy',f); print(tag,'random points in the unmasked bright-sample area',f.mean(), 'nearest only',(mk[j[:,0]]==0).mean())
    s=Sample(tag); m=np.nan_to_num(s.T['med'])
    for a,b in((10.6,10.9),(10.9,11.1),(11.1,11.3),(11.3,11.5)):
        q=(m>=a)&(m<b); s1=s.stack(q,m=s.T['med']); s2=s.stack(q,m=s.T['med'],rmask=f)
        print(' %.1f boost, all randoms %s\n      boost, randoms in lens area %s +- %s'%(a,np.round(s1.boost,3),np.round(s2.boost,3),np.round(s2.eb,3)))
        u,v=s1.N('can_1000'),s2.N('can_1000'); print('      N %.2f -> %.2f [%.2f,%.2f]'%(u['N'],v['N'],v['lo'],v['hi']),'DS',np.round(s2.ds[RING],1),np.round(s2.err[RING],1))
