from attack import *
from astropy.io import fits
t=fits.open(RP+'desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits')[1].data;zz=np.array(t['Z']).astype(float);fl=np.array(t['Z_ASSIGNED_FLAG']);lm=np.load(RP+'mss1_blind/lm_cor.npy');g_=(fl==0)|(fl==-1)
sk=2680*(np.pi/180)**2/3;so=np.argsort(-lms0)
setm(select(lms0,seed=3),lms0);rep('other random draw 3')
for g,(lo,hi) in enumerate(((.02,.13),(.13,.2),(.2,.3))):
    l=np.sort(lm[g_&(zz>lo)&(zz<hi)&(lm>9)])[::-1];nn=np.arange(1,len(l)+1)/(sk*(Dc(hi)**3-Dc(lo)**3)*.8038)
    l2=np.empty_like(lms0);l2[so]=np.interp((np.arange(len(so))+.5)/(L/h)**3,nn,l)
    print('group',g,'shift of sim star mass at 10.6, 11.0, 11.3:',[(np.median((l2-lms0)[abs(lms0-x)<.03])).round(3) for x in (10.6,11,11.3)])
    setm(select(l2),l2);rep('sim ranked to numbers of group %d'%g)
