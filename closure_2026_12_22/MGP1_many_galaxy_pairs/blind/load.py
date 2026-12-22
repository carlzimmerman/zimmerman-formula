import numpy as np
from astropy.io import fits
E='REPO/_external_data/'
f=fits.open(E+'desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits',memmap=True)[1].data
d={k:np.array(f[k]) for k in ['RA','DEC','Z','LOGMSTAR','QUIESCENT','Z_ASSIGNED_FLAG','APP_MAG_R']}
np.savez('desi.npz',**d)
fl=d['Z_ASSIGNED_FLAG'];print(np.unique(fl,return_counts=True))
print({k:(np.nanmin(v),np.nanmedian(v),np.nanmax(v),np.isnan(v).sum()) for k,v in d.items() if v.dtype.kind=='f'})
dt=np.dtype([('id','i8'),('descid','i8'),('upid','i8'),('flags','i4'),('updist','f4'),('pos','f4',6),('vmp','f4'),('lvmp','f4'),('mp','f4'),('m','f4'),('v','f4'),('r','f4'),('rank1','f4'),('rank2','f4'),('ra','f4'),('rarank','f4'),('A_UV','f4'),('sm','f4'),('icl','f4'),('sfr','f4'),('obs_sm','f4'),('obs_sfr','f4'),('obs_uv','f4'),('empty','f4')])
m=np.memmap(E+'universemachine_dr1_bolshoip/sfr_catalog_0.842842.bin',dtype=dt,mode='r')
print(len(m),dt.itemsize)
out=[]
for i in range(0,len(m),500000):
    c=np.array(m[i:i+500000]); out.append(c[((c['flags']&16)==0)&(c['obs_sm']>10**9.3)][['id','upid','flags','pos','mp','m','v','r','sm','obs_sm','obs_sfr']])
o=np.concatenate(out);print(len(o));np.save('sim.npy',o)
c=o[(o['upid']<0)]; print(np.median(c['m']/(4/3*np.pi*(c['r']/1e3)**3)/2.775e11), 'overdensity if Msun/h')
print(np.median(c['v']**2*(c['r']*.842842)/4.30091e-6/c['m']),'V^2 r_phys(kpc/h)/G m')
print(np.percentile(np.log10(c['m']),[1,50,99]),o['pos'].min(0),o['pos'].max(0))
