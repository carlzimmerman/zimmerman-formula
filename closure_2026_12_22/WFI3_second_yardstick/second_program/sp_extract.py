"""WFI3 second program, step 0: compact copies of the three catalogues (data only)."""
import os
for k in ("OMP_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import sys, numpy as np, h5py
from astropy.io import fits
C=sys.argv[1]
h=fits.open('_external_data/desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits',memmap=True)[1].data
f=np.asarray(h['Z_ASSIGNED_FLAG'])
print('flags',np.unique(f,return_counts=True))
np.savez(C+'/sky.npz',ra=np.asarray(h['RA'],float),dec=np.asarray(h['DEC'],float),z=np.asarray(h['Z'],float),
 m=np.asarray(h['LOGMSTAR'],float),q=np.asarray(h['QUIESCENT'],bool),flag=f.astype(int),gr=np.asarray(h['G_R'],float),mag=np.asarray(h['APP_MAG_R'],float))
g=h5py.File('_external_data/simba_m100n1024_s50_caesar/m100n1024_140.hdf5','r')
G=g['galaxy_data']; D=G['dicts']; H=g['halo_data/dicts']
gi=lambda n:np.asarray(D[n][:],float)
ph=G['parent_halo_index'][:].astype(int)
print('Simba galaxies',len(ph),'no parent',(ph<0).sum())
print('units', {n:dict(D[n].attrs) for n in ('masses.stellar','absmag.sdss_g')}, dict(G['pos'].attrs), dict(G['vel'].attrs), dict(H['virial_quantities.r200c'].attrs))
np.savez(C+'/simba.npz',pos=G['pos'][:].astype(float),vel=G['vel'][:].astype(float),cen=G['central'][:].astype(bool),ph=ph,sfr=G['sfr'][:].astype(float),
 ms=gi('masses.stellar'),ms30=gi('masses.stellar_30kpc'),g=gi('absmag.sdss_g'),r=gi('absmag.sdss_r'),nstar=G['nstar'][:],age=gi('ages.mass_weighted'),
 mg=gi('masses.gas'),m200=np.asarray(H['virial_quantities.m200c'][:],float),r200=np.asarray(H['virial_quantities.r200c'][:],float),hsm=np.asarray(H['masses.stellar'][:],float))
dt=np.dtype([('id','i8'),('descid','i8'),('upid','i8'),('flags','i4'),('updist','f4'),('pos','f4',6),('vmp','f4'),('lvmp','f4'),('mp','f4'),('m','f4'),('v','f4'),('r','f4'),('rank1','f4'),('rank2','f4'),('ra','f4'),('rarank','f4'),('A_UV','f4'),('sm','f4'),('icl','f4'),('sfr','f4'),('obs_sm','f4'),('obs_sfr','f4'),('obs_uv','f4'),('empty','f4')])
u=np.memmap('_external_data/universemachine_dr1_bolshoip/sfr_catalog_0.842842.bin',dtype=dt,mode='r')
print('UM rows',len(u),'record',dt.itemsize)
osm=np.array(u['obs_sm']); fl=np.array(u['flags'])
k=((fl&16)==0)&(osm>10**9.3)
u=np.array(u[k]); print('UM kept',len(u),'centrals',(u['upid']==-1).mean())
np.savez(C+'/um.npz',id=u['id'],upid=u['upid'],pos=u['pos'][:,:3],vel=u['pos'][:,3:],mp=u['mp'],m=u['m'],v=u['v'],vmp=u['vmp'],r=u['r'],sm=u['sm'],osm=u['obs_sm'],osfr=u['obs_sfr'],sfr=u['sfr'])
