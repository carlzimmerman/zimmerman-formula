import h5py, numpy as np
f=h5py.File('REPO/_external_data/simba_m100n1024_s50_caesar/m100n1024_140.hdf5','r')
sa=dict(f['simulation_attributes'].attrs); print({k:v for k,v in sa.items() if np.ndim(v)==0})
g=f['galaxy_data']; h=f['halo_data']
print(sorted(g['dicts'].keys())); print(sorted(h['dicts'].keys()))
for k in ['masses.stellar','masses.HI','masses.dm_30kpc']: print(k,dict(g['dicts'][k].attrs))
out={}
out['central']=g['central'][:]; out['ph']=g['parent_halo_index'][:]; out['sfr']=g['sfr'][:]
for k,n in [('masses.stellar','ms'),('masses.HI','mhi'),('masses.dm_30kpc','dm30'),('rotation.stellar_kappa_rot','krot')]: out[n]=g['dicts'][k][:]
for k,n in [('virial_quantities.m200c','m200c'),('virial_quantities.m2500c','m2500c'),('masses.dm','hdm'),('masses.total','htot')]: out['h_'+n]=h['dicts'][k][:]
for extra in ['masses.stellar_30kpc','masses.HI_30kpc','masses.H2']:
    if extra in g['dicts']: out[extra]=g['dicts'][extra][:]
for k,v in out.items(): print(k,v.shape,v.dtype,v[:3])
np.savez('simba_cols.npz',**out)
