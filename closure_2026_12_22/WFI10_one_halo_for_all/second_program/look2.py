import numpy as np
E='_external_data/'
c=np.load('cat.npz')
for k in c.files:
    v=c[k].astype(float); g=np.isfinite(v); print(k,c[k].dtype,np.percentile(v[g],[0,1,5,50,95,99,100]),(~g).sum())
f=c['Z_ASSIGNED_FLAG']; print(np.unique(f,return_counts=True),np.unique(c['QUIESCENT'],return_counts=True))
S=np.load(E+'fsk1/sky.npz'); print({k:(S[k].shape,S[k].dtype) for k in S.files})
L=np.load(E+'lvm1/light.npz'); print({k:(L[k].shape) for k in L.files}); print(L['GR'],L['cal'],L['cal3'])
z,m,r=c['Z'],c['LOGMSTAR'],c['APP_MAG_R']
# completeness of the flux limit: magnitude percentiles per mass and redshift
for (a,b),mm in (((.02,.09),9.5),((.09,.15),10.),((.15,.2),10.3),((.2,.25),10.9),((.25,.3),11.05)):
    for zz in (b,):
        k=(np.abs(z-zz)<.005)&(np.abs(m-mm)<.05); print('z',zz,'m',mm,k.sum(),'r pct',np.percentile(r[k],[5,50,90,99]).round(2))
