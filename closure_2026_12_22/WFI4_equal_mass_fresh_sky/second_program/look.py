import numpy as np
R='REPO/_external_data/'
d=np.load(R+'wfi4/sky.npz')
for k in d.files: a=d[k]; print(k,a.dtype,a.shape,np.nanmin(a),np.nanmax(a),np.isnan(a).sum() if a.dtype.kind=='f' else '')
for s in (0,1,2): print(s,(d['sky']==s).sum(), d['red'][d['sky']==s].mean())
f4=['updist','x','y','z','vx','vy','vz','vmp','lvmp','mp','m','v','r','rank1','rank2','ra','rarank','A_UV','sm','icl','sfr','obs_sm','obs_sfr','obs_uv','empty']
dt=np.dtype([('id','i8'),('descid','i8'),('upid','i8'),('flags','i4')]+[(k,'f4') for k in f4])
print(dt.itemsize)
m=np.memmap(R+'universemachine_dr1_bolshoip/sfr_catalog_0.842842.bin',dtype=dt,mode='r'); print(len(m))
s=np.array(m[1000000:1200000])
for k in dt.names: print(k,s[k][:3],np.percentile(s[k],[0,50,100]))
o=(s['flags']&16)==0; print(o.mean())
# units check
G=4.30091e-9
b=o&(s['upid']==-1)&(s['m']>1e12)
M=s['m'][b]/.678
print('m med',np.median(M),'r',np.median(s['r'][b]),'v',np.median(s['v'][b]))
rho=2.775e11*.678**2*(.307*(1/.842842)**3+.693)
rr=s['r'][b]
for lab,Rp in (('r Mpc/h com',rr*.842842/.678),('r kpc/h com',rr/1000*.842842/.678)):
    print(lab,'Delta_crit',np.median(M/(4/3*np.pi*Rp**3*rho)),'Vvir',np.median(np.sqrt(G*M/Rp)))
