import numpy as np
R='REPO/_external_data/'
f4=['updist','x','y','z','vx','vy','vz','vmp','lvmp','mp','m','v','r','rank1','rank2','ra','rarank','A_UV','sm','icl','sfr','obs_sm','obs_sfr','obs_uv','empty']
dt=np.dtype([('id','i8'),('descid','i8'),('upid','i8'),('flags','i4')]+[(k,'f4') for k in f4])
m=np.memmap(R+'universemachine_dr1_bolshoip/sfr_catalog_0.842842.bin',dtype=dt,mode='r')
out=[]
for i in range(0,len(m),1000000):
    s=np.array(m[i:i+1000000]); k=((s['flags']&16)==0)&(s['obs_sm']>10**8.9); out.append(s[k])
s=np.concatenate(out); print(len(s))
keep=['id','upid','flags','x','y','z','vx','vy','vz','mp','m','v','r','sm','sfr','obs_sm','obs_sfr']
np.savez('box.npz',**{k:s[k] for k in keep})
for k in keep: print(k,np.percentile(s[k],[0,1,50,99,100]))
print('central',(s['upid']==-1).mean(), 'sat host found', np.isin(s['upid'][s['upid']!=-1],s['id']).mean())
print('dup ids',len(s)-len(np.unique(s['id'])))
