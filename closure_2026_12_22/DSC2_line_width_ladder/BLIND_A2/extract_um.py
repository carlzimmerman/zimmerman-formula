import numpy as np
dt=np.dtype([('id','i8'),('descid','i8'),('upid','i8'),('flags','i4'),('uparent_dist','f4'),('pos','6f4')]+[(n,'f4') for n in 'vmp,lvmp,mp,m,v,r,rank1,rank2,ra,rarank,A_UV,sm,icl,sfr,obs_sm,obs_sfr,obs_uv,empty'.split(',')])
assert dt.itemsize==128
p='REPO/_external_data/universemachine_dr1_bolshoip/sfr_catalog_0.842842.bin'
o=[];N=0
with open(p,'rb') as f:
    while True:
        a=np.fromfile(f,dtype=dt,count=1000000)
        if len(a)==0: break
        N+=len(a)
        k=(a['upid']==-1)&(a['sm']>10**8.0)
        b=a[k]; o.append(np.stack([b[n] for n in ['m','v','sm','sfr','obs_sm','obs_sfr','mp','vmp','flags','icl']],1).astype('f4'))
o=np.concatenate(o); print(N,o.shape); np.save('um_cols.npy',o); print(o[:4]); print(np.percentile(o,[0,1,50,99,100],axis=0))
