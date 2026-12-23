"""WFI20 blind, step 1: galaxies on the sky's star-mass scale, and central halos for the light."""
import os, numpy as np
ROOT=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','..'))
EXT=os.path.join(ROOT,'_external_data'); OUT=os.path.join(EXT,'wfi20_blind')
os.makedirs(OUT,exist_ok=True)
names='vmp lvmp mp m v r rank1 rank2 ra rarank A_UV sm icl sfr obs_sm obs_sfr obs_uv empty'.split()
dt=np.dtype([('id','<i8'),('descid','<i8'),('upid','<i8'),('flags','<i4'),('updist','<f4'),('pos','<f4',6)]+[(k,'<f4') for k in names])
assert dt.itemsize==128
d=np.memmap(os.path.join(EXT,'universemachine_dr1_bolshoip','sfr_catalog_0.842842.bin'),dtype=dt,mode='r')
fl=np.array(d['flags']); ok=(fl&16)==0
osm=np.array(d['obs_sm']); osm[~ok]=0
up=np.array(d['upid']); m=np.array(d['m'])
print('records',len(d),'kept',ok.sum(),'orphans',((fl&8)>0)[ok].sum())
V=(250/0.70)**3
t=np.load(os.path.join(EXT,'wfi4','density.npz')); T,N=t['t'],t['n']
KEEP=900000
o=np.argsort(-osm,kind='stable')[:KEEP]
n=(np.arange(KEEP)+0.5)/V
x=np.interp(np.log(n),np.log(N)[::-1],T[::-1])
ls=np.log10(osm[o])
k=int((n<N[-1]).sum()); print('above the table:',k)
if k: x[:k]=T[-1]+ls[:k]-ls[k]
k=int((n<=N[0]).sum()); x[k:]=T[0]+ls[k:]-ls[k]   # below the table: the box's own scale, shifted
print('at 9.3: box log obs_sm %.3f; depth %.2f; N(>9.3) %d'%(ls[k],x[-1],k))
r=d[o]; orp=(r['flags']&8)>0; sat=r['upid']!=-1
np.savez(os.path.join(OUT,'gal.npz'),M=x,pos=r['pos'],m=r['m'],v=r['v'],r=r['r'],cen=~sat,orp=orp,rec=o)
h=np.where(ok&(up==-1)&(m>3e10))[0]; r=d[h]
np.savez(os.path.join(OUT,'hal.npz'),pos=r['pos'],m=r['m'],v=r['v'],r=r['r'],rec=h)
print('halos for light',len(h))
for a in (9,9.5,10,10.6,10.9,11.2,11.7):
    s=x>a; print(a,s.sum(),'orphan share %.3f satellite share %.3f'%(orp[s].mean(),sat[s].mean()))
