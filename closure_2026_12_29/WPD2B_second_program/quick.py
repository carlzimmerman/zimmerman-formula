from lib2 import *; import time
Mo=Model(); T,P=Mo.fam('newt'); print('finite',np.isfinite(P).all(),[np.isfinite(t).all() for t in T], 'min',min(t.min() for t in T))
rng=np.random.default_rng(3); S=Sky('newt',1)
# chance of being kept and density: components against drawn skies (no hidden, thermal, g=1)
nb=len(KN); j=list(PULL).index(1.)*3*nb+1*nb
W=np.concatenate([S.make(rng,0,1.,0.) for _ in range(20)]); sp_=np.hypot(*W.T); e=np.array([0,.2,.4,.6,.8,1,1.2,1.4,1.6,3.5]); h=np.histogram(sp_,e)[0]/len(sp_)
mm=0
for b in range(4): mm=mm+np.asarray(T[b][:,j])*(SBIN==b).mean()
A=np.load(EXT+'/acc.npy',mmap_mode='r'); Rn=np.hypot(jx,jy).ravel()[CELL]*H
print('drawn mean seen v2',(sp_**2).mean(),'-noise',(sp_**2).mean()-(CT[:,0,0]+CT[:,1,1]).mean(),'table v2',(mm*Rn**2)@np.where((jx>0)&(jy>0),4,np.where((jx>0)|(jy>0),2,1)).ravel()[CELL], 'kept',P[:,j].mean())
print('radial/across seen v2',(W**2).mean(0))
t=time.time(); r=Mo.run([S.make(rng,.15,1.) for _ in range(2)]); print(time.time()-t); [print(x['gap'],np.round(x['D'],2),x['can'],x['alt']) for x in r]
