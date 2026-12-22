import time,sys; from nb import *
import mlx.core as mx
r=np.random.default_rng(1); x=r.normal(size=(65000,3))*100; X=mx.array(x.astype(np.float32)); m=mx.array(np.full(65000,G*1e8,np.float32))
for i in range(4):
    t=time.time(); a=grav(X,X,m,3.2); mx.eval(a); print("sum",time.time()-t)
s=slice(0,300); d=x[None]-x[s][:,None]; q=(d*(G*1e8/((d**2).sum(-1)+3.2**2)**1.5)[...,None]).sum(1); e=np.linalg.norm(np.array(a)[s]-q,axis=1)/np.linalg.norm(q,axis=1); print("rel force error max",e.max(),"median",np.median(e))
print("D(.5)",D(1/1.5),"t(z=.5) Gyr",t_of_a(1/1.5)*TU/1e3,fgr(1.),fgr(.02))
