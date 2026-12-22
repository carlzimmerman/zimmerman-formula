# errors again: sky in ~120 patches left out one at a time, simulation in 64 cubes
from lib import *
from main import SN, show
import numpy as np
S=Sim(2720); u=np.load('um88.npy'); sm=np.log10(u['obs_sm']); pos=u['pos'][sm>9.0][:,:3]%250
cu=(np.minimum(pos//62.5,3)).astype(int); cu=cu[:,0]*16+cu[:,1]*4+cu[:,2]
Hs=np.zeros((9,NB,48*24)); 
for sa in SN:
    d=sky(sa,B=0); g=_g=np.load('sky_pairs.npz'); ra=g[sa+'_ra']; de=g[sa+'_de']; pid=(ra//10).astype(int)*18+((de+90)//10).astype(int); un,pid=np.unique(pid,return_inverse=True)
    c=d['c'][d['I']]; k=(d['R']<300)&(d['R']>=30)&(c>=0); np.add.at(Hs,(c[k],np.minimum((np.abs(d['dv'][k])/DVB).astype(int),NB-1),pid[d['I'][k]]),d['w'][k]); print(sa,'patches',len(un))
Hm=np.zeros((9,NB,64))
for sa in SN:
    d=S.data[sa]; k=d['R']<300; np.add.at(Hm,(d['c'][k],np.minimum((np.abs(d['dv'][k])/DVB).astype(int),NB-1),cu[d['I'][k]]),1)
def jk(H):
    H=H[:,:,H.sum((0,1))>0]; n=H.shape[2]; T=H.sum(2); y0=np.log(fit(T)[0]); y=np.array([np.log(fit(T-H[:,:,i])[0]) for i in range(n)]); return y0,(n-1)/n*(y-y.mean(0)).T@(y-y.mean(0)),n
a,Ca,na=jk(Hs); b,Cb,nb=jk(Hm); y=a-b; C=Ca+Cb; print('n',na,nb); np.set_printoptions(precision=3,suppress=True)
print('jackknife err ln speed sky',np.sqrt(np.diag(Ca)),'sim',np.sqrt(np.diag(Cb)))
W=np.linalg.inv(C); e=1/np.sqrt(W.sum()); m=e*e*W.sum(0)@y; print('full covariance f',np.exp(2*m),2*e*np.exp(2*m)); print('plain mean f',np.exp(2*y.mean()),2*np.sqrt(C.mean())*np.exp(2*y.mean()))
D=1/np.diag(C); w=D/D.sum(); print('variance weighted f',np.exp(2*w@y),2*np.sqrt(w@C@w)*np.exp(2*w@y))
