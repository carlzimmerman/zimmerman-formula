import time,sys
t=time.time();from model import *
print('grid',time.time()-t); lib=wobble_lib(); print('lib',time.time()-t)
i=lib['info']
for m,d,kf,ks,ff,rj in i[::7]: print(m,d,'survive fast %.2f slow %.2f fastshare %.2f ruwe-rej fast %.2f'%(kf,ks,ff,rj), 'med kick fast %.2f'%0)
for a,b in((2,2),(5,2),(8,6)): print(MB[a],DB[b],[np.percentile(np.hypot(*lib[n][a,b][:,:2].T),[10,50,90]).round(2) for n in'fs'])
D_=load('far');t=time.time();x=np.array([.16,0,1.,1.3,.1,.1,.003,0,0]);E,ty=simulate(D_,x,FOOT['canonical'],np.random.default_rng(3),lib);print('sim',time.time()-t,np.bincount(ty))
t=time.time();T=tables(E,lib);print('tab',time.time()-t)
t=time.time();F=Fit(E,T,FOOT['canonical']);r=F.profile();print('fit',time.time()-t);print(np.round(r[0],3),r[1],r[2], 'at truth',F.nlp(torch.tensor(x)).item())
