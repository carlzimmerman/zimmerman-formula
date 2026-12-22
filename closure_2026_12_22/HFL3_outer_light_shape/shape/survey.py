import numpy as np
a=np.load("../inputs/red_galaxies.npy",allow_pickle=False)
g=np.hypot(a['e1'],a['e2']); q=(1-g)/(1+g); e=1-q
print('g range',g.min(),g.max(),'nan',np.isnan(g).sum(),'mag',np.percentile(a['rmag'],[0,1,50,99,100]),'z',np.percentile(a['z'],[0,1,50,99,100]))
for lo in (10,10.5,11):
    m=(a['logM']>=lo)&(a['logM']<lo+.5)&(a['z']>.2)&(a['z']<.8)
    print('\n',lo,m.sum(),'<e>=%.3f <e2>=%.4f <e2>/<e>=%.3f f(b/a<.3)=%.3f <g2>=%.4f'%(e[m].mean(),(e[m]**2).mean(),(e[m]**2).mean()/e[m].mean(),(q[m]<.3).mean(),(g[m]**2).mean()))
    for z0,z1 in ((.2,.35),(.35,.5),(.5,.65),(.65,.8)):
      for r0,r1 in ((20,20.5),(20.5,21),(21,21.5),(21.5,22),(22,22.5),(22.5,23),(23,24)):
        k=m&(a['z']>z0)&(a['z']<=z1)&(a['rmag']>=r0)&(a['rmag']<r1)
        if k.sum()>1500: print(z0,z1,r0,r1,k.sum(),'<e> %.3f <e2> %.4f  <g2> %.4f f<.3 %.3f f(g>.8) %.3f'%(e[k].mean(),(e[k]**2).mean(),(g[k]**2).mean(),(q[k]<.3).mean(),(g[k]>.8).mean()))
