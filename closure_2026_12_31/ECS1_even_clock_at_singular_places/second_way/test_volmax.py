import numpy as np, time
from volmax import *
# TEST 1: cloud n=2,b=100 at an early time; halving of mesh gives 2nd order, and T-given = d0-given
cl=Cloud(2,100.)
d0=-0.9*cl.ts0
for N in (200,400,800,1600):
    r=mesh(cl.b,5.0,N)
    d=start(cl,r,d0)
    # guess C: n(R) of level slice at surface = -v  -> C=R^2 v is too big; begin with small C
    t0=time.time()
    d,C,inf=solve(cl,r,d,0.5,'d0',d0)
    print(N,'C',C,'T',inf['T']+cl.ts0,'Rb',inf['Rb'],'it',inf['it'],'conv',inf['conv'],'%.2fs'%(time.time()-t0))
d2,C2,inf2=solve(cl,r,d,C,'T',inf['T']+0.5)
print('T shifted by 0.5: d0 moves',d2[0]-d[0],'C',C2,inf2['conv'])
