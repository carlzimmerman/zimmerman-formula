"""how the asked shape depends on the birth: turning with the Galaxy or not, by age and size (made-up clusters only)"""
import sys; from core import *
kind=sys.argv[1]; L=Lib(kind); rng=np.random.default_rng(2); q=L.q; sp0=L.spread(np.ones(12),1.)[:,1]; use=(q[:,0]>150)&(q[:,2]>2)&(q[:,2]<4)&np.isfinite(sp0)
P=np.array([[0.,1,0],[0,0,1]]); P2=np.array([[1.,0,0],[0,0,1]]); I=np.flatnonzero(use); print(kind,len(I))
E=np.full((len(q),2),np.nan)
for s in I:
    for j,p in enumerate((P,P2)):
        z=look(L,s,p,.8,1.,np.ones(12),'far',rng,60,12)
        if z: E[s,j]=measure(*z)[:,0].mean()
for a,b in((.08,.16),(.16,.24),(.24,.32),(.32,.45)):
    for t in((3,5),(6,10),(12,17),(20,30),(33,42)):
        o=[]
        for s in(0,1):
            g=use&(sp0>a)&(sp0<b)&(q[:,1]>=t[0])&(q[:,1]<=t[1])&(q[:,4]==s)&np.isfinite(E[:,0]); o.append('%3d %6.3f %6.3f +-%.3f'%(g.sum(),*E[g].mean(0),E[g,1].std()/max(g.sum(),1)**.5))
        print('spread %.2f-%.2f age %2d-%2d | turning with the Galaxy (n, seen from the centre, seen along the way of turning, error): %s | not turning: %s'%(a,b,*t,*o))
