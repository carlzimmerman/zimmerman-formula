# The independent reader's own program, as the reader left it but for the paths.
import os; ROOT_=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','..')
import sys; sys.path.insert(0,os.path.join(ROOT_,'closure_2026_12_26','TID1_does_the_tide_move_small_star_clusters'))
from tid1_law import *
for n,fr in ((300,.3),(300,.45),(150,.6)):
  for q in (1.,1.2,1.5):
    F=[]
    for s in range(3):
        g=np.random.default_rng(77+s); x,v,m=birthlaw(n,fr,q,g); o=runlaw(x,v,m,.04,6000,1000); RJ=(G*m.sum()/TX)**(1/3)
        for k in o[2:]:
            X=k[:,:3]-np.median(k[:,:3],0); V=k[:,3:].copy(); V[:,0]-=OM*k[:,1]; V[:,1]+=OM*k[:,0]; i=np.hypot(X[:,0],X[:,2])<RJ
            F.append((1e3*np.polyfit(X[i,0],V[i,0],1)[0],1e3*np.polyfit(X[i,1],V[i,1],1)[0],i.mean()))
    F=np.array(F); print('law births',n,fr,q,'slope along centre line %.1f+-%.1f, along turning %.1f, share inside %.2f'%(F[:,0].mean(),F[:,0].std()/len(F)**.5,F[:,1].mean(),F[:,2].mean()),flush=True)
