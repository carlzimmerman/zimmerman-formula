"""AFTER THE READING, exploratory, no word rests on it. Which pull fits the stream best: once, twice, four, eight, sixteen times Newton's."""
# after the reading: how strongly do the clusters hold their stars? Doors farther out by a factor k = pull stronger by k^3. The asked slopes for sizes 1/k.
import sys; import os; LANE=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'); sys.path.insert(0,LANE)
from tid1_flow import *
c,m=flowload(); C=c.set_index('id'); T={'fore':1,'L2':2,'L4':4,'L8':8,'L16':16}; AV={t:flowasked(t) for t in T}
def look(lab,ids,G,E):
    U=C.loc[ids]; D=U.distance_50.values; r=np.nan_to_num(U.radial_velocity_error.values,nan=5.)/D; k=(U.age.values>8)&(D<2000); o=[]
    for t,s in T.items():
        S=Stack(G[k],E[k],AV[t].loc[ids[k]],r[k]); b,d=S.read(40); q=1/(S.v+.006**2)
        # goodness with F=H=.92 fixed (what made-up tide skies read), growth free
        y=S.y-.92*(S.X[:,0]+S.X[:,1]); z=S.X[:,2]; g=(q*z*y).sum()/(q*z).sum(); rr=y-g*z; h=np.minimum(rr**2*q,9); o.append('%s pull x%.1f: F %+.2f+-%.2f H %+.2f misfit %.1f'%(t,s,b[0],d[0],b[1],h.sum()))
    print(lab,' | '.join(o))
z=np.load(os.path.join(BIG,'flow_read.npz')); look('REAL',z['id'],z['G'],z['E'])
for s in (2,5,7): z=np.load(os.path.join(BIG,f'flowmock_tide_{s}.npz')); look(f'made-up tide {s}',z['id'],z['G'],z['E'])
z=np.load(os.path.join(BIG,'flowmock_law_2.npz')); look('made-up law 2',z['id'],z['G'],z['E'])

for kind,n in (('lost',1),('lost',2),('dirt',1),('dirt',2),('spin',1),('grow',1)):
    z=np.load(os.path.join(BIG,f'flowmock_{kind}_{n}.npz')); look(f'made-up {kind} {n}',z['id'],z['G'],z['E'])
