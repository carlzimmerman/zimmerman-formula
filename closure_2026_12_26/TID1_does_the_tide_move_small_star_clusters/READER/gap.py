# The independent reader's own program, as the reader left it but for the paths.
import os; ROOT_=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','..')
import sys; sys.path.insert(0,os.path.join(ROOT_,'closure_2026_12_26','TID1_does_the_tide_move_small_star_clusters')); sys.argv=['x']
from tid1_flow import *
c,m=flowload(); C=c.set_index('id'); A=asked('fore'); U=C.loc[A.index]; k=(U.age>8).values&(U.NJ<=250).values
N=np.array([spread(M_,R_)[0] for M_,R_ in zip(U.M,U.R)])
for lab,s in (('fresh',~U.seen.values.astype(bool)),('seen',U.seen.values.astype(bool))):
    q=k&s; print(lab,q.sum(),'plain %.3f'%np.median(N[q]),'made-up clusters bare (no doubles, no errors) %.3f'%np.median(A.sd.values[q]),'asked %.3f'%np.median(10**A.s.values[q]) , 'bare/plain %.2f asked/bare %.2f'%(np.median(A.sd.values[q]/N[q]),np.median(10**A.s.values[q]/A.sd.values[q])))
