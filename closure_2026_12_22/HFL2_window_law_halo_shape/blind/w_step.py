"""halving the grid steps, linear l=2 answer for n=4. usage: w_step.py KIND"""
import sys
from w_tab import *
R=np.array([3.,5.,8.,15.,30.,80.]); e=np.array([1.,9.])
r0,r2,m=light('n4')

for k in sys.argv[1:]:
    v=[]
    for st in (.16,.08):
        X,o=tab(k,'n4',e,fine=1 if k=='P' else round(.16/st),step=st) 
        v.append([L.project(r0+onto(X,o[0,j]),r2+onto(X,o[1,j]),R) for j in (0,1)])
    for j in (0,1): print(k,'eta',e[j],'grid halved / normal: A',np.round(v[1][j][2]/v[0][j][2],4),'DS',np.round(v[1][j][1]/v[0][j][1],4),flush=True)
