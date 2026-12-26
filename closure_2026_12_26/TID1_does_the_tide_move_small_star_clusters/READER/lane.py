# The independent reader's own program, as the reader left it but for the paths.
import os; ROOT_=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','..')
import sys,os,glob; L=os.path.join(ROOT_,'closure_2026_12_26','TID1_does_the_tide_move_small_star_clusters'); sys.path.insert(0,L)
from tid1_flow import *
c,m=flowload(); C=c.set_index('id'); z=np.load(BIG+'/flow_read.npz'); U=C.loc[z['id']]; G,E=z['G'],z['E']; D=U.distance_50.values; M=(U.age.values>8)&(D<2000); r=np.nan_to_num(U.radial_velocity_error.values,nan=5.)/D; se=U.seen.values.astype(bool); sm=U.NJ.values<=250
A=flowasked('fore').loc[U.index]
def F(k,lab,seed=1,g=G,e=E): b,d=Stack(g[k],e[k],A[k],r[k]).read(200,seed); print(lab,k.sum(),'F %.2f+-%.2f H %.2f+-%.2f gr %.1f'%(b[0],d[0],b[1],d[1],1e3*b[2]),flush=True)
F(M,'all'); F(M&~se&sm,'fresh small'); F(M&~se&~sm,'fresh big'); F(M&se&sm,'seen small'); F(M&se&~sm,'seen big'); F(M&~se,'fresh',5); F(M&se,'seen',5)
for s in range(1,9):
    q=np.load(BIG+f'/flowmock_tide_{s}.npz'); V=C.loc[q['id']]; k=(V.distance_50.values<2000); rr=np.nan_to_num(V.radial_velocity_error.values,nan=5.)/V.distance_50.values; o=[]
    for kk in (k&~V.seen.values.astype(bool),k&V.seen.values.astype(bool)): b,d=Stack(q['G'][kk],q['E'][kk],flowasked('fore').loc[V.index[kk]],rr[kk]).read(60); o.append((b[0],d[0]))
    ms=[]
    for t in ('fore','L2'):
        S=Stack(q['G'][k],q['E'][k],flowasked(t).loc[V.index[k]],rr[k]); w=1/(S.v+.006**2)
        best=1e9
        for a in np.arange(.5,1.3,.05): yy=S.y-a*(S.X[:,0]+S.X[:,1]); zz=S.X[:,2]; g=(w*zz*yy).sum()/(w*zz).sum(); best=min(best,np.minimum((yy-g*zz)**2*w,9).sum())
        ms.append(best)
    print('mock',s,'fresh %.2f+-%.2f seen %.2f+-%.2f'%(o[0]+o[1]),'misfit x2 minus x1 (free common strength) %.1f'%(ms[1]-ms[0]),flush=True)
ms=[]
for t in ('fore','L2'):
    S=Stack(G[M],E[M],flowasked(t).loc[U.index[M]],r[M]); w=1/(S.v+.006**2); best=(1e9,0)
    for a in np.arange(.3,1.4,.05): yy=S.y-a*(S.X[:,0]+S.X[:,1]); zz=S.X[:,2]; g=(w*zz*yy).sum()/(w*zz).sum(); best=min(best,(np.minimum((yy-g*zz)**2*w,9).sum(),a))
    ms.append(best)
print('REAL x1,x2',ms)
f=phi(U); w=1/(E[:,0]**2+r**2+.008**2)
T=table(); o_=U.o.values; k=M&sm; x=T['e_MassJ'][o_][k]/T['MassJ'][o_][k]; print('e_MassJ/MassJ quartiles',np.nanpercentile(x,[16,50,84]))
