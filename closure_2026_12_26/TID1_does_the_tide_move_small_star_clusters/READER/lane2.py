# The independent reader's own program, as the reader left it but for the paths.
import os; ROOT_=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','..')
import sys; exec(open('lane.py').read().split("F(M,'all')")[0])
import pandas as pd, glob
sys.argv=['x']; import ana
from ana import go,d,ids,H as Hown,one
pos={int(i):j for j,i in enumerate(z['id'])}; J=[pos[int(i)] for i in ids]; g=G[J,0]; e=np.hypot(E[J,0],r[J]); AA=A.iloc[J]; HL=(AA.ll-AA.fll).values; f=d['f']; b0=[one,np.cos(2*f),np.sin(2*f)]
go('LANE slopes, no stretch',b0,g,e,n=100); go('LANE slopes, own stretch',b0+[Hown],g,e,n=100,show=(3,)); go('LANE slopes, lane stretch',b0+[HL],g,e,n=100,show=(3,))
go('OWN slopes, lane stretch',b0+[HL],d['gll'],np.hypot(d['ell'],r[J]),n=100,show=(3,))
go('asked stream',b0,AA.fll.values,e,n=20); go('asked stream+stretch, no H',b0,AA.ll.values,e,n=20)
s=d['seen']==1
for lab,k in(('seen',s),('fresh',~s)): go('asked stream '+lab,b0,AA.fll.values,e,k,n=20)
R=np.concatenate([np.load(f)['R'] for f in sorted(glob.glob('flow_E145_*.npz'))]); B=pd.DataFrame(R,columns=COL).astype({'id':'int64'}).set_index('id')
k=M&U.index.isin(B[B.nmade>0].index); 
def ms(AA_,gg,ee,rr,amps=np.arange(.3,1.4,.05)):
    S=Stack(gg,ee,AA_,rr); S.own=.006; w=1/(S.v+.006**2); o=[]
    for a in amps: yy=S.y-a*(S.X[:,0]+S.X[:,1]); zz=S.X[:,2]; q=(w*zz*yy).sum()/(w*zz).sum(); o.append(np.minimum((yy-q*zz)**2*w,9).sum())
    return min(o),amps[int(np.argmin(o))]
ii=U.index[k]; L2=flowasked('L2')
print('REAL n',k.sum(),'x1',ms(A.loc[ii],G[k],E[k],r[k]),'x1.45',ms(B.loc[ii],G[k],E[k],r[k]),'x2',ms(L2.loc[ii],G[k],E[k],r[k]))
S=Stack(G[k],E[k],B.loc[ii],r[k]); print('pull 1.45: F,H',S.read(100))
S=Stack(G[M],E[M],A[M],r[M]); print('x1 F,H',S.read(100)[0])
# jackknife of x2-x1 preference: bootstrap over clusters
rg=np.random.default_rng(0); D2=[]
for _ in range(100):
    i=rg.integers(0,k.sum(),k.sum()); D2.append(ms(B.iloc[B.index.get_indexer(ii[i])],G[k][i],E[k][i],r[k][i],np.array([.6,.8,1.,1.2]))[0]-ms(A.loc[ii].iloc[i],G[k][i],E[k][i],r[k][i],np.array([.6,.8,1.,1.2]))[0])
print('x1.45 minus x1 bootstrap',np.mean(D2),np.std(D2))
for s in range(1,9):
    q=np.load(BIG+f'/flowmock_tide_{s}.npz'); p={int(i):j for j,i in enumerate(q['id'])}; jj=[p[int(i)] for i in ii if int(i) in p]; i2=[i for i in ii if int(i) in p]; rr=(np.nan_to_num(C.loc[i2].radial_velocity_error.values,nan=5.)/C.loc[i2].distance_50.values)
    print('mock',s,'x1.45 - x1 %.1f'%(ms(B.loc[i2],q['G'][jj],q['E'][jj],rr)[0]-ms(A.loc[i2],q['G'][jj],q['E'][jj],rr)[0]))
