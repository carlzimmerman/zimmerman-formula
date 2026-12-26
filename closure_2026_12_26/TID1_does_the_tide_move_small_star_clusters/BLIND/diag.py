"""why the made-up tide gives F near 0.6 in the first version. no real star motion here. usage: diag.py case"""
import sys
from core import *
k=sys.argv[1]
cl,st,_=places(); cl=cl[cl.main].reset_index(drop=True); f=cosang(cl)
A0,H0=loadask(cl,'all')
if k=='print':
    Z=[np.load(EXT+'/sky_tide_%d.npz'%j) for j in(1,2,3,4)]
    for c in ('lib2','lib1spin','lib1corot','lib1big','lib1again'):
        fn=EXT+'/diag_%s.npz'%c
        z=np.load(fn); A,H=z['A'],z['H']
        q=PQ(A+H,Z[0]['C'],H,f)[0]
        print('%-10s mean ll %.2f spread %.2f; against the first asked: slope %.2f r %.2f; asked axis %+.0f;'%(c,A[:,0].mean(),A[:,0].std(),np.polyfit(A0[:,0],A[:,0],1)[0],np.corrcoef(A0[:,0],A[:,0])[0,1],ang(q[2],q[3])),'F,H on 4 tide skies',[tuple(FH(s['Y'],s['C'],A,H)[0][:2].round(2)) for s in Z])
        T=z['T']; print('           model size over asked size, median %.2f; mass %.2f; age %.2f'%tuple(np.median(T,0)))
else:
    sel={'lib1spin':lambda z:int(z['sp'])==1,'lib1corot':lambda z:int(z['sp'])==0,'lib1big':lambda z:z['rh']>.2}.get(k)
    L=Lib(k[:4],sel=sel); A,H=asked(cl,L,K_=30,seed=9)
    T=[]
    for c in cl.itertuples():
        t=(c.r50Jpc/c.rJpc,c.MassJ,10**(c.logAge50-6)); p=L.weights(*t); T.append((p[:,None]*L.t[:,:3]).sum(0)/np.array(t))
    np.savez(EXT+'/diag_%s.npz'%k,A=A,H=H,T=np.array(T))
