"""DWP1 blind second program, extras: how many times faster than L1 must pairs be before 9 in 10 lists show it; noise from the finite number of orbits."""
import sys; sys.argv=['x','fill','7','0.06','10000']
import dwpb_score as q, numpy as np
for ft in('canonical','alt'):
    q.MEMO.clear(); L1=q.Model('L1',ft); n=L1.sample(q.NN,True)
    for s in(0.5,1.5,2.,2.5,3.,4.):
        X=q.Model('L1',ft,s); p=q.power(X,L1,X.sample(q.NX,False),n); print('%-9s L1 with speeds x %.1f over L1: P3 %.3f P2 %.3f'%(ft,s,p[0],p[1]),flush=True)
P={}
for h in('first','second'):
    q.HALF=h
    for m in('L1','H'): P[m,h]=q.Model(m,'canonical').P[12]
k=lambda a,b:2*((.9*a+.0002)*np.log((.9*a+.0002)/(.9*b+.0002))).sum()*q.BIN
print('mean G made by orbit noise alone, half of the orbits against the other half: L1 %.3f, H %.3f; L1 against H in the two halves %.3f %.3f'%(k(P['L1','first'],P['L1','second']),k(P['H','first'],P['H','second']),k(P['L1','first'],P['H','first']),k(P['L1','second'],P['H','second'])))
q.HALF=''
for m in('L1','H'):          # lists drawn directly from the orbits against the tabulated curves, 20 broad bins per link
    M=q.Model(m,'canonical'); b=M.sample(4000,False); c=[]
    for i in range(33):
        o=np.bincount(b[:,i],minlength=q.NB).reshape(20,10).sum(1); e=4000*((.9*M.P[12,i]+.0002)*q.BIN).reshape(20,10).sum(1); c.append(((o-e)**2/e).sum())
    print('%s lists against curves: chi^2 per link, 19 expected: mean %.1f, largest %.1f'%(m,np.mean(c),max(c)))
