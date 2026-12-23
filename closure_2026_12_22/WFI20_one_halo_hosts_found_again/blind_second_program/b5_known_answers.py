"""WFI20 blind, step 4: tables and known answers. No number of the sky is used here, only its errors."""
import numpy as np, sys
from b4_lib import *
np.set_printoptions(precision=3,suppress=True,linewidth=160)
T={w:Table(w) for w in 'ACK'}
z=T['A'].ref
print('u = 0 itself: mean log halo mass',z['m'],'satellites',z['sat'],'\n  peak widths km/s, DESI shells\n',np.exp(z['s'][:,:3,-1]).round(1),'\n  companions per host\n',np.exp(z['n'][:,:3,-1]))
for w in 'CK': print('way',w,'at u = 0 against way A: ',max(abs(T[w].st[2][k]-T['A'].st[2][k]).max() for k in ('m','s','n')))
def jk(way,u):     # noise of the change against u=0, leaving out one of 27 cells
    X=[]
    for c in range(27):
        cc=np.delete(np.arange(27),c); s=stats(way,u,qs=np.array([0,1.]),cells=cc); s0=stats(way if way!='K' else 'K',0.,qs=np.array([0,1.]),cells=cc)
        P,N=pn(s,s0,'DESI'); X.append(np.concatenate([s['m']-s0['m'],lightratio(s,s0),P[:,1],N[:,1]]))
    X=np.array(X); return np.sqrt(26*X.var(0))
for w in 'ACK':
    t=T[w]
    for k in range(3):
        print('\nway %s class %d:   u      D   light  light(cut)  | DESI pull q=0,.5,1 | companions q=0,.5,1 | fresh pull | fresh companions | satellites'%(w,k+1))
        for i,u in enumerate(t.us):
            if w!='A' and u<0: continue
            f=lambda X:' '.join('%.3f'%np.exp(X[i,k,j]) for j in (0,10,20))
            print('   %+.2f  %+.3f  %.3f  %.3f  | %s | %s | %s | %s | %.3f'%(u,t.D[k,i],t.L[k,i],lightratio(t.st[i],t.ref,1)[k],f(t.P['DESI']),f(t.N['DESI']),f(t.P['fresh']),f(t.N['fresh']),t.st[i]['sat'][k]))
print('\nnoise of these changes (box in 27 pieces): D, light, ln pull, ln companions, by class')
for w,u in (('A',.2),('A',.42),('A',.55),('C',.42)): print(w,u,jk(w,u).reshape(4,3))
print('\n(d) companions against halo mass, power, all orphans kept, DESI and fresh')
for w in 'ACK':
    t=T[w]; i=slice(None) if w=='A' else slice(2,None)
    print(w,[np.array([np.polyfit(t.D[k,i],t.N[s][i,k,20],1)[0]/np.log(10) for k in range(3)]).round(2) for s in SH],
      'light power',np.array([np.polyfit(t.D[k,i],np.log(t.L[k,i]),1)[0]/np.log(10) for k in range(3)]).round(2),
      'pull power',np.array([np.polyfit(t.D[k,i],t.P['DESI'][i,k,20],1)[0]/np.log(10) for k in range(3)]).round(2))
print('\n(b) planted worlds, q = 0.5; raises that are not in the table, stacked for themselves, whole box')
def plant(st,z,sm,qi=10,ls=1.):
    P,N=pn(st,z,sm); return [lightratio(st,z)*ls,P[:,qi],N[:,qi]]
for u in (.15,.25,.35):
    st=stats('A',u); d=st['m']-z['m']
    for sm in SH:
        r=fit(T['A'],sm,plant(st,z,sm)); print('u %.2f %-5s planted D %s q 0.50  found D %s q %.2f chi2 %.2f %s'%(u,sm,d,r['D'],r['q'],r['chi2'],word(r['p'])))
print('\n(b) planted D = -0.20 in every class, q = 0.5, from one half of the box; table from the other half')
rng=np.random.default_rng(20); F=[]
for i in range(10):
    p=rng.permutation(27); a,b=p[:14],p[14:]; ta=Table('A',cells=a); tb=Table('A',cells=b)
    m=[tb.at('DESI',k,np.array([-.2]),.5) for k in range(3)]; sky=[[m[k][g][0] for k in range(3)] for g in range(3)]
    r=fit(ta,'DESI',sky); F.append(list(r['D'])+[r['q'],r['chi2']]); print('  found D %s q %.2f chi2 %.2f %s'%(r['D'],r['q'],r['chi2'],word(r['p'])),flush=True)
F=np.array(F); print('  mean',F.mean(0),'scatter',F.std(0,ddof=1))
print('\n(c) light planted at 0.70 of what matter feels (D = -0.20, q = 0.5)')
t=T['A']; m=[t.at('DESI',k,np.array([-.2]),.5) for k in range(3)]; sky=[[m[k][g][0]*(.7 if g==0 else 1) for k in range(3)] for g in range(3)]
r1=fit(t,'DESI',sky); r2=fit(t,'DESI',sky,lightscale='free'); sg=np.sqrt(max(r1['chi2']-r2['chi2'],0))
print('  s %.2f, %.1f errors from 1 (error about %.2f); nine numbers at s = 1: chi2 %.1f %s'%(r2['s'],sg,abs(1-r2['s'])/max(sg,1e-9),r1['chi2'],word(r1['p'])))
