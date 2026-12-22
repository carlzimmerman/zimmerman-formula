import lib as L, math, json
from lib import *
np.set_printoptions(precision=3,suppress=True,linewidth=200)
ET=json.load(open(WK+'epstau.json')); E,T=ET['eps'],ET['tau']; out={}
P0=np.log([204.5,205.4,183.8,184.2,159.5,154.9])
def show(nm,D,f,quiet=False,**kw):
    r=lane(D,f,**kw); n=fitN(D,f,wk=kw.get('wk','told')); r['dNFW']=r['chi2']+2-n[2]-6; r['nfw_chi2']=n[2]
    if not quiet: print('%-34s s %.2f chi2 %5.1f N %d p %.1e %-12s b %+.3f+-%.3f (%+.1f) lnA %+.3f+-%.3f (%+.1f) D1 %.1f NFW %.1f d %+.1f | %s'%(nm+' '+f[:3],r['s'],r['chi2'],r['N'],r['p'],r['overall'],r['b'],r['eb'],r['nb'],r['lnA'],r['elnA'],r['nl'],r['rows'].get('D1',0),n[2],r['dNFW'],r['word']))
    out[nm+' '+f]=r; return r
D=Data(E,T)
print('--- (b) ring by ring, census star mass: measured/model  (told canonical, told alt, direct RM as described can, alt, PD can, alt)')
mods=[formB(f,s=1.,wk=w,reading=rd)[0] for w,rd in (('told','RMv'),('direct','RMv'),('told','PD')) for f in FT]
o=np.argsort(R1)
for i in o: print('%5.2f %s V %.1f +-%.1f  '%(R1[i],'C' if CE[i] else 'g',V1[i],math.sqrt(C1[i,i])),' '.join('%.3f'%(V1[i]/q[i]) for q in mods))
for j,(n,v) in enumerate((('D2',217.9),('D3',214.9))): print(n,' '.join('%.3f'%(v/q[17+j]) for q in mods))
for i,n in enumerate(('H1 32','H2 30','H2 50','H2 80','H3 50','H4 50','H6 90','H7 222')): print(n,'V %.1f'%math.exp(LH[i]),' '.join('%.3f'%math.exp(LH[i]-formB(f,s=1.)[1][i]) for f in FT))
print('--- straight-line slope of the rings, km/s per kpc: ')
A=np.vstack([np.ones(17),R1-12.5]).T
for nm,Ci in (('full C+eps',np.linalg.inv(D.C)),('diagonal',np.diag(1/np.diag(D.C)))):
    c=np.linalg.inv(A.T@Ci@A); print(nm,'data',c@A.T@Ci@V1,'+-',np.sqrt(np.diag(c)),'models',[tuple(np.round(c@A.T@Ci@q[:17],2)) for q in mods])
c=np.linalg.inv(D.C); w=c.sum(0)/c.sum(); print('GLS weights of a plain average',w[o],'GLS mean of V',w@V1,'plain',V1.mean())
for f in FT:
    q=formB(f,s=1.)[0][:17]; d=V1-q; print(f,'GLS offset %.1f plain %.1f min %.1f max %.1f'%(w@d,d.mean(),d.min(),d.max()))
    ew,ev=np.linalg.eigh(D.C); s=fitB(D,f)[0][0]; d=V1-formB(f,s=s)[0][:17]; print('  chi2 per mode of C (small to large error)',(ev.T@d)**2/ew,'errors',np.sqrt(ew))
print('Cepheids minus giants at the same radius');
for i in range(8): j=8+i; vv=C1[i,i]+C1[j,j]-2*C1[i,j]; print('  %.1f: %+.1f +- %.1f'%(R1[i],V1[i]-V1[j],math.sqrt(vv)))
M=np.zeros((8,17));
for i in range(8): M[i,i]=1;M[i,8+i]=-1
dd=M@V1; print('  chi2 of the 8 differences %.1f'%(dd@np.linalg.solve(M@C1@M.T,dd)),'with eps %.1f'%(dd@np.linalg.solve(M@(C1+E**2*np.eye(17))@M.T,dd)))
for f in FT:
    print('--- (a)',f); show('base',D,f)
    show('Cepheids only',Data(E,T,mask=CE),f); show('giants only',Data(E,T,mask=~CE),f); show('rings beyond 12 kpc',Data(E,T,mask=R1>12),f); show('rings inside 12 kpc',Data(E,T,mask=R1<12),f)
    dR=abs(R1[:,None]-R1[None,:])
    for amp in (3.,4.5,6.):
        for nm,Q in (('exp',np.exp(-dR/2.)),('gauss',np.exp(-.5*(dR/2.)**2))):
            show('stream %.1f %s 2kpc no eps'%(amp,nm),Data(0.,T,C=C1+amp**2*Q),f)
    show('stream 4.5 exp + eps',Data(E,T,C=C1+4.5**2*np.exp(-dR/2.)),f)
    show('stream 6 exp + eps',Data(E,T,C=C1+36*np.exp(-dR/2.)),f)
    show('diagonal errors only',Data(E,T,C=np.diag(np.diag(C1))),f)
    show('each ring +-5 + common 4.8',Data(0,T,C=25*np.eye(17)+22.7),f)
    show('2 pct model error in plane',Data(E,T,C=C1+(.02*215)**2*np.exp(-dR/4.)),f)
    print('--- readings',f); show('described RM, direct disc',D,f,wk='direct'); show('PD',D,f,reading='PD')
    show('H3 tau: no Rule 6',D,f,r6=False)
print('NFW2 rival with the direct disc:',[ (round(q[2],1),q[0].round(3)) for q in (fitN(D,'canonical',wk='direct'),)])
q=fit(D,lambda p:free(p,wk='direct'),P0,[.02]*6); print('FREE with the direct disc: D1 %.1f tot %.1f'%(q[3]['D1'],q[2]))
json.dump(out,open(WK+'attack_a.json','w'),indent=1)
