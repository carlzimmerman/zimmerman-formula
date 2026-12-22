import lib as L, math, json
from lib import *
np.set_printoptions(precision=3,suppress=True,linewidth=200)
ET=json.load(open(WK+'epstau.json')); E,T=ET['eps'],ET['tau']; out={}
P0=np.log([204.5,205.4,183.8,184.2,159.5,154.9]); D=Data(E,T); dR=abs(R1[:,None]-R1[None,:])
def sh(nm,D,f,**kw):
    r=lane(D,f,**kw); print('%-40s s %.2f chi2 %5.1f p %.1e b %+.1f sig lnA %+.1f sig D1 %.1f | %s'%(nm+' '+f[:3],r['s'],r['chi2'],r['p'],r['nb'],r['nl'],r['rows'].get('D1',0),r['word'])); out[nm+' '+f]=r; return r
print('--- residuals of the level+shape fit (is the curve outside its own data?)')
for f in FT:
    x,_,ch,_=fitB(D,f); y,cy,ch2,rw=fitBab(D,f);
    for nm,mo in (('unchanged',formB(f,s=x[0])),('A,b',formB(f,s=y[0],A=math.exp(y[1]),b=y[2]))):
        d=V1-mo[0][:17]; h=100*(LH-mo[1]); print(f,nm,'rings data-model plain mean %+.1f, positive %d of 17, range %+.1f %+.1f; D2 %+.1f D3 %+.1f; halo %%'%(d.mean(),(d>0).sum(),d.min(),d.max(),217.9-mo[0][17],214.9-mo[0][18]),h)
    print('   rows A,b',{k:round(v,1) for k,v in rw.items()},'corr(s,lnA) %.2f corr(s,b) %.2f corr(A,b) %.2f'%tuple(cy[i,j]/math.sqrt(cy[i,i]*cy[j,j]) for i,j in ((0,1),(0,2),(1,2))))
    # starts elsewhere
    best=min((fit(D,lambda x:formB(f,s=x[0],A=math.exp(x[1]),b=x[2]),st,[.05,.02,.02],PRI)[2] for st in ([.7,.1,0],[1.2,0,-.1],[1.,-.1,.1]))); print('   other starts chi2 %.2f vs %.2f'%(best,ch2))
print('--- streaming correlated over 2 kpc, size found from the free curve (D1 part = 15), no eps')
for nm,Q in (('exp',np.exp(-dR/2.)),('gauss',np.exp(-.5*(dR/2.)**2))):
    a,b=0.,12.
    for _ in range(18):
        c=.5*(a+b); q=fit(Data(0,T,C=C1+c*c*Q),lambda p:free(p),P0,[.02]*6)
        if q[3]['D1']>15: a=c
        else: b=c
    print(nm,'amplitude %.2f km/s'%c, 'free D1 %.2f'%q[3]['D1']); DD=Data(0,T,C=C1+c*c*Q)
    for f in FT: r=sh('solved stream '+nm,DD,f); n=fitN(DD,f); print('      NFW2 chi2 %.1f, d %+.1f'%(n[2],r['chi2']-n[2]-4))
    out['amp_'+nm]=c
print('--- half and half: eps %.2f split into ring part and correlated part of the same size'%E)
for f in FT:
    for a in (1.,2.,E,3.): sh('eps + stream %.1f exp'%a,Data(E,T,C=C1+a*a*np.exp(-dR/2.)),f)
print('--- eps ladder')
for f in FT:
    for e in (0.,1.5,E,3.,3.5,4.,5.,6.): sh('eps %.1f'%e,Data(e,T),f)
print('--- (c) more gas in the disc, same shape (gas = HI+H2 x (1+x))')
for f in FT:
    for nm,DD in (('all rows',D),('rings only',Data(E,T,drop=DN[1:])),('plane only',Data(E,T,drop=DN[3:])),('no plane rows',Data(E,T,drop=('D1','D2','D3'))),('all, stream 4.5',Data(0,T,C=C1+4.5**2*np.exp(-dR/2.)))):
        for wk in ('told','direct'):
            b=fitB(DD,f,wk=wk)[2]; q=fit(DD,lambda x:formB(f,s=x[0],gasd=x[1],wk=wk),[1.,.3],[.05,.1],PRI,lo=[.2,-1],hi=[3,15]); print('  %s %s %s: extra gas x %+.2f +- %.2f (= %.2e Msun) s %.2f chi2 %.1f (gain %.1f) p %.1e'%(f[:3],nm,wk,q[0][1],q[1][1,1]**.5,q[0][1]*1.188e10,q[0][0],q[2],b-q[2],chi2d.sf(q[2],DD.N)),{k:round(v,1) for k,v in q[3].items()})
            out['gas %s %s %s'%(f,nm,wk)]=dict(x=q[0][1],ex=q[1][1,1]**.5,s=q[0][0],chi2=q[2],gain=b-q[2])
print('--- (d) all plane speeds times a common factor')
for f in FT:
    best=None
    for q in np.arange(.86,1.081,.01):
        r=lane(Data(E,T,V=V1*q,d23=(217.9*q,214.9*q)),f); r1=lane(Data(E,T,V=V1*q),f); print('  %s x%.2f chi2 %.1f p %.1e b %+.1f lnA %+.1f s %.2f %s || rings alone: chi2 %.1f %s'%(f[:3],q,r['chi2'],r['p'],r['nb'],r['nl'],r['s'],r['word'],r1['chi2'],r1['word'])); out['scale %s %.2f'%(f,q)]=dict(chi2=r['chi2'],p=r['p'],word=r['word'],nb=r['nb'],nl=r['nl'],word_rings=r1['word'],s=r['s'])
json.dump(out,open(WK+'attack_b.json','w'),indent=1)
